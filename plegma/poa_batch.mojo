"""Snapshot mini-batch parallel alignment and sequential/batched graph fusion helpers for `plegma.poa`."""

from std.atomic import Atomic

from karan.common import spread, thread_count

from .alphabet import reverse_complement
from .graph import Graph
from .kernel import GLOBAL, PREFIX, SINK, SOURCE, SUFFIX, GraphAlignment, Topology
from .pinned import _PinnedWorker, align_pinned_snapshot, prefetch_pin_anchors
from .poa_types import _BATCH_WARMUP, PoaOptions, PoaScratch, _between_into, _past_anchor
from .seeds import POSITION_BITS, ReferenceIndex


def _align_one_snapshot(
    graph: Graph,
    topology: Topology,
    use_pinned: Bool,
    has_index: Bool,
    hp_path: List[Int],
    hp_letters: List[UInt8],
    cached_index: ReferenceIndex,
    filter_allowed: Bool,
    allowed: List[Bool],
    seq: List[UInt8],
    options: PoaOptions,
    mode: Int,
    mut w: _PinnedWorker,
) raises -> GraphAlignment:
    """Aligns one read against a read-only `(graph, topology)` snapshot using worker-owned `w`."""
    var found: GraphAlignment
    if use_pinned and has_index:
        found = align_pinned_snapshot(
            graph,
            topology,
            hp_path,
            hp_letters,
            cached_index,
            seq,
            options.scoring,
            options.band_b,
            options.band_f,
            w.row_of,
            w.marks,
            w.touched,
            w.stack,
            w.keys,
            w.workspace,
            mode,
            band_max=options.band_max,
        )
    else:
        found = w.workspace.align(
            graph,
            topology,
            topology.order,
            SOURCE,
            SINK,
            Span(seq),
            options.scoring,
            w.row_of,
            mode,
            options.band_b,
            options.band_f,
            options.band_max,
        )
    if filter_allowed:
        _past_anchor(found, allowed)
    return found^


def _align_snapshot_batch(
    graph: Graph,
    seqs: List[List[UInt8]],
    unique_reads: List[Int],
    options: PoaOptions,
    mode: Int,
    anchors: List[Int],
    check_strand: Bool,
    mut aligner: PoaScratch,
    mut out_nodes: List[List[Int]],
    mut out_flipped: List[Bool],
    mut out_seqs: List[List[UInt8]],
) raises:
    """Aligns `unique_reads` concurrently against one read-only snapshot of `graph`, deterministic across all thread
    counts."""
    var count = len(unique_reads)
    out_nodes = List[List[Int]](length=count, fill=List[Int]())
    out_flipped = List[Bool](length=count, fill=False)
    out_seqs = List[List[UInt8]](length=count, fill=List[UInt8]())
    if count == 0:
        return
    var anchored_restrict = len(anchors) > 0 and (mode == PREFIX or mode == SUFFIX)
    var use_pinned = options.seeded and (mode == GLOBAL or mode == PREFIX or mode == SUFFIX)
    var filter_allowed = anchored_restrict and use_pinned
    if anchored_restrict:
        _between_into(graph, anchors, mode, aligner.allowed, aligner.bfs_work)
        if use_pinned:
            aligner.topology.compute(graph, aligner.topo_in, aligner.topo_ready)
        else:
            aligner.topology.compute_allowed(
                graph, aligner.allowed, aligner.topo_in, aligner.topo_ready, aligner.topo_full
            )
    else:
        aligner.topology.compute(graph, aligner.topo_in, aligner.topo_ready)
    var has_index = False
    if use_pinned:
        graph.heaviest_path_into(
            aligner.topology.order,
            aligner.scratch.hp_starts,
            aligner.scratch.hp_ends,
            aligner.scratch.hp_score,
            aligner.scratch.hp_next,
            aligner.scratch.hp_path,
        )
        aligner.scratch.hp_letters.clear()
        aligner.scratch.hp_letters.reserve(len(aligner.scratch.hp_path))
        for node in aligner.scratch.hp_path:
            aligner.scratch.hp_letters.append(graph.bases[node])
        if len(aligner.scratch.hp_letters) < 1 << POSITION_BITS:
            if not aligner.scratch.has_cached_index or aligner.scratch.cached_letters != aligner.scratch.hp_letters:
                aligner.scratch.cached_letters = aligner.scratch.hp_letters.copy()
                aligner.scratch.cached_index = ReferenceIndex(aligner.scratch.cached_letters)
                aligner.scratch.has_cached_index = True
            has_index = True

    var graph_len = len(graph)
    var path0_len = len(graph.paths[0]) if len(graph.paths) > 0 else 0
    var workers = thread_count(options.threads, count)
    while len(aligner.scratch.workers) < workers:
        aligner.scratch.workers.append(_PinnedWorker())

    var order = List[UInt64](capacity=count)
    for i in range(count):
        order.append((UInt64(len(seqs[unique_reads[i]])) << 32) | UInt64(i))
    sort(order)
    order.reverse()
    var failed = List[Optional[String]](length=count, fill=None)
    var pool = aligner.scratch.workers.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var nodes_p = out_nodes.unsafe_ptr()
    var flipped_p = out_flipped.unsafe_ptr()
    var seqs_p = out_seqs.unsafe_ptr()
    var failed_p = failed.unsafe_ptr()
    var taken = Atomic[Int64](0)
    ref topology = aligner.topology
    ref hp_path = aligner.scratch.hp_path
    ref hp_letters = aligner.scratch.hp_letters
    ref cached_index = aligner.scratch.cached_index
    ref allowed = aligner.allowed

    def batch_worker(
        slot: Int,
    ) {
        mut taken,
        imm order,
        imm unique_reads,
        imm graph,
        imm topology,
        imm use_pinned,
        imm has_index,
        imm hp_path,
        imm hp_letters,
        imm cached_index,
        imm filter_allowed,
        imm allowed,
        imm seqs,
        imm options,
        imm mode,
        imm check_strand,
        imm path0_len,
        imm graph_len,
        imm pool,
        imm nodes_p,
        imm flipped_p,
        imm seqs_p,
        imm failed_p,
    }:
        ref w = pool[unsafe_offset=slot]
        w.row_of.resize(graph_len, -1)
        while True:
            var pos = Int(taken.fetch_add(1))
            if pos >= len(order):
                return
            var idx = Int(order[pos] & 0xFFFFFFFF)
            var r = unique_reads[idx]
            try:
                var found = _align_one_snapshot(
                    graph,
                    topology,
                    use_pinned,
                    has_index,
                    hp_path,
                    hp_letters,
                    cached_index,
                    filter_allowed,
                    allowed,
                    seqs[r],
                    options,
                    mode,
                    w,
                )
                var best_score = found.score
                var best_nodes = List[Int]()
                swap(best_nodes, found.nodes)
                if check_strand:
                    var floor = Int(options.scoring.match_score) * min(len(seqs[r]), path0_len) // 3
                    if best_score < floor:
                        var flipped = reverse_complement(seqs[r])
                        var other = _align_one_snapshot(
                            graph,
                            topology,
                            use_pinned,
                            has_index,
                            hp_path,
                            hp_letters,
                            cached_index,
                            filter_allowed,
                            allowed,
                            flipped,
                            options,
                            mode,
                            w,
                        )
                        if other.score > best_score:
                            flipped_p[unsafe_offset=idx] = True
                            seqs_p[unsafe_offset=idx] = flipped^
                            swap(best_nodes, other.nodes)
                nodes_p[unsafe_offset=idx] = best_nodes^
            except e:
                for k in range(len(w.row_of)):
                    w.row_of[k] = -1
                failed_p[unsafe_offset=idx] = String(e)

    # One worker runs on the caller's thread (`spread`); an error is raised as the first failing read's.
    spread(batch_worker, workers, workers)
    for message in failed:
        if case .some(text) = message:
            raise Error(text)


def _maybe_prefetch(
    mut aligner: PoaScratch,
    seqs: List[List[UInt8]],
    order: List[Int],
    idx: Int,
    options: PoaOptions,
    mode: Int,
    mut prev_consensus: List[UInt8],
):
    """Triggers a parallel speculative pin prefetch over `order[idx + 1:]` once the consensus path stabilizes."""
    if (
        not options.seeded
        or options.threads <= 1
        or options.batch_size > 1
        or not (mode == GLOBAL or mode == PREFIX or mode == SUFFIX)
    ):
        return
    if len(aligner.scratch.hp_letters) == 0:
        return
    var remaining = len(order) - (idx + 1)
    if (
        remaining >= 4
        and aligner.scratch.hp_letters == prev_consensus
        and aligner.scratch.precomp_letters != aligner.scratch.hp_letters
    ):
        prefetch_pin_anchors(aligner.scratch, seqs, order, idx + 1, options.threads)
    prev_consensus = aligner.scratch.hp_letters.copy()


def _seq_hash(seq: List[UInt8]) -> UInt64:
    var h = UInt64(14695981039346656037)
    var p = seq.unsafe_ptr()
    var n = len(seq)
    for i in range(n):
        h = (h ^ UInt64(p[unsafe_offset=i])) * UInt64(1099511628211)
    return h ^ UInt64(n)


struct _ReadSet(Movable):
    """Zero-copy exact-sequence deduplication table using 64-bit FNV-1a hash and collision buckets."""

    var first: Dict[UInt64, Int]
    var overflow: Dict[UInt64, List[Int]]

    def __init__(out self):
        self.first = Dict[UInt64, Int]()
        self.overflow = Dict[UInt64, List[Int]]()

    def find(self, h: UInt64, seq: List[UInt8], seqs: List[List[UInt8]]) -> Int:
        var cand = self.first.get(h, -1)
        if cand < 0:
            return -1
        if seqs[cand] == seq:
            return cand
        var maybe = self.overflow.find(h)
        if maybe:
            for c in maybe.value():
                if seqs[c] == seq:
                    return c
        return -1

    def add(mut self, h: UInt64, r: Int, seqs: List[List[UInt8]]):
        var cand = self.first.get(h, -1)
        if cand < 0:
            self.first[h] = r
            return
        if seqs[cand] == seqs[r]:
            return
        if h in self.overflow:
            try:
                self.overflow[h].append(r)
            except:
                pass
        else:
            self.overflow[h] = [r]


def _twin(
    mut graph: Graph,
    names: List[String],
    seqs: List[List[UInt8]],
    r: Int,
    seen: _ReadSet,
    mut path_of: List[Int],
) -> Bool:
    """Read `r` fused along the path of an earlier read with the same letters (in `seen`), if there is one."""
    var twin = seen.find(_seq_hash(seqs[r]), seqs[r], seqs)
    if twin < 0:
        return False
    path_of[r] = graph.add_twin_path(names[r] if len(names) > 0 else "", path_of[twin])
    return True


def _add_spanning(
    mut graph: Graph,
    mut names: List[String],
    mut seqs: List[List[UInt8]],
    order: List[Int],
    options: PoaOptions,
    mut path_of: List[Int],
    mut aligner: PoaScratch,
) raises -> List[Int]:
    var seen = _ReadSet()
    var reversed = List[Int]()
    var topo_ver = -1
    var weight_ver = -1
    var prev_consensus = List[UInt8]()
    var empty_anchors = List[Int]()
    aligner.scratch.clear_precomp()

    var seq_limit = len(order) if options.batch_size <= 1 else min(_BATCH_WARMUP, len(order))
    var pos = 0
    while pos < len(order) and (pos < seq_limit or len(graph) == 0):
        var r = order[pos]
        if len(graph) == 0:
            path_of[r] = graph.add(names[r] if len(names) > 0 else "", Span(seqs[r]))
            if not options.strand:
                seen.add(_seq_hash(seqs[r]), r, seqs)
            pos += 1
            continue
        if not options.strand and _twin(graph, names, seqs, r, seen, path_of):
            pos += 1
            continue
        var found = aligner._align_tracked(
            graph, seqs[r], options, options.mode, empty_anchors, r, topo_ver, weight_ver
        )
        if options.strand:
            var floor = Int(options.scoring.match_score) * min(len(seqs[r]), len(graph.paths[0])) // 3
            if found.score < floor:
                var flipped = reverse_complement(seqs[r])
                var other = aligner._align_tracked(
                    graph, flipped, options, options.mode, empty_anchors, -1, topo_ver, weight_ver
                )
                if other.score > found.score:
                    seqs[r] = flipped^
                    found = other^
                    if len(names) > 0:
                        names[r] += "_reverse_complement"
                    reversed.append(r)
        path_of[r] = graph.fuse_nodes(names[r] if len(names) > 0 else "", Span(seqs[r]), found.nodes)
        if not options.strand:
            seen.add(_seq_hash(seqs[r]), r, seqs)
        _maybe_prefetch(aligner, seqs, order, pos, options, options.mode, prev_consensus)
        pos += 1

    while pos < len(order):
        var end = min(pos + options.batch_size, len(order))
        var unique_reads = List[Int]()
        var slot_of_pos = List[Int](length=end - pos, fill=-1)
        var batch_seen = _ReadSet()
        for k in range(pos, end):
            var r = order[k]
            if not options.strand:
                var h = _seq_hash(seqs[r])
                if seen.find(h, seqs[r], seqs) >= 0 or batch_seen.find(h, seqs[r], seqs) >= 0:
                    continue
                batch_seen.add(h, r, seqs)
            slot_of_pos[k - pos] = len(unique_reads)
            unique_reads.append(r)
        var out_nodes = List[List[Int]]()
        var out_flipped = List[Bool]()
        var out_seqs = List[List[UInt8]]()
        _align_snapshot_batch(
            graph,
            seqs,
            unique_reads,
            options,
            options.mode,
            empty_anchors,
            options.strand,
            aligner,
            out_nodes,
            out_flipped,
            out_seqs,
        )
        for k in range(pos, end):
            var r = order[k]
            var u = slot_of_pos[k - pos]
            if u < 0:
                _ = _twin(graph, names, seqs, r, seen, path_of)
                continue
            if out_flipped[u]:
                seqs[r] = out_seqs[u].copy()
                if len(names) > 0:
                    names[r] += "_reverse_complement"
                reversed.append(r)
            path_of[r] = graph.fuse_nodes(names[r] if len(names) > 0 else "", Span(seqs[r]), out_nodes[u])
            if not options.strand:
                seen.add(_seq_hash(seqs[r]), r, seqs)
        pos = end
    return reversed^


def _add_anchored(
    mut graph: Graph,
    names: List[String],
    seqs: List[List[UInt8]],
    order: List[Int],
    options: PoaOptions,
    mode: Int,
    mut path_of: List[Int],
    mut aligner: PoaScratch,
    anchors: List[Int] = List[Int](),
) raises:
    var seen = _ReadSet()
    var topo_ver = -1
    var weight_ver = -1
    var prev_consensus = List[UInt8]()
    aligner.scratch.clear_precomp()

    if options.batch_size <= 1:
        for idx in range(len(order)):
            var r = order[idx]
            if _twin(graph, names, seqs, r, seen, path_of):
                continue
            var found = aligner._align_tracked(graph, seqs[r], options, mode, anchors, r, topo_ver, weight_ver)
            path_of[r] = graph.fuse_nodes(names[r] if len(names) > 0 else "", Span(seqs[r]), found.nodes)
            seen.add(_seq_hash(seqs[r]), r, seqs)
            _maybe_prefetch(aligner, seqs, order, idx, options, mode, prev_consensus)
        return

    var pos = 0
    while pos < len(order):
        var end = min(pos + options.batch_size, len(order))
        var unique_reads = List[Int]()
        var slot_of_pos = List[Int](length=end - pos, fill=-1)
        var batch_seen = _ReadSet()
        for k in range(pos, end):
            var r = order[k]
            var h = _seq_hash(seqs[r])
            if seen.find(h, seqs[r], seqs) >= 0 or batch_seen.find(h, seqs[r], seqs) >= 0:
                continue
            batch_seen.add(h, r, seqs)
            slot_of_pos[k - pos] = len(unique_reads)
            unique_reads.append(r)
        var out_nodes = List[List[Int]]()
        var out_flipped = List[Bool]()
        var out_seqs = List[List[UInt8]]()
        _align_snapshot_batch(
            graph, seqs, unique_reads, options, mode, anchors, False, aligner, out_nodes, out_flipped, out_seqs
        )
        for k in range(pos, end):
            var r = order[k]
            var u = slot_of_pos[k - pos]
            if u < 0:
                _ = _twin(graph, names, seqs, r, seen, path_of)
                continue
            path_of[r] = graph.fuse_nodes(names[r] if len(names) > 0 else "", Span(seqs[r]), out_nodes[u])
            seen.add(_seq_hash(seqs[r]), r, seqs)
        pos = end


def _add_strays(
    mut graph: Graph,
    names: List[String],
    seqs: List[List[UInt8]],
    strays: List[Int],
    options: PoaOptions,
    mut path_of: List[Int],
    mut aligner: PoaScratch,
) raises:
    for r in strays:
        var found = aligner.align(graph, seqs[r], options, options.mode)
        path_of[r] = graph.fuse_nodes(names[r] if len(names) > 0 else "", Span(seqs[r]), found.nodes)
