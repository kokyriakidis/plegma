"""One-sided POA assembly and two-side backbone joining (`_without_spanning`) for `plegma.poa`."""

from karan import Aligner
from karan.common import spread

from .anchored import as_built, read_reach, trim_consensus
from .graph import Graph
from .join import join_sides
from .kernel import PREFIX, SUFFIX
from .poa_batch import _add_anchored, _add_strays, _align_snapshot_batch, _maybe_prefetch
from .poa_types import ANCHOR_SPREAD, _BATCH_WARMUP, Poa, PoaOptions, PoaScratch, _letters, _longest_first
from .trace import POA, Trace


def _one_side(
    names: List[String],
    seqs: List[List[UInt8]],
    reads: List[Int],
    options: PoaOptions,
    mode: Int,
    mut aligner: PoaScratch,
) raises -> Tuple[Graph, List[Int]]:
    """The graph of one side's reads alone: the longest first, the rest anchored as `mode` says; with its paths."""
    var graph = Graph()
    var order = _longest_first(seqs, reads)
    var paths = List[Int]()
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
            paths.append(graph.add(names[r] if len(names) > 0 else "", Span(seqs[r])))
            pos += 1
            continue
        var found = aligner._align_tracked(graph, seqs[r], options, mode, empty_anchors, r, topo_ver, weight_ver)
        paths.append(graph.fuse_nodes(names[r] if len(names) > 0 else "", Span(seqs[r]), found.nodes))
        _maybe_prefetch(aligner, seqs, order, pos, options, mode, prev_consensus)
        pos += 1

    while pos < len(order):
        var end = min(pos + options.batch_size, len(order))
        var batch_reads = List[Int](capacity=end - pos)
        for k in range(pos, end):
            batch_reads.append(order[k])
        var out_nodes = List[List[Int]]()
        var out_flipped = List[Bool]()
        var out_seqs = List[List[UInt8]]()
        _align_snapshot_batch(
            graph, seqs, batch_reads, options, mode, empty_anchors, False, aligner, out_nodes, out_flipped, out_seqs
        )
        for i in range(len(batch_reads)):
            var r = batch_reads[i]
            paths.append(graph.fuse_nodes(names[r] if len(names) > 0 else "", Span(seqs[r]), out_nodes[i]))
        pos = end
    return (graph^, paths^)


def _side_consensus(
    names: List[String],
    seqs: List[List[UInt8]],
    reads: List[Int],
    options: PoaOptions,
    mode: Int,
    mut aligner: PoaScratch,
) raises -> Tuple[List[UInt8], List[Int]]:
    """One side's reads assembled alone (`mode` `PREFIX` for the left side, `SUFFIX` for the right): its consensus,
    the heaviest path from its anchor, and how many reads reach each of its letters."""
    var side = _one_side(names, seqs, reads, options, mode, aligner)
    if mode == PREFIX:
        var path = side[0].heaviest_path(aligner.order_of(side[0]), side[1], ANCHOR_SPREAD)
        return (_letters(side[0], path), read_reach(side[0], path, side[1], True))
    var path = side[0].heaviest_path_backward(aligner.order_of(side[0]), side[1], ANCHOR_SPREAD)
    return (_letters(side[0], path), read_reach(side[0], path, side[1], False))


def _two_sides(
    names: List[String],
    seqs: List[List[UInt8]],
    left: List[Int],
    right: List[Int],
    options: PoaOptions,
    mut aligner: PoaScratch,
    mut parts: List[List[UInt8]],
    mut left_reach: List[Int],
    mut right_reach: List[Int],
) raises:
    """With no read spanning both anchors, each side's consensus on its own, appended to `parts` (the left first),
    and its reads' reach: the two in parallel when both exist and there are threads, sharing them by their
    letters."""
    if options.threads > 1 and len(left) > 0 and len(right) > 0:
        var side_parts = List[List[UInt8]](length=2, fill=List[UInt8]())
        var side_reaches = List[List[Int]](length=2, fill=List[Int]())
        var side_failed = List[Bool](length=2, fill=False)
        var sp_p = side_parts.unsafe_ptr()
        var sr_p = side_reaches.unsafe_ptr()
        var sf_p = side_failed.unsafe_ptr()
        var total_t = options.threads
        var left_bases = 0
        for r in left:
            left_bases += len(seqs[r])
        var right_bases = 0
        for r in right:
            right_bases += len(seqs[r])
        var total_b = max(1, left_bases + right_bases)
        var t_left = max(1, min(total_t - 1, (total_t * left_bases + total_b // 2) // total_b))
        var t_right = total_t - t_left
        var left_options = options.copy()
        left_options.threads = t_left
        var right_options = options.copy()
        right_options.threads = t_right

        def build_side(
            which: Int,
        ) {imm names, imm seqs, imm left, imm right, imm left_options, imm right_options, imm sp_p, imm sr_p, imm sf_p}:
            var local_aligner = PoaScratch()
            try:
                if which == 0:
                    var built = _side_consensus(names, seqs, left, left_options, PREFIX, local_aligner)
                    sp_p[unsafe_offset=0] = built[0].copy()
                    sr_p[unsafe_offset=0] = built[1].copy()
                else:
                    var built = _side_consensus(names, seqs, right, right_options, SUFFIX, local_aligner)
                    sp_p[unsafe_offset=1] = built[0].copy()
                    sr_p[unsafe_offset=1] = built[1].copy()
            except:
                sf_p[unsafe_offset=which] = True

        spread(build_side, 2, 2)
        if side_failed[0]:
            var built = _side_consensus(names, seqs, left, options, PREFIX, aligner)
            side_parts[0] = built[0].copy()
            side_reaches[0] = built[1].copy()
        if side_failed[1]:
            var built = _side_consensus(names, seqs, right, options, SUFFIX, aligner)
            side_parts[1] = built[0].copy()
            side_reaches[1] = built[1].copy()
        parts.append(side_parts[0].copy())
        parts.append(side_parts[1].copy())
        left_reach = side_reaches[0].copy()
        right_reach = side_reaches[1].copy()
    else:
        if len(left) > 0:
            var built = _side_consensus(names, seqs, left, options, PREFIX, aligner)
            parts.append(built[0].copy())
            left_reach = built[1].copy()
        if len(right) > 0:
            var built = _side_consensus(names, seqs, right, options, SUFFIX, aligner)
            parts.append(built[0].copy())
            right_reach = built[1].copy()


def _without_spanning(
    var graph: Graph,
    names: List[String],
    seqs: List[List[UInt8]],
    var spanning: List[Int],
    left: List[Int],
    right: List[Int],
    var strays: List[Int],
    anchor_of: List[Int],
    options: PoaOptions,
    mut aligner: PoaScratch,
    mut karan_aligner: Aligner,
    trace: Trace,
) raises -> Poa:
    """The POA of one-sided reads alone: each side's consensus, the two joined where they overlap (else a side cut
    where its reads thin out), and every read on that backbone."""
    var shown = List[Int](capacity=len(seqs))
    var path_of = List[Int](length=len(seqs), fill=-1)
    # No read spans both anchors: each side on its own, then joined.
    var parts = List[List[UInt8]]()
    var left_reach = List[Int]()
    var right_reach = List[Int]()
    _two_sides(names, seqs, left, right, options, aligner, parts, left_reach, right_reach)
    if len(parts) == 2:
        var joined = join_sides(karan_aligner, parts[0], parts[1], left_reach, right_reach, options.threads)
        trace.line(
            POA,
            String(
                "no spanning read: left side ",
                len(parts[0]),
                " letters, right ",
                len(parts[1]),
                "; ",
                String("joined, ", len(joined), " letters") if len(joined) > 0 else String("not joined"),
            ),
        )
        if len(joined) > 0:
            parts.clear()
            parts.append(joined^)
    elif len(left) > 0:
        trim_consensus(parts[0], left_reach, options.min_cover, True)
        trace.line(
            POA,
            t"left side alone: {len(parts[0])} letters, cut where under {options.min_cover} reads go on",
        )
    else:
        trim_consensus(parts[0], right_reach, options.min_cover, False)
        trace.line(
            POA,
            t"right side alone: {len(parts[0])} letters, cut where under {options.min_cover} reads go on",
        )
    _ = graph.add("plegma_backbone", Span(parts[0]))
    if len(parts) == 1:
        var backbone: List[Int] = [0]
        _add_anchored(graph, names, seqs, _longest_first(seqs, left), options, PREFIX, path_of, aligner, backbone)
        _add_anchored(graph, names, seqs, _longest_first(seqs, right), options, SUFFIX, path_of, aligner, backbone)
        var path = graph.heaviest_path_spanning(aligner.order_of(graph), backbone, len(left) > 0 and len(right) > 0)
        parts[0] = _letters(graph, path)
        if len(right) == 0 or len(left) == 0:
            var paths = List[Int]()
            for r in left if len(right) == 0 else right:
                paths.append(path_of[r])
            trim_consensus(
                parts[0], read_reach(graph, path, paths, len(right) == 0), options.min_cover, len(right) == 0
            )
    else:
        _add_anchored(graph, names, seqs, _longest_first(seqs, left), options, PREFIX, path_of, aligner)
        var order = _longest_first(seqs, right)
        if len(order) > 0:
            path_of[order[0]] = graph.add(names[order[0]] if len(names) > 0 else "", Span(seqs[order[0]]))
            var right_side: List[Int] = [path_of[order[0]]]
            var tail = List[Int](capacity=len(order) - 1)
            for k in range(1, len(order)):
                tail.append(order[k])
            _add_anchored(graph, names, seqs, tail, options, SUFFIX, path_of, aligner, right_side)
    _add_strays(graph, names, seqs, strays, options, path_of, aligner)
    for r in range(len(seqs)):
        shown.append(path_of[r])
    var out = Poa(graph^, shown^, spanning^)
    out.consensus = parts^
    out.foreign = strays^
    out.anchors = as_built(anchor_of)
    return out^
