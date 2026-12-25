"""Several consensus sequences of one read set: the reads clustered into haplotypes (abPOA's `-d`, as a diploid
caller asks for), each cluster's consensus polished against its own reads, and every read aligned to its cluster's."""

from std.atomic import Atomic

from karan import Aligner, Alignment, Costs, Mode
from karan.common import spread, thread_count

from .clusters import cluster_graph
from .consensus import ConsensusOptions, ConsensusScratch, _DeferredHp, _check, _consensus_defer_hp, _is_outlier
from .graph import Graph
from .homopolymer import STRAND_UNKNOWN, HomopolymerModel, reads_say_one
from .kernel import BOTH, INSIDE, LEFT, RIGHT
from .placement import Clustered, _aligned, _consensus_of, _mode, _oriented, _placed, alignment_costs
from .poa import _poa_with_scratch
from .bands import _Realigned
from .polish import _groups
from .run_lengths import _runs
from .runs import (
    _align_group_reads,
    _apart_by_runs_alone,
    _run_at,
    _run_pairs,
    _set_runs,
    _two_lengths_from,
)
from .trace import CLUSTERED, Trace

comptime MOVING_COSTS = Costs(5, 2, 1, -1, 0)
"""The refinement's costs of a read against a consensus: a one-letter gap 3, a substitution 5."""
comptime MAX_REFINEMENTS = 4
"""Rounds of moving reads to their nearest consensus, at most."""
comptime MIN_UNIT_SPLIT_FREQ = 0.3
"""Two clusters apart by one unit of a tandem repeat of 2 to 6 letters stay apart only while the smaller holds this
share of the reads."""


def _one_unit_apart(a: List[UInt8], b: List[UInt8]) -> Bool:
    """Whether `a` and `b` differ only by one unit, 2 to 6 letters not all one, of a tandem repeat."""
    var a_longer = len(a) > len(b)
    var longer = Span(a) if a_longer else Span(b)
    var shorter = Span(b) if a_longer else Span(a)
    var p = len(longer) - len(shorter)
    if p < 2 or p > 6:
        return False
    var i = 0
    while i < len(shorter) and longer[i] == shorter[i]:
        i += 1
    for k in range(i, len(shorter)):
        if longer[k + p] != shorter[k]:
            return False
    var one_letter = True
    for k in range(i + 1, i + p):
        one_letter = one_letter and longer[k] == longer[i]
    if one_letter:
        return False
    var after = i + 2 * p <= len(longer)
    var before = i >= p
    for k in range(p):
        after = after and longer[i + p + k] == longer[i + k]
        before = before and longer[i - p + k] == longer[i + k]
    return after or before


def _first_split(
    mut scratch: ConsensusScratch,
    seqs: List[List[UInt8]],
    spanning: List[Int],
    anchor: Int,
    max_clusters: Int,
    min_freq: Float64,
    options: ConsensusOptions,
) raises -> List[List[Int]]:
    """The reads `spanning`, all anchored as `anchor` says, split as `cluster_rows` splits their MSA's rows."""
    var names = List[String]()
    var mine = List[List[UInt8]](capacity=len(spanning))
    for r in spanning:
        mine.append(seqs[r].copy())
    var made = _poa_with_scratch(
        names, mine, List[Int](length=len(spanning), fill=anchor), options.poa, Graph(), scratch.poa, scratch.aligner
    )
    var out = List[List[Int]]()
    for part in cluster_graph(made.graph, made.shown, anchor, max_clusters, min_freq, options.poa.threads):
        var reads = List[Int](capacity=len(part))
        for k in part:
            reads.append(spanning[k])
        out.append(reads^)
    return out^


def _assign_builder_read(
    mut aligner: Aligner,
    against: List[List[UInt8]],
    seq: List[UInt8],
    anchor: Int,
    current_label: Int,
    moving: Costs,
) raises -> Tuple[Int, Bool]:
    """Assigns one builder read to its cheapest cluster in `against`, returning `(best_cluster, is_telling)`."""
    var start = current_label if current_label >= 0 else 0
    var best = start
    var mode = _mode(anchor)
    var best_cost = aligner.distance(Span(against[best]), Span(seq), moving, mode)
    var is_telling = False
    for k in range(len(against)):
        if k == start:
            continue
        guard case .some(cost) = aligner.distance(Span(against[k]), Span(seq), moving, mode, max_cost=best_cost) else:
            is_telling = True
            continue
        if cost != best_cost:
            is_telling = True
        elif not is_telling:
            var found = _aligned(aligner, against[k], seq, anchor, moving)
            if not _short_of(found, against[k], against[best]):
                is_telling = True
        if cost < best_cost:
            best = k
            best_cost = cost
    return (best, is_telling)


def _assign_builders(
    mut aligner: Aligner,
    mut worker_aligners: List[Aligner],
    against: List[List[UInt8]],
    seqs: List[List[UInt8]],
    builders: List[Int],
    build_anchor: List[Int],
    label: List[Int],
    threads: Int,
    mut bests: List[Int],
    mut tells: List[Bool],
) raises:
    """Each builder read's nearest consensus of `against` and whether it tells them apart (`_assign_builder_read`),
    into `bests` and `tells` by its place in `builders`: across the workers when there are threads, a read whose
    worker failed weighed again here (where it raises as it would have)."""
    var moving = MOVING_COSTS
    var n_builders = len(builders)
    var assign_workers = thread_count(threads, n_builders)
    var spread_them = assign_workers > 1 and n_builders >= 2
    # Not spread: every read is weighed in the loop below, as one a worker failed on is.
    var failed = List[Bool](length=n_builders, fill=not spread_them)
    if spread_them:
        while len(worker_aligners) < assign_workers:
            worker_aligners.append(Aligner(warm=False))
        var pool_p = worker_aligners.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var bests_p = bests.unsafe_ptr()
        var tells_p = tells.unsafe_ptr()
        var failed_p = failed.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def assign_worker(
            slot: Int,
        ) {
            mut taken,
            imm n_builders,
            imm builders,
            imm label,
            imm against,
            imm seqs,
            imm build_anchor,
            imm moving,
            imm pool_p,
            imm bests_p,
            imm tells_p,
            imm failed_p,
        }:
            ref local_aligner = pool_p[unsafe_offset=slot]
            while True:
                var idx = Int(taken.fetch_add(1))
                if idx >= n_builders:
                    return
                var r = builders[idx]
                try:
                    var assigned = _assign_builder_read(
                        local_aligner, against, seqs[r], build_anchor[r], label[r], moving
                    )
                    bests_p[unsafe_offset=idx] = assigned[0]
                    tells_p[unsafe_offset=idx] = assigned[1]
                except:
                    failed_p[unsafe_offset=idx] = True

        spread(assign_worker, assign_workers, assign_workers)
    for idx in range(n_builders):
        if failed[idx]:
            var r = builders[idx]
            var assigned = _assign_builder_read(aligner, against, seqs[r], build_anchor[r], label[r], moving)
            bests[idx] = assigned[0]
            tells[idx] = assigned[1]


def _nearest_cluster_for_read(
    mut aligner: Aligner,
    against: List[List[UInt8]],
    seq: List[UInt8],
    anchor: Int,
    moving: Costs,
) raises -> Int:
    """Returns the cluster in `against` that aligns cheapest to `seq`."""
    var mode = _mode(anchor)
    var best = 0
    var best_cost = aligner.distance(Span(against[0]), Span(seq), moving, mode)
    for k in range(1, len(against)):
        guard case .some(cost) = aligner.distance(
            Span(against[k]), Span(seq), moving, mode, max_cost=best_cost - 1
        ) else:
            continue
        if cost < best_cost:
            best = k
            best_cost = cost
    return best


def _place_dropped(
    mut aligner: Aligner,
    mut worker_aligners: List[Aligner],
    made: List[List[UInt8]],
    seqs: List[List[UInt8]],
    builders: List[Int],
    build_anchor: List[Int],
    side: Int,
    moving: Costs,
    threads: Int,
    mut groups: List[List[Int]],
) raises:
    """Assigns any builder reads from a dropped cluster to their nearest surviving cluster consensus."""
    var n = len(seqs)
    var placed = List[Bool](length=n, fill=False)
    for g in groups:
        for r in g:
            placed[r] = True
    var unplaced = List[Int]()
    for r in builders:
        if not placed[r]:
            unplaced.append(r)
    if len(unplaced) == 0:
        return
    var against = _cut(aligner, made, side)
    var drop_workers = thread_count(threads, len(unplaced))
    if drop_workers > 1 and len(unplaced) >= 2:
        while len(worker_aligners) < drop_workers:
            worker_aligners.append(Aligner(warm=False))
        var pool_p = worker_aligners.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var bests = List[Int](length=len(unplaced), fill=0)
        var failed = List[Bool](length=len(unplaced), fill=False)
        var bests_p = bests.unsafe_ptr()
        var failed_p = failed.unsafe_ptr()
        var taken = Atomic[Int64](0)
        var n_unplaced = len(unplaced)

        def place_dropped(
            slot: Int,
        ) {
            mut taken,
            imm n_unplaced,
            imm unplaced,
            imm against,
            imm seqs,
            imm build_anchor,
            imm moving,
            imm pool_p,
            imm bests_p,
            imm failed_p,
        }:
            ref local_aligner = pool_p[unsafe_offset=slot]
            while True:
                var idx = Int(taken.fetch_add(1))
                if idx >= n_unplaced:
                    return
                var r = unplaced[idx]
                try:
                    bests_p[unsafe_offset=idx] = _nearest_cluster_for_read(
                        local_aligner, against, seqs[r], build_anchor[r], moving
                    )
                except:
                    failed_p[unsafe_offset=idx] = True

        spread(place_dropped, drop_workers, drop_workers)
        for idx in range(len(unplaced)):
            var r = unplaced[idx]
            var best = _nearest_cluster_for_read(aligner, against, seqs[r], build_anchor[r], moving) if failed[
                idx
            ] else bests[idx]
            groups[best].append(r)
    else:
        for r in unplaced:
            groups[_nearest_cluster_for_read(aligner, against, seqs[r], build_anchor[r], moving)].append(r)


def _reconcile_pair_runs(
    mut scratch: ConsensusScratch,
    mut made: List[List[UInt8]],
    mut cut: List[List[UInt8]],
    a: Int,
    b: Int,
    runs_a: List[Int],
    runs_b: List[Int],
    seqs: List[List[UInt8]],
    groups: List[List[Int]],
    build_anchor: List[Int],
    strand_of: List[Int],
    side: Int,
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    threads: Int,
) raises -> Bool:
    """Scores all differing homopolymer run pairs between clusters `a` and `b`, updates `made` and `cut`, and returns
    whether any run supports two distinct lengths."""
    var two = False
    var set_a = List[Int]()
    var set_b = List[Int]()
    var pair = List[List[UInt8]]()
    pair.append(cut[0].copy())
    pair.append(cut[1].copy())
    var pair_groups = List[List[Int]]()
    pair_groups.append(groups[a].copy())
    pair_groups.append(groups[b].copy())
    # Align each cluster's reads once against its consensus and reuse across all differing runs.
    var aligned_a = _align_group_reads(
        scratch.aligner, scratch.worker_aligners, pair[0], seqs, pair_groups[0], build_anchor, threads
    )
    var aligned_b = _align_group_reads(
        scratch.aligner, scratch.worker_aligners, pair[1], seqs, pair_groups[1], build_anchor, threads
    )
    for k in range(len(runs_a)):
        var len_a = _run_at(cut[0], runs_a[k])
        var len_b = _run_at(cut[1], runs_b[k])
        var n1 = 0
        var n2 = 0
        var one = -1
        var said = List[List[Int]]()
        var starts: List[Int] = [runs_a[k], runs_b[k]]
        var gain = _two_lengths_from(
            pair,
            starts,
            pair_groups,
            aligned_a,
            aligned_b,
            seqs,
            strand_of,
            homopolymers,
            n1,
            n2,
            one,
            said,
        )
        if gain > options.two_lengths_db:
            two = True
            set_a.append(n1 if len_a < len_b else n2)
            set_b.append(n2 if len_a < len_b else n1)
        elif one > 0:
            set_a.append(one)
            set_b.append(one)
        else:
            set_a.append(len_a)
            set_b.append(len_b)
        if len(said) == 2 and reads_say_one(said[0]):
            set_a[k] = 1
        if len(said) == 2 and reads_say_one(said[1]):
            set_b[k] = 1
    made[a] = _set_runs(made[a].copy(), _shifted(runs_a, len(made[a]) - len(cut[0]) if side == RIGHT else 0), set_a)
    made[b] = _set_runs(made[b].copy(), _shifted(runs_b, len(made[b]) - len(cut[1]) if side == RIGHT else 0), set_b)
    cut = _cut(scratch.aligner, [made[a].copy(), made[b].copy()], side)
    return two


def _reconcile_pair(
    mut scratch: ConsensusScratch,
    mut made: List[List[UInt8]],
    a: Int,
    b: Int,
    seqs: List[List[UInt8]],
    groups: List[List[Int]],
    builders: List[Int],
    build_anchor: List[Int],
    strand_of: List[Int],
    side: Int,
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    telling: List[Bool],
    threads: Int,
    trace: Trace,
    mut runs: List[Int],
    mut single: Bool,
    mut root: List[Int],
) raises:
    """Compares clusters `a` and `b` for equality, minor repeat-unit divergence, or homopolymer-run artifacts."""
    var cut = _cut(scratch.aligner, [made[a].copy(), made[b].copy()], side)
    if cut[0] == cut[1]:
        _join(root, a, b)
        trace.line(CLUSTERED, t"clusters {a} and {b} one: the same consensus")
        return
    if _one_unit_apart(cut[0], cut[1]) and Float64(
        min(_telling(groups[a], telling), _telling(groups[b], telling))
    ) < MIN_UNIT_SPLIT_FREQ * Float64(_telling(builders, telling)):
        _join(root, a, b)
        trace.line(
            CLUSTERED,
            t"clusters {a} and {b} one: a repeat unit apart, the smaller under {MIN_UNIT_SPLIT_FREQ}",
        )
        return
    if not homopolymers.loaded():
        if _apart_by_runs_alone(scratch.aligner, cut[0], cut[1], options.noise_run, runs, single) and single:
            _join(root, a, b)
            trace.line(
                CLUSTERED,
                t"clusters {a} and {b} one: apart by single letters in runs of {options.noise_run} or more",
            )
        else:
            trace.line(CLUSTERED, t"clusters {a} and {b} apart")
        return
    var runs_a = List[Int]()
    var runs_b = List[Int]()
    var only_runs = _run_pairs(scratch.aligner, cut[0], cut[1], options.noise_run, runs_a, runs_b)
    var two = False
    if len(runs_a) > 0:
        two = _reconcile_pair_runs(
            scratch,
            made,
            cut,
            a,
            b,
            runs_a,
            runs_b,
            seqs,
            groups,
            build_anchor,
            strand_of,
            side,
            options,
            homopolymers,
            threads,
        )
    if (only_runs and not two) or cut[0] == cut[1]:
        _join(root, a, b)
    if trace.on(CLUSTERED):
        trace.line(
            CLUSTERED,
            String(
                "clusters ",
                a,
                " and ",
                b,
                ": ",
                len(runs_a),
                " runs apart, ",
                "two lengths at one" if two else "one length at each",
                "; one" if _root(root, a) == _root(root, b) else "; apart",
            ),
        )


def _reconcile_and_merge_pairs(
    mut scratch: ConsensusScratch,
    mut made: List[List[UInt8]],
    seqs: List[List[UInt8]],
    groups: List[List[Int]],
    builders: List[Int],
    build_anchor: List[Int],
    strand_of: List[Int],
    side: Int,
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    telling: List[Bool],
    threads: Int,
    trace: Trace,
    mut root: List[Int],
) raises:
    """Checks all pairs of clusters for equality, minor repeat-unit divergence, or homopolymer-run artifacts."""
    var runs = List[Int]()
    var single = True
    for a in range(len(groups)):
        for b in range(a + 1, len(groups)):
            _reconcile_pair(
                scratch,
                made,
                a,
                b,
                seqs,
                groups,
                builders,
                build_anchor,
                strand_of,
                side,
                options,
                homopolymers,
                telling,
                threads,
                trace,
                runs,
                single,
                root,
            )


def _compact_clusters(
    mut scratch: ConsensusScratch,
    seqs: List[List[UInt8]],
    builders: List[Int],
    build_anchor: List[Int],
    strand_of: List[Int],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    root: List[Int],
    mut groups: List[List[Int]],
    mut made: List[List[UInt8]],
    mut joined: List[Bool],
) raises:
    """Rebuilds merged clusters into `groups`, `made`, and `joined` according to union-find `root`."""
    var num_roots = 0
    for k in range(len(groups)):
        if _root(root, k) == k:
            num_roots += 1
    if len(groups) <= 1 or num_roots <= 1:
        groups = [builders.copy()]
        made = _made(scratch, seqs, groups, build_anchor, strand_of, options, homopolymers, joined)
        return
    var merged = List[List[Int]]()
    var merged_parts = List[Int]()
    var merged_src = List[Int]()
    var rebuild_groups = List[List[Int]]()
    var rebuild_slot = List[Int]()
    for k in range(len(groups)):
        if _root(root, k) != k:
            continue
        var members = List[Int]()
        var parts = 0
        for j in range(len(groups)):
            if _root(root, j) == k:
                members.extend(groups[j].copy())
                parts += 1
        var m_idx = len(merged)
        merged_parts.append(parts)
        merged_src.append(k)
        if parts > 1:
            rebuild_groups.append(members.copy())
            rebuild_slot.append(m_idx)
        merged.append(members^)
    var made_merged = List[List[UInt8]](length=len(merged), fill=List[UInt8]())
    var joined_merged = List[Bool](length=len(merged), fill=True)
    for m_idx in range(len(merged)):
        if merged_parts[m_idx] == 1:
            var src = merged_src[m_idx]
            made_merged[m_idx] = made[src].copy()
            joined_merged[m_idx] = joined[src]
    if len(rebuild_groups) > 0:
        var rebuilt_joined = List[Bool]()
        var rebuilt = _made(
            scratch, seqs, rebuild_groups, build_anchor, strand_of, options, homopolymers, rebuilt_joined
        )
        for r_idx in range(len(rebuild_slot)):
            var m_idx = rebuild_slot[r_idx]
            made_merged[m_idx] = rebuilt[r_idx].copy()
            joined_merged[m_idx] = rebuilt_joined[r_idx]
    groups = merged^
    made = made_merged^
    joined = joined_merged^


def clustered_consensus(
    var seqs: List[List[UInt8]],
    anchors: List[Int] = List[Int](),
    strands: List[Int] = List[Int](),
    max_clusters: Int = 2,
    min_freq: Float64 = 0.25,
    options: ConsensusOptions = ConsensusOptions(),
    homopolymers: HomopolymerModel = HomopolymerModel(),
) raises -> Clustered:
    """At most `max_clusters` consensus sequences of `seqs`, each from the reads nearest it and made as `consensus`
    makes one, and every read's alignment to its cluster's consensus."""
    var scratch = ConsensusScratch()
    return clustered_consensus(scratch, seqs^, anchors, strands, max_clusters, min_freq, options, homopolymers)


def _prepare_builders(anchor_of: List[Int], mut build_anchor: List[Int]) -> List[Int]:
    """Collects non-`INSIDE` reads that build clusters, or falls back to every read anchored as `BOTH`."""
    var n = len(anchor_of)
    var builders = List[Int]()
    for r in range(n):
        if anchor_of[r] != INSIDE:
            builders.append(r)
    if len(builders) == 0:
        for r in range(n):
            builders.append(r)
            build_anchor[r] = BOTH
    return builders^


def _initial_groups(
    mut scratch: ConsensusScratch,
    seqs: List[List[UInt8]],
    builders: List[Int],
    build_anchor: List[Int],
    max_clusters: Int,
    min_freq: Float64,
    options: ConsensusOptions,
) raises -> List[List[Int]]:
    """Splits `builders` via `_first_split` on spanning (or single-sided) reads, else returns a single group."""
    var groups = List[List[Int]]()
    if max_clusters >= 2:
        var spanning = List[Int]()
        for r in builders:
            if build_anchor[r] == BOTH:
                spanning.append(r)
        if len(spanning) >= 2:
            groups = _first_split(scratch, seqs, spanning, BOTH, max_clusters, min_freq, options)
        elif _one_side(builders, build_anchor) != BOTH:
            groups = _first_split(
                scratch, seqs, builders, _one_side(builders, build_anchor), max_clusters, min_freq, options
            )
    if len(groups) <= 1:
        groups = [builders.copy()]
    return groups^


def _made_deferred(
    mut scratch: ConsensusScratch,
    seqs: List[List[UInt8]],
    groups: List[List[Int]],
    build_anchor: List[Int],
    strand_of: List[Int],
    options: ConsensusOptions,
    mut joined: List[Bool],
    mut deferred: List[_DeferredHp],
) raises -> List[List[UInt8]]:
    var k_count = len(groups)
    var out = List[List[UInt8]](length=k_count, fill=List[UInt8]())
    joined = List[Bool](length=k_count, fill=True)
    deferred = List[_DeferredHp](length=k_count, fill=_DeferredHp())
    for k in range(k_count):
        var mine = List[List[UInt8]](capacity=len(groups[k]))
        var mine_anchors = List[Int](capacity=len(groups[k]))
        var mine_strands = List[Int](capacity=len(groups[k]))
        for r in groups[k]:
            mine.append(seqs[r].copy())
            mine_anchors.append(build_anchor[r])
            mine_strands.append(strand_of[r])
        var whole = True
        var def_hp = _DeferredHp()
        out[k] = _consensus_defer_hp(scratch, mine^, mine_anchors, mine_strands, options, whole, def_hp)
        joined[k] = whole
        deferred[k] = def_hp^
    return out^


def _refine_clusters_deferred(
    mut scratch: ConsensusScratch,
    seqs: List[List[UInt8]],
    builders: List[Int],
    build_anchor: List[Int],
    strand_of: List[Int],
    side: Int,
    min_freq: Float64,
    options: ConsensusOptions,
    threads: Int,
    trace: Trace,
    mut groups: List[List[Int]],
    mut made: List[List[UInt8]],
    mut joined: List[Bool],
    mut telling: List[Bool],
    defer_hp: Bool,
    mut deferred: List[_DeferredHp],
    mut dropped_any: Bool,
) raises:
    """Runs up to `MAX_REFINEMENTS` rounds moving builders to their nearest consensus and dropping undersized
    clusters, then places any reads from a dropped cluster."""
    var n = len(seqs)
    var floor = max(1, Int(min_freq * Float64(len(builders)) + 0.999999))
    var label = List[Int](length=n, fill=-1)
    for k in range(len(groups)):
        for r in groups[k]:
            label[r] = k
    for refinement in range(MAX_REFINEMENTS):
        var moved = False
        var moves = 0
        var next = List[List[Int]](length=len(made), fill=List[Int]())
        var against = _cut(scratch.aligner, made, side)
        var bests = List[Int](length=len(builders), fill=0)
        var tells = List[Bool](length=len(builders), fill=False)
        _assign_builders(
            scratch.aligner,
            scratch.worker_aligners,
            against,
            seqs,
            builders,
            build_anchor,
            label,
            threads,
            bests,
            tells,
        )
        for idx in range(len(builders)):
            var r = builders[idx]
            telling[r] = tells[idx]
            if bests[idx] != label[r]:
                moved = True
                moves += 1
                label[r] = bests[idx]
            next[bests[idx]].append(r)
        if trace.on(CLUSTERED):
            trace.line(
                CLUSTERED,
                t"refinement {refinement}: {moves} reads moved, {_sizes(next)} (floor {floor})",
            )
        floor = max(1, Int(min_freq * Float64(_telling(builders, telling)) + 0.999999))
        var kept = List[List[Int]]()
        for g in next:
            if _telling(g, telling) >= floor:
                kept.append(g.copy())
        if len(kept) < len(next):
            groups = kept^
            if len(groups) <= 1:
                break
            for r in builders:
                label[r] = -1
            for k in range(len(groups)):
                for r in groups[k]:
                    label[r] = k
            dropped_any = True
            if defer_hp:
                made = _made_deferred(scratch, seqs, groups, build_anchor, strand_of, options, joined, deferred)
            else:
                made = _made(scratch, seqs, groups, build_anchor, strand_of, options, HomopolymerModel(), joined)
            continue
        if not moved:
            break
        groups = next^
        if defer_hp:
            made = _made_deferred(scratch, seqs, groups, build_anchor, strand_of, options, joined, deferred)
        else:
            made = _made(scratch, seqs, groups, build_anchor, strand_of, options, HomopolymerModel(), joined)
    # A read of a cluster dropped in the last round joins the consensus it differs from least.
    if len(groups) >= 2:
        _place_dropped(
            scratch.aligner,
            scratch.worker_aligners,
            made,
            seqs,
            builders,
            build_anchor,
            side,
            MOVING_COSTS,
            threads,
            groups,
        )


def clustered_consensus(
    mut scratch: ConsensusScratch,
    var seqs: List[List[UInt8]],
    anchors: List[Int] = List[Int](),
    strands: List[Int] = List[Int](),
    max_clusters: Int = 2,
    min_freq: Float64 = 0.25,
    options: ConsensusOptions = ConsensusOptions(),
    homopolymers: HomopolymerModel = HomopolymerModel(),
    place_reads: Bool = True,
) raises -> Clustered:
    """As `clustered_consensus`, reusing `scratch` across calls."""
    options.check()
    var n = len(seqs)
    if max_clusters < 1:
        raise Error(t"max_clusters {max_clusters}: must be 1 or more")
    if not (min_freq >= 0.0 and min_freq <= 1.0):
        raise Error(t"min_freq {min_freq}: must be within 0 and 1")
    _check(n, anchors, strands)
    if options.poa.strand:  # every spanning read on one strand first; then no read turns again
        var given_anchors = anchors.copy() if len(anchors) > 0 else List[Int](length=len(seqs), fill=BOTH)
        var given_strands = strands.copy()
        var turned = _oriented(scratch.aligner, seqs, given_anchors, given_strands)
        var forward = options.copy()
        forward.poa.strand = False
        var out = clustered_consensus(
            scratch, seqs^, anchors, given_strands, max_clusters, min_freq, forward, homopolymers, place_reads
        )
        for r in range(len(turned)):
            out.placements[r].reversed = turned[r]
        return out^
    var anchor_of = anchors.copy() if len(anchors) > 0 else List[Int](length=n, fill=BOTH)
    var strand_of = strands.copy() if len(strands) > 0 else List[Int](length=n, fill=STRAND_UNKNOWN)
    var out = Clustered()
    if n == 0:
        out.consensus.append(List[UInt8]())
        out.members.append(List[Int]())
        out.joined.append(True)
        return out^
    var build_anchor = anchor_of.copy()
    var builders = _prepare_builders(anchor_of, build_anchor)
    var groups = _initial_groups(scratch, seqs, builders, build_anchor, max_clusters, min_freq, options)
    var trace = Trace()
    if trace.on(CLUSTERED):
        trace.line(CLUSTERED, t"{n} reads, {len(builders)} build; first split: {_sizes(groups)}")
    var costs = alignment_costs(options.poa.scoring)
    var threads = options.poa.threads
    var joined = List[Bool]()
    var defer_hp = len(groups) >= 2 and homopolymers.loaded() and options.poa.mode == 0
    var deferred = List[_DeferredHp]()
    var made: List[List[UInt8]]
    if defer_hp:
        made = _made_deferred(scratch, seqs, groups, build_anchor, strand_of, options, joined, deferred)
    else:
        made = _made(scratch, seqs, groups, build_anchor, strand_of, options, homopolymers, joined)
    if len(groups) >= 2:
        var telling = List[Bool](length=n, fill=True)
        var side = _one_side(builders, build_anchor)
        var dropped_any = False
        _refine_clusters_deferred(
            scratch,
            seqs,
            builders,
            build_anchor,
            strand_of,
            side,
            min_freq,
            options,
            threads,
            trace,
            groups,
            made,
            joined,
            telling,
            defer_hp,
            deferred,
            dropped_any,
        )
        if homopolymers.loaded() and len(groups) >= 2:
            if defer_hp and not dropped_any and len(deferred) == len(groups):
                for k in range(len(groups)):
                    if joined[k] and deferred[k].ready:
                        var mine = List[List[UInt8]](capacity=len(groups[k]))
                        for r in groups[k]:
                            mine.append(seqs[r].copy())
                        var unique = List[Int]()
                        var weight = List[Int]()
                        var same_as = List[Int]()
                        _groups(mine, deferred[k].voters, deferred[k].anchors, unique, weight, same_as)
                        var realigned = _Realigned(same_as^)
                        made[k] = _runs(
                            scratch.aligner,
                            made[k].copy(),
                            mine,
                            deferred[k].voters,
                            deferred[k].anchors,
                            homopolymers,
                            deferred[k].strands,
                            realigned,
                            scratch.polish,
                            threads=threads,
                        )
            else:
                made = _made(scratch, seqs, groups, build_anchor, strand_of, options, homopolymers, joined)
        var root = List[Int]()
        for k in range(len(groups)):
            root.append(k)
        _reconcile_and_merge_pairs(
            scratch,
            made,
            seqs,
            groups,
            builders,
            build_anchor,
            strand_of,
            side,
            options,
            homopolymers,
            telling,
            threads,
            trace,
            root,
        )
        _compact_clusters(
            scratch, seqs, builders, build_anchor, strand_of, options, homopolymers, root, groups, made, joined
        )
    var cluster_of = List[Int](length=n, fill=-1)
    for k in range(len(groups)):
        for r in groups[k]:
            cluster_of[r] = k
    if trace.on(CLUSTERED):
        var lengths = String()
        for k in range(len(made)):
            lengths.write(", " if k > 0 else "", len(made[k]))
        trace.line(CLUSTERED, t"{len(groups)} clusters of {_sizes(groups)} reads, {lengths} letters")
    var outlier = _is_outlier(seqs)
    var result = _placed(
        scratch.aligner,
        scratch.worker_aligners,
        made^,
        joined^,
        seqs,
        cluster_of,
        anchor_of,
        costs,
        threads,
        place_reads,
    )
    if outlier:
        scratch.trim()
    else:
        scratch.trim_buffers()
    return result^


def _one_side(builders: List[Int], anchor_of: List[Int]) -> Int:
    """`LEFT` or `RIGHT` when every one of `builders` is anchored there alone, else `BOTH`."""
    var side = anchor_of[builders[0]] if len(builders) > 0 else BOTH
    for r in builders:
        if anchor_of[r] != side:
            return BOTH
    return side if side == LEFT or side == RIGHT else BOTH


def _cut(mut aligner: Aligner, made: List[List[UInt8]], side: Int) raises -> List[List[UInt8]]:
    """`made` as reads anchored at one `side` alone are weighed against it."""
    if side == BOTH or len(made) == 0:
        return made.copy()
    var shortest = 0
    for k in range(len(made)):
        if len(made[k]) < len(made[shortest]):
            shortest = k
    var out = List[List[UInt8]](capacity=len(made))
    for m in made:
        var found = aligner.align(
            Span(m), Span(made[shortest]), Costs.edit(), Mode.PREFIX if side == LEFT else Mode.SUFFIX
        )
        out.append(List[UInt8](Span(m)[0 : found.reference_end] if side == LEFT else Span(m)[found.reference_start :]))
    return out^


def _shifted(at: List[Int], by: Int) -> List[Int]:
    var out = at.copy()
    for k in range(len(out)):
        out[k] += by
    return out^


def _made(
    mut scratch: ConsensusScratch,
    seqs: List[List[UInt8]],
    groups: List[List[Int]],
    build_anchor: List[Int],
    strand_of: List[Int],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    mut joined: List[Bool],
) raises -> List[List[UInt8]]:
    """Each group's consensus (`_consensus_of`), in parallel across groups when `options.poa.threads > 1`."""
    var k_count = len(groups)
    var out = List[List[UInt8]](length=k_count, fill=List[UInt8]())
    joined = List[Bool](length=k_count, fill=True)
    var group_workers = thread_count(options.poa.threads, k_count)
    if group_workers > 1 and k_count >= 2:
        var sub_options = options.copy()
        sub_options.poa.threads = max(1, options.poa.threads // group_workers)
        var failed = List[Bool](length=k_count, fill=False)
        var out_p = out.unsafe_ptr()
        var joined_p = joined.unsafe_ptr()
        var failed_p = failed.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def build_cluster(
            slot: Int,
        ) {
            mut taken,
            imm k_count,
            imm seqs,
            imm groups,
            imm build_anchor,
            imm strand_of,
            imm sub_options,
            imm homopolymers,
            imm out_p,
            imm joined_p,
            imm failed_p,
        }:
            var local_scratch = ConsensusScratch()
            while True:
                var k = Int(taken.fetch_add(1))
                if k >= k_count:
                    return
                var whole = True
                try:
                    out_p[unsafe_offset=k] = _consensus_of(
                        local_scratch, seqs, groups[k], build_anchor, strand_of, sub_options, homopolymers, whole
                    )
                    joined_p[unsafe_offset=k] = whole
                except:
                    failed_p[unsafe_offset=k] = True

        spread(build_cluster, group_workers, group_workers)
        for k in range(k_count):
            if failed[k]:
                var whole = True
                out[k] = _consensus_of(scratch, seqs, groups[k], build_anchor, strand_of, options, homopolymers, whole)
                joined[k] = whole
        return out^

    for k in range(k_count):
        var whole = True
        out[k] = _consensus_of(scratch, seqs, groups[k], build_anchor, strand_of, options, homopolymers, whole)
        joined[k] = whole
    return out^


def _short_of(found: Alignment, consensus: List[UInt8], other: List[UInt8]) -> Bool:
    """Whether a read aligned to `consensus` (`found`) stops short of the letters where `other` differs from it."""
    var shortest = min(len(consensus), len(other))
    var prefix = 0
    while prefix < shortest and consensus[prefix] == other[prefix]:
        prefix += 1
    var suffix = 0
    while suffix < shortest and consensus[len(consensus) - 1 - suffix] == other[len(other) - 1 - suffix]:
        suffix += 1
    var after_suffix = len(consensus) - suffix
    return found.reference_start > min(prefix, after_suffix) or found.reference_end < max(prefix, after_suffix)


def _telling(reads: List[Int], telling: List[Bool]) -> Int:
    var n = 0
    for r in reads:
        if telling[r]:
            n += 1
    return n


def _sizes(groups: List[List[Int]]) -> String:
    var out = String("[")
    for k in range(len(groups)):
        out.write(", " if k > 0 else "", len(groups[k]))
    out.write("]")
    return out^


def _root(root: List[Int], k: Int) -> Int:
    var r = k
    while root[r] != r:
        r = root[r]
    return r


def _join(mut root: List[Int], a: Int, b: Int):
    var ra = _root(root, a)
    var rb = _root(root, b)
    if ra != rb:
        root[max(ra, rb)] = min(ra, rb)


def _locus_order(seqs_batch: List[List[List[UInt8]]]) -> List[UInt64]:
    """Locus indices sorted by descending total read bases, packed as `(bases << 32) | idx`."""
    var n = len(seqs_batch)
    var order = List[UInt64](capacity=n)
    for i in range(n):
        var bases = 0
        for s in seqs_batch[i]:
            bases += len(s)
        order.append((UInt64(bases) << 32) | UInt64(i))
    sort(order)
    order.reverse()
    return order^


def _clustered_batch_parallel(
    seqs_batch: List[List[List[UInt8]]],
    anchors_batch: List[List[Int]],
    strands_batch: List[List[Int]],
    max_clusters: Int,
    min_freq: Float64,
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    workers: Int,
    mut out: List[Clustered],
) raises:
    """Runs `clustered_consensus` over `seqs_batch` across `workers` threads, retrying failures sequentially."""
    var n = len(seqs_batch)
    var order = _locus_order(seqs_batch)
    var sub_options = options.copy()
    sub_options.poa.threads = max(1, options.poa.threads // workers)
    var failed = List[Bool](length=n, fill=False)
    var out_p = out.unsafe_ptr()
    var failed_p = failed.unsafe_ptr()
    var taken = Atomic[Int64](0)
    var has_anchors = len(anchors_batch) > 0
    var has_strands = len(strands_batch) > 0

    def batch_worker(
        slot: Int,
    ) {
        mut taken,
        imm order,
        imm seqs_batch,
        imm anchors_batch,
        imm strands_batch,
        imm has_anchors,
        imm has_strands,
        imm max_clusters,
        imm min_freq,
        imm sub_options,
        imm homopolymers,
        imm out_p,
        imm failed_p,
    }:
        var local_scratch = ConsensusScratch()
        while True:
            var pos = Int(taken.fetch_add(1))
            if pos >= len(order):
                return
            var idx = Int(order[pos] & 0xFFFFFFFF)
            try:
                out_p[unsafe_offset=idx] = clustered_consensus(
                    local_scratch,
                    seqs_batch[idx].copy(),
                    anchors_batch[idx].copy() if has_anchors else List[Int](),
                    strands_batch[idx].copy() if has_strands else List[Int](),
                    max_clusters,
                    min_freq,
                    sub_options,
                    homopolymers,
                )
            except:
                failed_p[unsafe_offset=idx] = True

    spread(batch_worker, workers, workers)
    var scratch = ConsensusScratch()
    for idx in range(n):
        if failed[idx]:
            out[idx] = clustered_consensus(
                scratch,
                seqs_batch[idx].copy(),
                anchors_batch[idx].copy() if has_anchors else List[Int](),
                strands_batch[idx].copy() if has_strands else List[Int](),
                max_clusters,
                min_freq,
                options,
                homopolymers,
            )


def _clustered_batch_serial(
    seqs_batch: List[List[List[UInt8]]],
    anchors_batch: List[List[Int]],
    strands_batch: List[List[Int]],
    max_clusters: Int,
    min_freq: Float64,
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    mut out: List[Clustered],
) raises:
    """Runs `clustered_consensus` sequentially over `seqs_batch`, reusing one `ConsensusScratch`."""
    var scratch = ConsensusScratch()
    for idx in range(len(seqs_batch)):
        out[idx] = clustered_consensus(
            scratch,
            seqs_batch[idx].copy(),
            anchors_batch[idx].copy() if len(anchors_batch) > 0 else List[Int](),
            strands_batch[idx].copy() if len(strands_batch) > 0 else List[Int](),
            max_clusters,
            min_freq,
            options,
            homopolymers,
        )


def clustered_consensus_batch(
    seqs_batch: List[List[List[UInt8]]],
    anchors_batch: List[List[Int]] = List[List[Int]](),
    strands_batch: List[List[Int]] = List[List[Int]](),
    max_clusters: Int = 2,
    min_freq: Float64 = 0.25,
    options: ConsensusOptions = ConsensusOptions(),
    homopolymers: HomopolymerModel = HomopolymerModel(),
) raises -> List[Clustered]:
    """Runs `clustered_consensus` across multiple independent loci in parallel over `options.poa.threads`, reusing
    one `ConsensusScratch` per worker thread."""
    options.check()
    if max_clusters < 1:
        raise Error(t"max_clusters {max_clusters}: must be 1 or more")
    if not (min_freq >= 0.0 and min_freq <= 1.0):
        raise Error(t"min_freq {min_freq}: must be within 0 and 1")
    var n = len(seqs_batch)
    if len(anchors_batch) != 0 and len(anchors_batch) != n:
        raise Error(t"{len(anchors_batch)} anchor lists for {n} loci")
    if len(strands_batch) != 0 and len(strands_batch) != n:
        raise Error(t"{len(strands_batch)} strand lists for {n} loci")
    var out = List[Clustered](capacity=n)
    for _ in range(n):
        out.append(Clustered())
    if n == 0:
        return out^
    var workers = thread_count(options.poa.threads, n)
    if workers > 1 and n >= 2:
        _clustered_batch_parallel(
            seqs_batch, anchors_batch, strands_batch, max_clusters, min_freq, options, homopolymers, workers, out
        )
    else:
        _clustered_batch_serial(
            seqs_batch, anchors_batch, strands_batch, max_clusters, min_freq, options, homopolymers, out
        )
    return out^
