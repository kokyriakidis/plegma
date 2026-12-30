"""What `clustered_consensus` and `phased_consensus` give: clusters of reads, each with its consensus made as
`consensus` makes one, and every read placed in its cluster's consensus (`Placement`, a CIGAR at the scoring's
costs, `alignment_costs`)."""

from std.atomic import Atomic
from std.math import sqrt
from std.sys import simd_width_of

from karan import Aligner, Alignment, Band, Costs, Mode, Ties
from karan.common import spread, thread_count

from .consensus import ConsensusOptions, ConsensusScratch, _consensus_inner
from .homopolymer import STRAND_UNKNOWN, HomopolymerModel
from .alphabet import reverse_complement
from .kernel import BOTH, INSIDE, LEFT, RIGHT, Scoring
from .sweep import SweepScratch, is_symmetric_two_piece, sweep_distance_two_piece


@fieldwise_init
struct Placement(Copyable, Movable):
    """A read's alignment to its cluster's consensus: the `cluster`; the CIGAR (`=`, `X`, `I` a letter the read has
    and the consensus not, `D` one the consensus has and the read not), its `cost` under the scoring's costs, and
    the spans it covers, consensus letters `consensus_start ..< consensus_end` and read letters `read_start ..<
    read_end` (a read anchored at one end, or inside, covers part of the consensus); and its `margin`, how much more
    the next cheapest cluster costs it: 0 where its cluster placed it, or where two clusters tie; `reversed` when,
    under `options.poa.strand`, the read was reverse-complemented to the others' strand (the CIGAR is the reverse
    complement's)."""

    var cluster: Int
    var cigar: String
    var cost: Int
    var consensus_start: Int
    var consensus_end: Int
    var read_start: Int
    var read_end: Int
    var margin: Int
    var reversed: Bool


struct Clustered(Movable):
    """`clustered_consensus`'s outcome: per cluster its `consensus`, its `members` (read indices, in input order)
    and whether it is `joined`; per read its `placements` entry."""

    var consensus: List[List[UInt8]]
    var members: List[List[Int]]
    var joined: List[Bool]
    var placements: List[Placement]

    def __init__(out self):
        self.consensus = List[List[UInt8]]()
        self.members = List[List[Int]]()
        self.joined = List[Bool]()
        self.placements = List[Placement]()


def alignment_costs(scoring: Scoring) raises -> Costs:
    """`scoring` as costs, twice its scores so an odd match converts exactly: a mismatch costs 2 (mismatch +
    match), a gap letter 2 extend + match over 2 opens. Globally the least costly alignment is the best-scoring one."""
    var per_match = Int(scoring.match_score)
    var mismatch = 2 * (Int(scoring.mismatch) + per_match)
    if scoring.convex() and 2 * Int(scoring.extend2) + per_match > 0:
        return Costs.two_piece(
            mismatch,
            2 * Int(scoring.open1),
            2 * Int(scoring.extend1) + per_match,
            2 * Int(scoring.open2),
            2 * Int(scoring.extend2) + per_match,
        )
    return Costs.affine(mismatch, 2 * Int(scoring.open1), 2 * Int(scoring.extend1) + per_match)


comptime _WFA_ADAPTIVE_MAX = 2048
"""Maximum adaptive WFA cost cap before switching symmetric two-piece `GLOBAL`/`PREFIX`/`SUFFIX` distance to SIMD
Suzuki-Kasahara difference sweep."""
comptime _SWEEP_I8_LANES = simd_width_of[DType.int8]()
comptime _MAX_SWEEP_CELLS = 300_000_000


def _affine_crossover_strict(costs: Costs) raises -> Tuple[Costs, Int]:
    """For symmetric two-piece affine costs, returns `(1-piece affine costs, strict limit)` where any alignment with
    cost `< limit` cannot even tie the second gap piece (preserving exact `Ties.LEFT` tracebacks)."""
    if (
        costs.opening2 >= 0
        and costs.deletion_opening == costs.opening
        and costs.deletion_extension == costs.extension
        and costs.deletion_opening2 == costs.opening2
        and costs.deletion_extension2 == costs.extension2
        and costs.extension > costs.extension2
        and costs.opening2 > costs.opening
    ):
        var diff_o = costs.opening2 - costs.opening
        var diff_e = costs.extension - costs.extension2
        var k_tie = (diff_o + diff_e - 1) // diff_e
        var limit = costs.opening2 + k_tie * costs.extension2
        return (Costs.affine(costs.mismatch, costs.opening, costs.extension), limit)
    return (costs, 0)


@inline(.always)
def _can_sweep(ref_len: Int, q_len: Int, costs: Costs, mode: Mode) -> Bool:
    return (
        is_symmetric_two_piece(costs)
        and (mode == Mode.GLOBAL or mode == Mode.PREFIX or mode == Mode.SUFFIX)
        and ref_len > 0
        and q_len > 0
        and ref_len * q_len <= _MAX_SWEEP_CELLS
    )


@inline(.always)
def _overhang_lb(ref_len: Int, q_len: Int, costs: Costs, mode: Mode) -> Int:
    if mode == Mode.PREFIX or mode == Mode.SUFFIX:
        return _costs_gap(costs, max(0, q_len - ref_len))
    if mode == Mode.GLOBAL:
        return _costs_gap(costs, abs(q_len - ref_len))
    return 0


def _affine_crossover(costs: Costs) raises -> Tuple[Costs, Int]:
    """For symmetric two-piece affine costs, returns `(1-piece affine costs, crossover limit)` where any alignment
    with total cost `< limit` cannot benefit from the second gap piece; else `(costs, 0)`."""
    if (
        costs.opening2 >= 0
        and costs.deletion_opening == costs.opening
        and costs.deletion_extension == costs.extension
        and costs.deletion_opening2 == costs.opening2
        and costs.deletion_extension2 == costs.extension2
        and costs.extension > costs.extension2
        and costs.opening2 > costs.opening
    ):
        var k_cross = (costs.opening2 - costs.opening) // (costs.extension - costs.extension2) + 1
        var limit = costs.opening2 + k_cross * costs.extension2
        return (Costs.affine(costs.mismatch, costs.opening, costs.extension), limit)
    return (costs, 0)


@inline(.always)
def _costs_gap(costs: Costs, k: Int) -> Int:
    """Exact cost of a symmetric gap of length `k` under `costs`."""
    if k <= 0:
        return 0
    var g1 = costs.opening + k * costs.extension
    if costs.opening2 >= 0:
        var g2 = costs.opening2 + k * costs.extension2
        return min(g1, g2)
    return g1


@inline(.always)
def _max_gap_for_cost(costs: Costs, cap: Int) -> Int:
    """Exact largest single-gap length achievable with cost `<= cap` under symmetric `costs`."""
    var best = 0
    if cap >= costs.opening and costs.extension > 0:
        best = (cap - costs.opening) // costs.extension
    if costs.opening2 >= 0 and cap >= costs.opening2 and costs.extension2 > 0:
        var k2 = (cap - costs.opening2) // costs.extension2
        if k2 > best:
            best = k2
    return best


@inline(.always)
def _distance_fast(
    mut aligner: Aligner,
    reference: ImmSpan[UInt8, _],
    query: ImmSpan[UInt8, _],
    costs: Costs,
    affine: Costs,
    limit: Int,
    mode: Mode,
) raises -> Int:
    """Exact `aligner.distance`, trying 3-layer 1-piece affine WFA first when below the 2-piece crossover limit."""
    if limit > 0:
        guard case .some(d) = aligner.distance(reference, query, affine, mode, max_cost=limit - 1) else:
            return aligner.distance(reference, query, costs, mode)
        return d
    return aligner.distance(reference, query, costs, mode)


@inline(.always)
def _wfa_sweep_cap(ref_len: Int, q_len: Int, costs: Costs) -> Int:
    """Cell-budget- and SIMD-width-aware cost cap where bounded 2-piece WFA hands off to `_sweep_core`."""
    var cells = ref_len * q_len
    if cells <= 0:
        return 0
    var mm = costs.mismatch
    var o1 = costs.opening
    var e1 = costs.extension
    var o2 = costs.opening2
    var e2 = costs.extension2
    if (mm & 1) == 0 and (o1 & 1) == 0 and (e1 & 1) == 0 and (o2 & 1) == 0 and (e2 & 1) == 0:
        mm >>= 1
        o1 >>= 1
        e1 >>= 1
        o2 >>= 1
        e2 >>= 1
    var use_i8 = 5 * (o2 + e2) < 127 and mm <= 126 and 2 * (o1 + e1) <= 126
    var lanes = _SWEEP_I8_LANES if use_i8 else (_SWEEP_I8_LANES >> 1)
    var raw = Int(sqrt(Float64(cells // max(1, lanes))))
    return min(raw, _WFA_ADAPTIVE_MAX)


@inline(.always)
def _max_gap_del_ins(costs: Costs, cap: Int) -> Tuple[Int, Int]:
    """Exact largest single-gap deletion and insertion lengths achievable with cost `<= cap`, or `(-1, -1)` if
    `costs` has negative openings/mismatch or non-positive extensions."""
    if (
        costs.opening < 0
        or costs.extension <= 0
        or costs.deletion_opening < 0
        or costs.deletion_extension <= 0
        or (costs.opening2 >= 0 and costs.extension2 <= 0)
        or (costs.deletion_opening2 >= 0 and costs.deletion_extension2 <= 0)
        or costs.mismatch < 0
    ):
        return (-1, -1)
    var max_ins = 0
    if cap >= costs.opening:
        max_ins = (cap - costs.opening) // costs.extension
    if costs.opening2 >= 0 and cap >= costs.opening2:
        var k2 = (cap - costs.opening2) // costs.extension2
        if k2 > max_ins:
            max_ins = k2
    var max_del = 0
    if cap >= costs.deletion_opening:
        max_del = (cap - costs.deletion_opening) // costs.deletion_extension
    if costs.deletion_opening2 >= 0 and cap >= costs.deletion_opening2:
        var d2 = (cap - costs.deletion_opening2) // costs.deletion_extension2
        if d2 > max_del:
            max_del = d2
    return (max_del, max_ins)


@inline(.always)
def _sweep_bounded_ref_slice(
    reference: ImmSpan[UInt8, _],
    query: ImmSpan[UInt8, _],
    costs: Costs,
    mode: Mode,
    mut sweep: SweepScratch,
    cap: Int = Int.max,
) -> Int:
    """Exact `sweep_distance_two_piece` whenever the true distance is `<= cap` (otherwise a sound upper bound `> cap`),
    trimming `reference` for `PREFIX`/`SUFFIX` to the cost-reachable span."""
    var clen = len(reference)
    var slen = len(query)
    if (mode == Mode.PREFIX or mode == Mode.SUFFIX) and clen > slen and slen > 0:
        var ub = min(cap, _costs_gap(costs, slen))
        var max_del = _max_gap_for_cost(costs, ub)
        var take = slen + max_del
        if take < clen:
            if mode == Mode.PREFIX:
                return sweep_distance_two_piece(reference[0:take], query, costs, mode, sweep)
            return sweep_distance_two_piece(reference[clen - take : clen], query, costs, mode, sweep)
    return sweep_distance_two_piece(reference, query, costs, mode, sweep)


@inline(.always)
def _distance_capped_banded(
    mut aligner: Aligner,
    reference: ImmSpan[UInt8, _],
    query: ImmSpan[UInt8, _],
    costs: Costs,
    mode: Mode,
    max_cost: Int,
) raises -> Optional[Int]:
    """Exact `aligner.distance(..., max_cost=max_cost)` restricting `PREFIX`/`SUFFIX` free-end searches to the exact
    cost-reachable reference slice and diagonal band."""
    if max_cost < 0:
        return None
    var clen = len(reference)
    var slen = len(query)
    if (mode == Mode.PREFIX or mode == Mode.SUFFIX) and clen > 0 and slen > 0:
        var max_del, max_ins = _max_gap_del_ins(costs, max_cost)
        if max_del >= 0:
            if slen - clen > max_ins:
                return None
            if mode == Mode.PREFIX:
                var take = min(clen, slen + max_del)
                return aligner.distance(
                    reference[0:take], query, costs, mode, max_cost=max_cost, band=Band(-max_ins, max_del)
                )
            var start = max(0, clen - slen - max_del)
            var rslice = reference[start:clen]
            var target = len(rslice) - slen
            return aligner.distance(
                rslice, query, costs, mode, max_cost=max_cost, band=Band(target - max_del, target + max_ins)
            )
    return aligner.distance(reference, query, costs, mode, max_cost=max_cost)


@inline(.always)
def _distance_bounded(
    mut aligner: Aligner,
    reference: ImmSpan[UInt8, _],
    query: ImmSpan[UInt8, _],
    costs: Costs,
    affine: Costs,
    limit: Int,
    mode: Mode,
    max_cost: Int,
) raises -> Optional[Int]:
    """Exact bounded `aligner.distance`, using 3-layer 1-piece affine WFA when `max_cost < limit`."""
    if limit > 0 and max_cost < limit:
        return _distance_capped_banded(aligner, reference, query, affine, mode, max_cost)
    return _distance_capped_banded(aligner, reference, query, costs, mode, max_cost)


def _distance_fast_sw(
    mut aligner: Aligner,
    mut sweep: SweepScratch,
    reference: ImmSpan[UInt8, _],
    query: ImmSpan[UInt8, _],
    costs: Costs,
    affine: Costs,
    limit: Int,
    mode: Mode,
) raises -> Int:
    """Exact `aligner.distance`, trying 1-piece affine below `limit`, bounded 2-piece WFA up to an adaptive cell-budget
    cap, then L1-resident SIMD Suzuki-Kasahara sweep."""
    if limit > 0:
        guard case .some(d) = _distance_capped_banded(aligner, reference, query, affine, mode, limit - 1) else:
            if _can_sweep(len(reference), len(query), costs, mode):
                var wcap = _wfa_sweep_cap(len(reference), len(query), costs)
                if wcap >= limit:
                    guard case .some(dw) = _distance_capped_banded(aligner, reference, query, costs, mode, wcap) else:
                        return _sweep_bounded_ref_slice(reference, query, costs, mode, sweep)
                    return dw
                return _sweep_bounded_ref_slice(reference, query, costs, mode, sweep)
            return aligner.distance(reference, query, costs, mode)
        return d
    return aligner.distance(reference, query, costs, mode)


def _distance_bounded_sw(
    mut aligner: Aligner,
    mut sweep: SweepScratch,
    reference: ImmSpan[UInt8, _],
    query: ImmSpan[UInt8, _],
    costs: Costs,
    affine: Costs,
    limit: Int,
    mode: Mode,
    max_cost: Int,
    proved_lb: Int = 0,
) raises -> Optional[Int]:
    """Exact bounded `aligner.distance`, switching to SIMD Suzuki-Kasahara sweep when `max_cost` exceeds the adaptive
    WFA cap (or skipping WFA when `proved_lb` already exceeds that cap)."""
    if max_cost < 0 or proved_lb > max_cost:
        return None
    if limit > 0 and max_cost < limit:
        return _distance_capped_banded(aligner, reference, query, affine, mode, max_cost)
    if _can_sweep(len(reference), len(query), costs, mode):
        var wcap = _wfa_sweep_cap(len(reference), len(query), costs)
        if max_cost > wcap:
            if wcap >= limit and proved_lb <= wcap:
                guard case .some(dw) = _distance_capped_banded(aligner, reference, query, costs, mode, wcap) else:
                    var ds = _sweep_bounded_ref_slice(reference, query, costs, mode, sweep, max_cost)
                    return Optional[Int](ds) if ds <= max_cost else Optional[Int](None)
                return dw
            var ds = _sweep_bounded_ref_slice(reference, query, costs, mode, sweep, max_cost)
            return Optional[Int](ds) if ds <= max_cost else Optional[Int](None)
    return _distance_capped_banded(aligner, reference, query, costs, mode, max_cost)


def _mode(anchor: Int) -> Mode:
    """How a read anchored so aligns to a consensus: whole (`BOTH`), from its start (`LEFT`, the consensus's end
    free), to its end (`RIGHT`), or anywhere inside it (`INSIDE`)."""
    match anchor:
        case == LEFT:
            return Mode.PREFIX
        case == RIGHT:
            return Mode.SUFFIX
        case == INSIDE:
            return Mode.INFIX
        case _:
            return Mode.GLOBAL


def _aligned(
    mut aligner: Aligner, consensus: List[UInt8], seq: List[UInt8], anchor: Int, costs: Costs
) raises -> Alignment:
    return aligner.align(Span(consensus), Span(seq), costs, _mode(anchor), ties=Ties.LEFT)


def _oriented(
    mut aligner: Aligner, mut seqs: List[List[UInt8]], anchors: List[Int], mut strands: List[Int]
) raises -> List[Bool]:
    """`options.poa.strand` for several consensus sequences: each spanning read (`BOTH`) turned to the longest
    spanning read's strand where its reverse complement is nearer that read (unit edit distance), its `strands` entry
    swapped (0 and 1) with it; one-sided reads as given, as `poa`'s strand check leaves them. Which reads turned."""
    var turned = List[Bool](length=len(seqs), fill=False)
    var longest = -1
    for r in range(len(seqs)):
        if anchors[r] == BOTH and (longest < 0 or len(seqs[r]) > len(seqs[longest])):
            longest = r
    if longest < 0:
        return turned^
    var guide = seqs[longest].copy()
    for r in range(len(seqs)):
        if r == longest or anchors[r] != BOTH:
            continue
        var other = reverse_complement(seqs[r])
        var as_given = aligner.distance(Span(guide), Span(seqs[r]), Costs.edit(), Mode.GLOBAL)
        if aligner.distance(Span(guide), Span(other), Costs.edit(), Mode.GLOBAL) < as_given:
            seqs[r] = other^
            turned[r] = True
            if len(strands) > 0 and strands[r] != STRAND_UNKNOWN:
                strands[r] = 1 - strands[r]
    return turned^


def _consensus_of(
    mut scratch: ConsensusScratch,
    seqs: List[List[UInt8]],
    reads: List[Int],
    anchors: List[Int],
    strands: List[Int],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    mut joined: Bool,
) raises -> List[UInt8]:
    """The consensus of `reads` alone, reusing `scratch`; of two sides not joined, the longer, and `joined` False."""
    var mine = List[List[UInt8]](capacity=len(reads))
    var mine_anchors = List[Int](capacity=len(reads))
    var mine_strands = List[Int](capacity=len(reads))
    for r in reads:
        mine.append(seqs[r].copy())
        mine_anchors.append(anchors[r])
        mine_strands.append(strands[r])
    var parts = _consensus_inner(scratch, mine^, mine_anchors, mine_strands, options, homopolymers, False)
    joined = len(parts) == 1
    var best = 1 if len(parts) > 1 and len(parts[1]) > len(parts[0]) else 0
    var chosen = List[UInt8]()
    swap(chosen, parts[best])
    return chosen^


def _place_one(
    mut aligner: Aligner,
    made: List[List[UInt8]],
    seq: List[UInt8],
    given_cluster: Int,
    anchor: Int,
    costs: Costs,
    compute_cigars: Bool = True,
    affine: Costs = Costs.edit(),
    limit: Int = 0,
) raises -> Placement:
    """Places a single read against its assigned cluster or the cheapest cluster, computing its margin."""
    var sw = SweepScratch()
    return _place_one_with_sweep(aligner, sw, made, seq, given_cluster, anchor, costs, compute_cigars, affine, limit)


def _place_one_with_sweep(
    mut aligner: Aligner,
    mut sw: SweepScratch,
    made: List[List[UInt8]],
    seq: List[UInt8],
    given_cluster: Int,
    anchor: Int,
    costs: Costs,
    compute_cigars: Bool = True,
    affine: Costs = Costs.edit(),
    limit: Int = 0,
) raises -> Placement:
    """Places a single read using a caller-owned reusable `SweepScratch`."""
    var mode = _mode(anchor)
    if not compute_cigars:
        if given_cluster >= 0:
            return Placement(given_cluster, String(), 0, 0, 0, 0, 0, 0, False)
        if len(made) == 2 and made[0] == made[1]:
            return Placement(0, String(), 0, 0, 0, 0, 0, 0, False)
        var n_c = len(made)
        var order = List[Int](capacity=n_c)
        var lbs = List[Int](capacity=n_c)
        for k in range(n_c):
            order.append(k)
            lbs.append(_overhang_lb(len(made[k]), len(seq), costs, mode))
        # Insertion sort ascending by overhang lower bound (ties keep smaller k first).
        for a in range(1, n_c):
            var idx = order[a]
            var lb = lbs[idx]
            var b = a
            while b > 0 and lbs[order[b - 1]] > lb:
                order[b] = order[b - 1]
                b -= 1
            order[b] = idx
        var best = order[0]
        var best_cost = _distance_fast_sw(aligner, sw, Span(made[best]), Span(seq), costs, affine, limit, mode)
        for a in range(1, n_c):
            var k = order[a]
            var cap = best_cost if k < best else best_cost - 1
            if lbs[k] > cap:
                continue
            guard case .some(cost) = _distance_bounded_sw(
                aligner, sw, Span(made[k]), Span(seq), costs, affine, limit, mode, cap
            ) else:
                continue
            if cost < best_cost or (cost == best_cost and k < best):
                best = k
                best_cost = cost
        return Placement(best, String(), best_cost, 0, 0, 0, 0, 0, False)

    var best = given_cluster
    var margin = 0
    if best < 0:
        best = 0
        if len(made) >= 2:
            var best_cost = _distance_fast(aligner, Span(made[0]), Span(seq), costs, affine, limit, mode)
            var second = -1
            for k in range(1, len(made)):
                var cost = _distance_fast(aligner, Span(made[k]), Span(seq), costs, affine, limit, mode)
                if cost < best_cost:
                    second = best_cost
                    best = k
                    best_cost = cost
                elif second < 0 or cost < second:
                    second = cost
            if second >= 0:
                margin = second - best_cost
    var found = _aligned(aligner, made[best], seq, anchor, costs)
    return Placement(
        best,
        found.cigar,
        found.cost,
        found.reference_start,
        found.reference_end,
        found.query_start,
        found.query_end,
        margin,
        False,
    )


def _placed(
    mut aligner: Aligner,
    var made: List[List[UInt8]],
    var joined: List[Bool],
    seqs: List[List[UInt8]],
    cluster_of: List[Int],
    anchors: List[Int],
    costs: Costs,
    threads: Int = 1,
    compute_cigars: Bool = True,
) raises -> Clustered:
    var pool = List[Aligner]()
    return _placed(aligner, pool, made^, joined^, seqs, cluster_of, anchors, costs, threads, compute_cigars)


def _placed(
    mut aligner: Aligner,
    mut worker_aligners: List[Aligner],
    var made: List[List[UInt8]],
    var joined: List[Bool],
    seqs: List[List[UInt8]],
    cluster_of: List[Int],
    anchors: List[Int],
    costs: Costs,
    threads: Int = 1,
    compute_cigars: Bool = True,
) raises -> Clustered:
    """The clusters' consensus sequences `made` (each `joined` or not) with every read placed, in parallel when
    `threads > 1`."""
    var out = Clustered()
    out.consensus = made^
    out.joined = joined^
    out.members = List[List[Int]](length=len(out.consensus), fill=List[Int]())
    var n = len(seqs)
    if not compute_cigars:
        var any_unassigned = False
        for r in range(n):
            if cluster_of[r] < 0:
                any_unassigned = True
                break
        if not any_unassigned:
            out.placements = List[Placement](capacity=n)
            for r in range(n):
                var c = cluster_of[r]
                out.members[c].append(r)
                out.placements.append(Placement(c, String(), 0, 0, 0, 0, 0, 0, False))
            return out^

    var affine, limit = _affine_crossover(costs)
    var workers = thread_count(threads, n)
    if workers > 1 and n >= 2:
        while len(worker_aligners) < workers:
            worker_aligners.append(Aligner(warm=False))
        var pool_p = worker_aligners.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var order = List[UInt64](capacity=n)
        var n_clusters = max(1, len(out.consensus))
        for r in range(n):
            var weight_r = len(seqs[r]) * (n_clusters if cluster_of[r] < 0 else 1)
            order.append((UInt64(weight_r) << 32) | UInt64(r))
        sort(order)
        order.reverse()
        var placements = List[Placement](length=n, fill=Placement(0, String(), 0, 0, 0, 0, 0, 0, False))
        var failed = List[Bool](length=n, fill=False)
        var placements_p = placements.unsafe_ptr()
        var failed_p = failed.unsafe_ptr()
        var taken = Atomic[Int64](0)
        ref consensus_list = out.consensus

        def place_worker(
            slot: Int,
        ) {
            mut taken,
            imm order,
            imm consensus_list,
            imm seqs,
            imm cluster_of,
            imm anchors,
            imm costs,
            imm compute_cigars,
            imm affine,
            imm limit,
            imm pool_p,
            imm placements_p,
            imm failed_p,
        }:
            ref local_aligner = pool_p[unsafe_offset=slot]
            var local_sw = SweepScratch()
            while True:
                var idx = Int(taken.fetch_add(1))
                if idx >= len(order):
                    return
                var r = Int(order[idx] & 0xFFFFFFFF)
                try:
                    placements_p[unsafe_offset=r] = _place_one_with_sweep(
                        local_aligner,
                        local_sw,
                        consensus_list,
                        seqs[r],
                        cluster_of[r],
                        anchors[r],
                        costs,
                        compute_cigars,
                        affine,
                        limit,
                    )
                except:
                    failed_p[unsafe_offset=r] = True

        spread(place_worker, workers, workers)
        var sw_fb = SweepScratch()
        for r in range(n):
            if failed[r]:
                placements[r] = _place_one_with_sweep(
                    aligner,
                    sw_fb,
                    out.consensus,
                    seqs[r],
                    cluster_of[r],
                    anchors[r],
                    costs,
                    compute_cigars,
                    affine,
                    limit,
                )
            out.members[placements[r].cluster].append(r)
        out.placements = placements^
        return out^

    var sw = SweepScratch()
    for r in range(n):
        var p = _place_one_with_sweep(
            aligner, sw, out.consensus, seqs[r], cluster_of[r], anchors[r], costs, compute_cigars, affine, limit
        )
        out.members[p.cluster].append(r)
        out.placements.append(p^)
    return out^
