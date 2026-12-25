"""What `clustered_consensus` and `phased_consensus` give: clusters of reads, each with its consensus made as
`consensus` makes one, and every read placed in its cluster's consensus (`Placement`, a CIGAR at the scoring's
costs, `alignment_costs`)."""

from std.atomic import Atomic

from karan import Aligner, Alignment, Costs, Mode, Ties
from karan.common import spread, thread_count

from .consensus import ConsensusOptions, ConsensusScratch, _consensus_inner
from .homopolymer import STRAND_UNKNOWN, HomopolymerModel
from .alphabet import reverse_complement
from .kernel import BOTH, INSIDE, LEFT, RIGHT, Scoring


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
        return aligner.distance(reference, query, affine, mode, max_cost=max_cost)
    return aligner.distance(reference, query, costs, mode, max_cost=max_cost)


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
    var mode = _mode(anchor)
    if not compute_cigars:
        if given_cluster >= 0:
            return Placement(given_cluster, String(), 0, 0, 0, 0, 0, 0, False)
        var best = 0
        var best_cost = _distance_fast(aligner, Span(made[0]), Span(seq), costs, affine, limit, mode)
        for k in range(1, len(made)):
            guard case .some(cost) = _distance_bounded(
                aligner, Span(made[k]), Span(seq), costs, affine, limit, mode, best_cost - 1
            ) else:
                continue
            if cost < best_cost:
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
            while True:
                var idx = Int(taken.fetch_add(1))
                if idx >= len(order):
                    return
                var r = Int(order[idx] & 0xFFFFFFFF)
                try:
                    placements_p[unsafe_offset=r] = _place_one(
                        local_aligner,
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
        for r in range(n):
            if failed[r]:
                placements[r] = _place_one(
                    aligner, out.consensus, seqs[r], cluster_of[r], anchors[r], costs, compute_cigars, affine, limit
                )
            out.members[placements[r].cluster].append(r)
        out.placements = placements^
        return out^

    for r in range(n):
        var p = _place_one(
            aligner, out.consensus, seqs[r], cluster_of[r], anchors[r], costs, compute_cigars, affine, limit
        )
        out.members[p.cluster].append(r)
        out.placements.append(p^)
    return out^
