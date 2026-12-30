"""A diploid caller's region: its two haplotypes' consensus sequences, from reads a phase set labels
(`phased_region`) or, where none holds both haplotypes' reads, from clusters of the reads spanning it
(`clustered_region`), with the rules that decide which reads make them. Moved from pgphaseMojo's msa.mojo (7a2c50d),
output for output.

- `phased_region`: the phase set's reads labelled haplotype 1 or 2 (spanning ones alone over a homopolymer), topped
  up with unlabelled reads where a haplotype has fewer than MIN_LABELLED_PER_HAP labelled.
- `clustered_region`: the spanning reads clustered. A cluster of fewer than MIN_HAP_READS mapped reads stands only
  where the reads over one end bear it out (`_thin_unheld`); otherwise the spanning reads are clustered again with
  clusters of MIN_HAP_READS at least. A two-cluster call that few reads span takes the reads over one end that fit
  one consensus better (`_polish_thin`).
"""

from std.collections import Dict
from std.math import exp, log

from karan import Aligner, Costs, Mode

from .clustered import clustered_consensus
from .consensus import ConsensusOptions, ConsensusScratch
from .homopolymer import HomopolymerModel
from .kernel import BOTH, INSIDE, LEFT
from .phased import phased_consensus
from .placement import (
    Clustered,
    _WFA_ADAPTIVE_MAX,
    _sweep_bounded_ref_slice,
    _wfa_sweep_cap,
    _affine_crossover,
    _can_sweep,
    _costs_gap,
    _distance_bounded,
    _distance_bounded_sw,
    _distance_fast,
    _max_gap_for_cost,
)

comptime MIN_HAP_READS = 2
"""The reads a haplotype's cluster needs, alone or borne out by reads over an end."""
comptime MIN_LABELLED_PER_HAP = 8
"""`phased_region`: below this many labelled reads on a haplotype, unlabelled reads join."""
comptime THIN_SPAN_POLISH_MAX = 10
"""`clustered_region`: a two-cluster call with fewer spanning reads in a cluster takes the reads over an end."""
comptime MAX_READ_SEGMENT = 50000
"""Longer read segments make no consensus."""
comptime AMBIGUITY_MARGIN = 24
"""How much better a read over an end must fit one consensus than the other to count for it."""
comptime CLUSTERED_TWO_LENGTHS_DB = 18.0
"""`two_lengths_db` of the clusters' consensus sequences."""
comptime PHASED_TWO_LENGTHS_DB = 5.0
"""`two_lengths_db` of the phased consensus sequences."""
comptime LABEL_SHARE = 0.8
"""`_labels_split`: the share of a cluster's labelled bearers on one haplotype (pgphase's STITCH_MIN_SHARE)."""
comptime FOREIGN_COPY_ALPHA = 1e-3
"""`_thin_stands`: the binomial level below which a cluster's bearers are too few for even haplotypes."""


struct RegionReads(Movable, Sized):
    """A region's reads, in the caller's order: per read its letters (ACGTN), its anchor (`BOTH`, `LEFT`, `RIGHT`,
    `INSIDE`), whether it `spans` the region (both ends, or one across a deletion past the other), its strand, its
    haplotype label (1 or 2, 0 for none), its phase set, and whether it is `mapped` (MAPQ 1 or more: a MAPQ 0 read
    joins a consensus but neither makes nor bears out a haplotype alone)."""

    var seqs: List[List[UInt8]]
    var anchors: List[Int]
    var spans: List[Bool]
    var strands: List[Int]
    var haps: List[Int]
    var phase_sets: List[Int64]
    var mapped: List[Bool]

    def __init__(out self):
        self.seqs = List[List[UInt8]]()
        self.anchors = List[Int]()
        self.spans = List[Bool]()
        self.strands = List[Int]()
        self.haps = List[Int]()
        self.phase_sets = List[Int64]()
        self.mapped = List[Bool]()

    def add(
        mut self, var seq: List[UInt8], anchor: Int, spans: Bool, strand: Int, hap: Int, phase_set: Int64, mapped: Bool
    ):
        self.seqs.append(seq^)
        self.anchors.append(anchor)
        self.spans.append(spans)
        self.strands.append(strand)
        self.haps.append(hap)
        self.phase_sets.append(phase_set)
        self.mapped.append(mapped)

    def __len__(self) -> Int:
        return len(self.seqs)


struct ThinCheck(Copyable, Movable):
    """`clustered_region`'s check of a thin cluster, for the caller's trace: whether it ran (`checked`), the two
    clusters' sizes in spanning reads, the reads over an end fitting each (`votes`), those votes' phasing labels
    (`labels`: cluster 0's haplotype 1 and 2, then cluster 1's), the cluster no read over an end bears out (`thin`,
    -1 for none: the spanning reads were then clustered again) and the spanning reads (`spanning`)."""

    var checked: Bool
    var sizes: List[Int]
    var votes: List[Int]
    var labels: List[Int]
    var thin: Int
    var spanning: Int

    def __init__(out self):
        self.checked = False
        self.sizes = List[Int](length=2, fill=0)
        self.votes = List[Int](length=2, fill=0)
        self.labels = List[Int](length=4, fill=0)
        self.thin = -1
        self.spanning = 0


struct RegionConsensus(Movable):
    """A region's consensus sequences: `clustered` (its `placements[k]` the read `reads[k]`, an index into the
    `RegionReads`; only the first `labelled` count as placed, the rest were unlabelled reads that helped), and the
    thin-cluster check (`thin`). No `reads`: the region made none (no reads to take, or a segment too long)."""

    var clustered: Clustered
    var reads: List[Int]
    var labelled: Int
    var thin: ThinCheck

    def __init__(out self):
        self.clustered = Clustered()
        self.reads = List[Int]()
        self.labelled = 0
        self.thin = ThinCheck()


def _with_db(options: ConsensusOptions, db: Float64) -> ConsensusOptions:
    var o = options.copy()
    o.two_lengths_db = db
    return o^


@inline(.always)
def _code(letter: UInt8) -> UInt8:
    """A, C, G and T (upper case, as pgphase's reads are) as 0..3; 4 for anything else."""
    match letter:
        case == UInt8(ord("A")):
            return 0
        case == UInt8(ord("C")):
            return 1
        case == UInt8(ord("G")):
            return 2
        case == UInt8(ord("T")):
            return 3
        case _:
            return 4


def _codes(letters: List[UInt8]) -> List[UInt8]:
    var out = List[UInt8]()
    _codes_into(letters, out)
    return out^


def _codes_into(letters: List[UInt8], mut out: List[UInt8]):
    var n = len(letters)
    out.resize(unsafe_uninit_length=n)
    var src = letters.unsafe_ptr()
    var dst = out.unsafe_ptr()
    for i in range(n):
        dst[unsafe_offset=i] = _code(src[unsafe_offset=i])


def phased_region(
    mut scratch: ConsensusScratch,
    reads: RegionReads,
    phase_set: Int64,
    spanning_only: Bool,
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
) raises -> RegionConsensus:
    """The two haplotypes' consensus sequences of `phase_set`'s labelled reads (haplotype 1's, then 2's; with
    `spanning_only`, as over a homopolymer, the spanning ones alone), with the unlabelled reads where a haplotype has
    fewer than MIN_LABELLED_PER_HAP labelled; `options`' scoring, PHASED_TWO_LENGTHS_DB."""
    var out = RegionConsensus()
    var n = len(reads)
    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    var strands = List[Int]()
    var haps = List[Int]()
    var taken = List[Int]()
    var longest = 0
    var hap_counts: List[Int] = [0, 0]
    for hap in range(1, 3):
        for i in range(n):
            if len(reads.seqs[i]) <= 0 or reads.phase_sets[i] != phase_set or reads.haps[i] != hap:
                continue
            if spanning_only and not reads.spans[i]:
                continue
            seqs.append(reads.seqs[i].copy())
            anchors.append(reads.anchors[i])
            strands.append(reads.strands[i])
            haps.append(hap - 1)
            taken.append(i)
            hap_counts[hap - 1] += 1
            longest = max(longest, len(reads.seqs[i]))
    var n_labelled = len(seqs)
    if n_labelled == 0 or longest >= MAX_READ_SEGMENT:
        return out^
    if min(hap_counts[0], hap_counts[1]) < MIN_LABELLED_PER_HAP:
        for i in range(n):
            if len(reads.seqs[i]) <= 0 or reads.haps[i] != 0:
                continue
            if reads.anchors[i] == INSIDE or len(reads.seqs[i]) >= MAX_READ_SEGMENT:
                continue
            if spanning_only and not reads.spans[i]:
                continue
            seqs.append(reads.seqs[i].copy())
            anchors.append(reads.anchors[i])
            strands.append(reads.strands[i])
            haps.append(-1)
            taken.append(i)
    out.clustered = phased_consensus(
        scratch,
        seqs^,
        haps,
        anchors,
        strands,
        _with_db(options, PHASED_TWO_LENGTHS_DB),
        homopolymers,
        place_reads=False,
        place_unlabelled=True,
    )
    out.reads = taken^
    out.labelled = n_labelled
    return out^


def _members(got: Clustered, taken: List[Int]) -> List[List[Int]]:
    """Each of the (at most two) clusters' reads, as indices into the region's reads, in `taken` order."""
    var n_cons = min(len(got.consensus), 2)
    var out = List[List[Int]](length=2, fill=List[Int]())
    for k in range(len(taken)):
        var c = got.placements[k].cluster
        if c >= 0 and c < n_cons:
            out[c].append(taken[k])
    return out^


def clustered_region(
    mut scratch: ConsensusScratch,
    reads: RegionReads,
    max_clusters: Int,
    min_freq: Float64,
    homopolymer: Bool,
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
) raises -> RegionConsensus:
    """At most `max_clusters` consensus sequences of the spanning reads (anchored `BOTH`), at `min_freq` of them; a
    cluster of fewer than MIN_HAP_READS mapped reads that no read over an end bears out sends the spanning reads to
    be clustered again at MIN_HAP_READS reads a cluster; and a two-cluster call with a cluster of fewer than
    THIN_SPAN_POLISH_MAX reads, unless the region is a `homopolymer`, made again with the reads over one end that
    fit one consensus better (`_polish_thin`). `options`' scoring, CLUSTERED_TWO_LENGTHS_DB."""
    var out = RegionConsensus()
    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    var strands = List[Int]()
    var taken = List[Int]()
    for i in range(len(reads)):
        if len(reads.seqs[i]) <= 0 or reads.anchors[i] != BOTH:
            continue
        seqs.append(reads.seqs[i].copy())
        anchors.append(reads.anchors[i])
        strands.append(reads.strands[i])
        taken.append(i)
    var longest = 0
    for seq in seqs:
        longest = max(longest, len(seq))
    if len(seqs) == 0 or longest >= MAX_READ_SEGMENT:  # as phased_region: any read, not the first alone
        return out^
    var with_db = _with_db(options, CLUSTERED_TWO_LENGTHS_DB)
    var check_thin = max_clusters > 1 and Float64(MIN_HAP_READS) / Float64(len(seqs)) > min_freq
    var got = clustered_consensus(
        scratch, seqs^, anchors, strands, max_clusters, min_freq, with_db, homopolymers, place_reads=False
    )
    var n_cons = len(got.consensus)  # the thin rules below are two clusters' (max_clusters 3 keeps a third)
    var members = _members(got, taken)
    var cached_pick = List[Int]()
    if n_cons == 2 and check_thin:
        cached_pick = List[Int](length=len(reads), fill=-2)
        out.thin = _thin_unheld(scratch, reads, got, members, options, cached_pick)
        out.thin.spanning = len(taken)
        if out.thin.thin >= 0:
            cached_pick.clear()
            var again = List[List[UInt8]](capacity=len(taken))
            for idx in taken:
                again.append(reads.seqs[idx].copy())
            var floor = Float64(MIN_HAP_READS) / Float64(len(again))
            got = clustered_consensus(
                scratch, again^, anchors, strands, max_clusters, floor, with_db, homopolymers, place_reads=False
            )
            n_cons = len(got.consensus)
            members = _members(got, taken)
    out.reads = taken^
    out.clustered = got^
    if n_cons == 2 and not homopolymer and min(len(members[0]), len(members[1])) < THIN_SPAN_POLISH_MAX:
        _polish_thin(scratch, reads, members, options, homopolymers, cached_pick, out)
    out.labelled = len(out.reads)
    return out^


def _polish_thin(
    mut scratch: ConsensusScratch,
    reads: RegionReads,
    members: List[List[Int]],
    options: ConsensusOptions,
    homopolymers: HomopolymerModel,
    cached_pick: List[Int],
    mut out: RegionConsensus,
) raises:
    """A thin-spanning two-cluster call made again (`phased_consensus`) with the reads over one end that fit one
    consensus over the other by AMBIGUITY_MARGIN (a long insertion 1-3 reads span, dozens of reads over each flank:
    chr6:32,488,621-32,498,477), when such reads fit each consensus. Flank reads of a real two-haplotype split fit
    both; when all fit one, the other has no flank support and joining them carries one phase across the region
    (HG00171 HLA-DRB4, both haplotypes with the insertion). `out.clustered` and `out.reads` replaced when made."""
    var placed = List[Bool](length=len(reads), fill=False)
    var seqs = List[List[UInt8]]()
    var haps = List[Int]()
    var anchors = List[Int]()
    var strands = List[Int]()
    var all_taken = List[Int]()
    var longest = 0
    for ci in range(2):
        for idx in members[ci]:
            placed[idx] = True
            seqs.append(reads.seqs[idx].copy())
            haps.append(ci)
            anchors.append(reads.anchors[idx])
            strands.append(reads.strands[idx])
            all_taken.append(idx)
            longest = max(longest, len(reads.seqs[idx]))
    var costs = _pick_costs(options)
    var c0 = _codes(out.clustered.consensus[0])
    var c1 = _codes(out.clustered.consensus[1])
    if c0 == c1:
        return
    var lcp = _lcp(c0, c1)
    var lcs = _lcs(c0, c1)
    var min_ext = _min_extend(options)
    var has_cache = len(cached_pick) == len(reads)
    var read_codes = List[UInt8]()
    var added = 0
    var to_second = 0
    for i in range(len(reads)):
        var anchor = reads.anchors[i]
        var length = len(reads.seqs[i])
        if length <= 0 or length >= MAX_READ_SEGMENT or anchor == INSIDE or anchor == BOTH or placed[i]:
            continue
        var ci: Int
        if has_cache and cached_pick[i] != -2:
            ci = cached_pick[i]
        else:
            var mode = Mode.PREFIX if anchor == LEFT else Mode.SUFFIX
            var shared = lcp if anchor == LEFT else lcs
            _codes_into(reads.seqs[i], read_codes)
            ci = _pick_consensus(scratch, c0, c1, read_codes, costs, mode, options, shared, min_ext)
        if ci < 0:
            continue
        seqs.append(reads.seqs[i].copy())
        haps.append(ci)
        anchors.append(anchor)
        strands.append(reads.strands[i])
        all_taken.append(i)
        longest = max(longest, length)
        added += 1
        to_second += ci
    if max(len(c0), len(c1)) > 4000 or longest > 4000:
        scratch.aligner = Aligner(warm=False)
        scratch.sweep.trim()
    if to_second == 0 or to_second == added or longest >= MAX_READ_SEGMENT:
        return
    var made = phased_consensus(
        scratch,
        seqs^,
        haps,
        anchors,
        strands,
        _with_db(options, CLUSTERED_TWO_LENGTHS_DB),
        homopolymers,
        place_reads=False,
    )
    if len(made.consensus) != 2 or len(made.members[0]) == 0 or len(made.members[1]) == 0:
        return
    out.clustered = made^
    out.reads = all_taken^


def _pick_costs(options: ConsensusOptions) raises -> Costs:
    """The scoring's penalties as karan's two-piece costs (not doubled: the margins are in these units)."""
    ref s = options.poa.scoring
    if s.convex():
        return Costs.two_piece(Int(s.mismatch), Int(s.open1), Int(s.extend1), Int(s.open2), Int(s.extend2))
    return Costs.affine(Int(s.mismatch), Int(s.open1), Int(s.extend1))  # open2 0: affine; open1 0 too: linear


def _lcp(a: List[UInt8], b: List[UInt8]) -> Int:
    var n = min(len(a), len(b))
    var i = 0
    while i < n and a[i] == b[i]:
        i += 1
    return i


def _lcs(a: List[UInt8], b: List[UInt8]) -> Int:
    var na = len(a)
    var nb = len(b)
    var n = min(na, nb)
    var i = 0
    while i < n and a[na - 1 - i] == b[nb - 1 - i]:
        i += 1
    return i


def _min_extend(options: ConsensusOptions) -> Int:
    ref s = options.poa.scoring
    return min(Int(s.extend1), Int(s.extend2)) if s.convex() else Int(s.extend1)


def _exact_end_match(cons: List[UInt8], seq: List[UInt8], is_prefix: Bool) -> Bool:
    var slen = len(seq)
    if slen > len(cons):
        return False
    var off = 0 if is_prefix else len(cons) - slen
    for i in range(slen):
        if cons[off + i] != seq[i]:
            return False
    return True


def _pick_consensus(
    mut scratch: ConsensusScratch,
    c0: List[UInt8],
    c1: List[UInt8],
    seq: List[UInt8],
    costs: Costs,
    mode: Mode,
    options: ConsensusOptions,
    shared: Int = 0,
    min_ext: Int = 0,
) raises -> Int:
    """The consensus a read over one end fits better: `0` if `d0 + AMBIGUITY_MARGIN <= d1`, `1` if `d1 +
    AMBIGUITY_MARGIN <= d0`, else `-1`. Uses exact-end checks, symmetric doubling race with proven lower bounds,
    1-piece affine crossover, and SIMD Suzuki-Kasahara sweep fallback."""
    var slen = len(seq)
    var is_prefix = mode == Mode.PREFIX
    var exact0 = _exact_end_match(c0, seq, is_prefix)
    var exact1 = _exact_end_match(c1, seq, is_prefix)
    if exact0 and exact1:
        return -1
    var affine, limit = _affine_crossover(costs)
    var lb0 = _costs_gap(costs, max(0, slen - len(c0)))
    var lb1 = _costs_gap(costs, max(0, slen - len(c1)))
    if exact0 or exact1:
        var winner = 0 if exact0 else 1
        var cap = AMBIGUITY_MARGIN - 1
        if min_ext > 0 and slen + _max_gap_for_cost(costs, cap) <= shared:
            return -1
        var lb_other = lb1 if winner == 0 else lb0
        if lb_other > cap:
            return winner
        guard case .some(s_other) = _distance_bounded(
            scratch.aligner, Span(c1) if winner == 0 else Span(c0), Span(seq), costs, affine, limit, mode, cap
        ) else:
            return winner
        return -1 if s_other < AMBIGUITY_MARGIN else winner

    # Adaptive cell-budget-aware doubling race so the cheaper consensus terminates first and prunes the other.
    var can_sw0 = _can_sweep(len(c0), slen, costs, mode)
    var can_sw1 = _can_sweep(len(c1), slen, costs, mode)
    var wcap0 = _wfa_sweep_cap(len(c0), slen, costs) if can_sw0 else _WFA_ADAPTIVE_MAX
    var wcap1 = _wfa_sweep_cap(len(c1), slen, costs) if can_sw1 else _WFA_ADAPTIVE_MAX
    var max_wfa = max(wcap0, wcap1)
    var t_affine = limit - 1 if limit > 1 else 64
    var proved0 = lb0
    var proved1 = lb1
    var winner = -1
    var s_win = 0
    var t = t_affine
    var race_end = max(max_wfa, t_affine if limit > 1 else 0)
    while t <= race_end:
        var cap0_ok = (limit > 0 and t < limit) or t <= wcap0
        if cap0_ok and t >= proved0:
            var opt0 = _distance_bounded(scratch.aligner, Span(c0), Span(seq), costs, affine, limit, mode, t)
            if opt0:
                winner = 0
                s_win = opt0.value()
                break
            proved0 = max(proved0, t + 1)
        var cap1_ok = (limit > 0 and t < limit) or t <= wcap1
        if cap1_ok and t >= proved1:
            var opt1 = _distance_bounded(scratch.aligner, Span(c1), Span(seq), costs, affine, limit, mode, t)
            if opt1:
                winner = 1
                s_win = opt1.value()
                break
            proved1 = max(proved1, t + 1)
        if t >= max_wfa:
            break
        var next_t = max(4 * t, min(proved0, proved1))
        if next_t <= t or 2 * next_t > max_wfa:
            t = max_wfa
        else:
            t = next_t

    if winner >= 0:
        var cap = s_win + AMBIGUITY_MARGIN - 1
        if min_ext > 0 and slen + _max_gap_for_cost(costs, cap) <= shared:
            return -1
        var proved_other = proved1 if winner == 0 else proved0
        if proved_other > cap:
            return winner
        guard case .some(s_other) = _distance_bounded_sw(
            scratch.aligner,
            scratch.sweep,
            Span(c1) if winner == 0 else Span(c0),
            Span(seq),
            costs,
            affine,
            limit,
            mode,
            cap,
            proved_other,
        ) else:
            return winner
        if abs(s_win - s_other) < AMBIGUITY_MARGIN:
            return -1
        return winner if s_win < s_other else (1 - winner)

    # Both exceeded WFA cap: sweep the consensus with the smaller proven lower bound first so it can prune the other.
    var first = 0 if proved0 <= proved1 else 1
    var second = 1 - first
    var can_first = can_sw0 if first == 0 else can_sw1
    var can_second = can_sw1 if first == 0 else can_sw0
    var proved_second = proved1 if first == 0 else proved0
    var s_first = _sweep_bounded_ref_slice(
        Span(c0) if first == 0 else Span(c1), Span(seq), costs, mode, scratch.sweep
    ) if can_first else scratch.aligner.distance(
        Span(c0) if first == 0 else Span(c1), Span(seq), costs, mode
    )
    var cap_second = s_first + AMBIGUITY_MARGIN - 1
    if min_ext > 0 and slen + _max_gap_for_cost(costs, cap_second) <= shared:
        return -1
    if proved_second > cap_second:
        return first
    var s_second = _sweep_bounded_ref_slice(
        Span(c1) if first == 0 else Span(c0), Span(seq), costs, mode, scratch.sweep, cap_second
    ) if can_second else scratch.aligner.distance(
        Span(c1) if first == 0 else Span(c0), Span(seq), costs, mode
    )
    if abs(s_first - s_second) < AMBIGUITY_MARGIN:
        return -1
    return first if s_first < s_second else second


def _tally_dominant_phase_set(
    lab_cluster: List[Int],
    lab_hap: List[Int],
    lab_ps: List[Int64],
    mut labels: List[Int],
):
    """Tallies labels from only the dominant phase set (`best_ps`) into `labels`."""
    var ps_count = Dict[Int64, Int]()
    var best_ps = Int64(-1)
    for x in range(len(lab_ps)):
        var k = ps_count.get(lab_ps[x], 0) + 1
        ps_count[lab_ps[x]] = k
        if best_ps < 0 or k > ps_count.get(best_ps, 0):
            best_ps = lab_ps[x]
    for x in range(len(lab_ps)):
        if lab_ps[x] == best_ps:
            labels[2 * lab_cluster[x] + lab_hap[x] - 1] += 1


def _thin_unheld(
    mut scratch: ConsensusScratch,
    reads: RegionReads,
    got: Clustered,
    members: List[List[Int]],
    options: ConsensusOptions,
    mut cached_pick: List[Int],
) raises -> ThinCheck:
    """The first of two clusters short of MIN_HAP_READS mapped reads that the mapped reads over one end, each joining
    the consensus it fits better by AMBIGUITY_MARGIN (its prefix or suffix, karan, the rest free), do not bear out
    (`_thin_stands`): one read's errors, not a haplotype. HG04217's HLA-DQA1 (chr6:32,471,926-32,481,865, 7 of 67
    reads spanning): one read made the second consensus and ~135 false hets at 6:1; 59 of 60 reads over an end fit
    the other better. HG002's chr19:7,442,632-7,451,822 (an array 8.5 kb longer than CHM13's, 4 spanning): one read is
    the second haplotype and its 8 hets the truth's, borne out. A cluster the reads over an end bear out far less often
    than the other, past the foreign-copy test, is another copy's: HG002 chr17:44,124,446-44,132,886 (3 reads
    spanning; 9 of 61 such reads: 55 false hets), where chr19:7,442,632-7,451,822's true one has 19 of 39."""
    var check = ThinCheck()
    var own = List[Int](length=2, fill=0)
    for c in range(2):
        for idx in members[c]:
            if reads.mapped[idx]:
                own[c] += 1
    if own[0] >= MIN_HAP_READS and own[1] >= MIN_HAP_READS:
        return check^
    var placed = List[Bool](length=len(reads), fill=False)
    for c in range(2):
        for idx in members[c]:
            placed[idx] = True
    var costs = _pick_costs(options)
    var c0 = _codes(got.consensus[0])
    var c1 = _codes(got.consensus[1])
    var same_cons = c0 == c1
    var lcp = 0 if same_cons else _lcp(c0, c1)
    var lcs = 0 if same_cons else _lcs(c0, c1)
    var min_ext = _min_extend(options)
    # The labelled votes (the phasing's haplotype), by phase set: cluster, haplotype, phase set.
    var lab_cluster = List[Int]()
    var lab_hap = List[Int]()
    var lab_ps = List[Int64]()
    var read_codes = List[UInt8]()
    for i in range(len(reads)):
        var anchor = reads.anchors[i]
        if (
            len(reads.seqs[i]) <= 0
            or len(reads.seqs[i]) >= MAX_READ_SEGMENT
            or anchor == INSIDE
            or anchor == BOTH
            or placed[i]
            or not reads.mapped[i]
        ):
            continue
        if same_cons:
            cached_pick[i] = -1
            continue
        var mode = Mode.PREFIX if anchor == LEFT else Mode.SUFFIX
        var shared = lcp if anchor == LEFT else lcs
        _codes_into(reads.seqs[i], read_codes)
        var c = _pick_consensus(scratch, c0, c1, read_codes, costs, mode, options, shared, min_ext)
        cached_pick[i] = c
        if c < 0:
            continue
        check.votes[c] += 1
        if (reads.haps[i] == 1 or reads.haps[i] == 2) and reads.phase_sets[i] > 0:  # another label says nothing
            lab_cluster.append(c)
            lab_hap.append(reads.haps[i])
            lab_ps.append(reads.phase_sets[i])
    # Labels from one phase set only (another's haplotype numbers say nothing of this one's): the one most voted in.
    if max(len(c0), len(c1)) > 4000:
        scratch.aligner = Aligner(warm=False)
        scratch.sweep.trim()
    _tally_dominant_phase_set(lab_cluster, lab_hap, lab_ps, check.labels)
    check.checked = True
    check.sizes[0] = len(members[0])
    check.sizes[1] = len(members[1])
    for c in range(2):
        var o = 1 - c
        if not _thin_stands(
            own[c],
            check.votes[c],
            check.votes[o],
            check.labels[2 * c],
            check.labels[2 * c + 1],
            check.labels[2 * o],
            check.labels[2 * o + 1],
        ):
            check.thin = c
            return check^
    return check^


def _labels_split(a1: Int, a2: Int, b1: Int, b2: Int) -> Bool:
    """Whether the phasing's labels on two clusters' reads (`a1`, `a2`: one cluster's reads labelled haplotype 1 and
    2; `b1`, `b2` the other's) put them on different haplotypes: MIN_HAP_READS labelled reads each, LABEL_SHARE of
    each on one haplotype, not the same one."""
    var a = a1 + a2
    var b = b1 + b2
    if a < MIN_HAP_READS or b < MIN_HAP_READS:
        return False
    var a_hap = 1 if a1 >= a2 else 2
    var b_hap = 1 if b1 >= b2 else 2
    if a_hap == b_hap:
        return False
    return Float64(max(a1, a2)) >= LABEL_SHARE * Float64(a) and Float64(max(b1, b2)) >= LABEL_SHARE * Float64(b)


def _thin_stands(
    own: Int, votes: Int, other_votes: Int, mine_1: Int = 0, mine_2: Int = 0, other_1: Int = 0, other_2: Int = 0
) -> Bool:
    """Whether a cluster of `own` mapped spanning reads stands as a haplotype: MIN_HAP_READS of them, or as many reads
    over an end bearing it out (`votes`, against `other_votes` for the other cluster), where those reads' phasing
    labels (`mine_1`, `mine_2`, `other_1`, `other_2`: each cluster's bearers labelled haplotype 1 and 2) put the two
    clusters on different haplotypes, or, short of labels that do, the bearers are not so few that even haplotypes
    would give so few under FOREIGN_COPY_ALPHA. Labels first: a haplotype whose reads are fewer for their divergence
    from the reference is borne out unevenly by reads over an end, and still by the phasing's (HG03732
    chr6:31,174,124-31,184,037 between HLA-C and HLA-B, 28 against 78 such reads, its left end's labelled 27 and 24)."""
    if own >= MIN_HAP_READS:
        return True
    if votes < MIN_HAP_READS - own:
        return False
    if _labels_split(mine_1, mine_2, other_1, other_2):
        return True
    return 1.0 - _binomial_upper_tail(votes + 1, votes + other_votes, 0.5) >= FOREIGN_COPY_ALPHA


def _binomial_upper_tail(k: Int, n: Int, p: Float64) -> Float64:
    """P(X >= k) for X binomial(n, p): one less the terms below k, as pgphase sums them (union_internal.hpp), each
    term carried as its logarithm, so the first, (1 - p)^n, does not underflow to 0 past n = 1074 at p = 1/2."""
    if k <= 0:
        return 1.0
    if k > n or p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    var below = 0.0
    var log_term = Float64(n) * log(1.0 - p)
    for i in range(k):
        below += exp(log_term)
        log_term += log(Float64(n - i) / Float64(i + 1) * p / (1.0 - p))
    return max(0.0, 1.0 - below)
