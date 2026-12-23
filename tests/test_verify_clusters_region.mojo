"""cluster_rows, clustered_consensus, phased_consensus and the region rules checked against oracles written here from
first principles: a partition check, an edit-distance DP, a CIGAR replay, the placement cost recomputed from the
scoring alone, a two-piece global DP for the cheapest cost, and an exact binomial tail. All pass on the current code."""

from std.math import exp, lgamma, log
from std.random import random_ui64, seed
from std.testing import assert_equal, assert_true, TestSuite

from karan import Mode

from plegma.clustered import clustered_consensus
from plegma.clusters import MISSING, cluster_rows
from plegma.consensus import ConsensusOptions, ConsensusScratch
from plegma.homopolymer import HomopolymerModel
from plegma.kernel import BOTH, INSIDE, LEFT, Scoring
from plegma.phased import phased_consensus
from plegma.placement import Clustered
from plegma.region import RegionReads, _binomial_upper_tail, _pick_costs, clustered_region, phased_region


# ---- simulation ----------------------------------------------------------------------------------------------------


def _random(length: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=length)
    var letters = "ACGT".as_bytes()
    for _ in range(length):
        out.append(letters[Int(random_ui64(0, 3))])
    return out^


def _mutated(seq: List[UInt8], rate: Float64) -> List[UInt8]:
    var out = List[UInt8]()
    var letters = "ACGT".as_bytes()
    for c in seq:
        var r = Float64(random_ui64(0, 999_999)) / 1e6
        if r < rate / 3:
            out.append(letters[Int(random_ui64(0, 3))])
        elif r < 2 * rate / 3:
            continue
        elif r < rate:
            out.append(c)
            out.append(letters[Int(random_ui64(0, 3))])
        else:
            out.append(c)
    return out^


def _snps(seq: List[UInt8], first: Int, every: Int) -> List[UInt8]:
    """`seq` with the letter at `first`, `first + every`, ... changed to the next of ACGT: another haplotype."""
    var out = seq.copy()
    var letters = "ACGT".as_bytes()
    var i = first
    while i < len(out):
        var code = 0
        for b in range(4):
            if letters[b] == out[i]:
                code = b
        out[i] = letters[(code + 1) % 4]
        i += every
    return out^


def _unpinned() -> ConsensusOptions:
    var options = ConsensusOptions()
    options.poa.seeded = False
    return options^


# ---- oracles -------------------------------------------------------------------------------------------------------


def _edit(a: List[UInt8], b: List[UInt8]) -> Int:
    """Levenshtein distance, one row."""
    var row = List[Int](capacity=len(b) + 1)
    for j in range(len(b) + 1):
        row.append(j)
    for i in range(1, len(a) + 1):
        var diagonal = row[0]
        row[0] = i
        for j in range(1, len(b) + 1):
            var up = row[j]
            row[j] = min(min(row[j] + 1, row[j - 1] + 1), diagonal + Int(a[i - 1] != b[j - 1]))
            diagonal = up
    return row[len(b)]


def _gap(s: Scoring, k: Int) -> Int:
    """plegma.h's placement cost of a k-letter gap: twice the scores, min over the pieces of 2 open + k (2 extend +
    match); one piece unless both openings are positive."""
    var m = Int(s.match_score)
    var first = 2 * Int(s.open1) + k * (2 * Int(s.extend1) + m)
    if s.open1 > 0 and s.open2 > 0:
        return min(first, 2 * Int(s.open2) + k * (2 * Int(s.extend2) + m))
    return first


def _replayed_cost(
    cigar: String, consensus: List[UInt8], letters: List[UInt8], c0: Int, r0: Int, s: Scoring
) raises -> Tuple[Int, Int, Int]:
    """The CIGAR replayed from consensus `c0` and read `r0`: each `=` equal letters and each `X` different (raises
    otherwise), and its cost from the scoring alone; (consensus end, read end, cost)."""
    var i = c0
    var j = r0
    var cost = 0
    var count = 0
    for c in cigar.as_bytes():
        if c >= UInt8(ord("0")) and c <= UInt8(ord("9")):
            count = count * 10 + Int(c - UInt8(ord("0")))
            continue
        if c == UInt8(ord("=")) or c == UInt8(ord("X")):
            for _ in range(count):
                if i >= len(consensus) or j >= len(letters) or (consensus[i] == letters[j]) != (c == UInt8(ord("="))):
                    raise Error(t"CIGAR {cigar} does not spell the read at consensus {i}, read {j}")
                if c == UInt8(ord("X")):
                    cost += 2 * (Int(s.mismatch) + Int(s.match_score))
                i += 1
                j += 1
        elif c == UInt8(ord("I")):
            cost += _gap(s, count)
            j += count
        elif c == UInt8(ord("D")):
            cost += _gap(s, count)
            i += count
        else:
            raise Error(t"CIGAR {cigar}: operation {c}")
        count = 0
    return (i, j, cost)


def _cheapest(a: List[UInt8], b: List[UInt8], s: Scoring) -> Int:
    """The least global alignment cost of `a` and `b` at the placement costs (`_gap`): Gotoh with one gap state per
    piece and direction."""
    comptime BIG = Int.max // 4
    var m = Int(s.match_score)
    var x = 2 * (Int(s.mismatch) + m)
    var o1 = 2 * Int(s.open1)
    var e1 = 2 * Int(s.extend1) + m
    var two = s.open1 > 0 and s.open2 > 0
    var o2 = 2 * Int(s.open2) if two else BIG
    var e2 = 2 * Int(s.extend2) + m
    var w = len(b) + 1
    var h = List[Int](length=(len(a) + 1) * w, fill=BIG)
    var d1 = h.copy()
    var d2 = h.copy()
    var i1 = h.copy()
    var i2 = h.copy()
    h[0] = 0
    for i in range(len(a) + 1):
        for j in range(len(b) + 1):
            var at = i * w + j
            if i > 0:
                d1[at] = min(d1[at - w] + e1, h[at - w] + o1 + e1)
                d2[at] = min(d2[at - w] + e2, h[at - w] + o2 + e2) if two else BIG
            if j > 0:
                i1[at] = min(i1[at - 1] + e1, h[at - 1] + o1 + e1)
                i2[at] = min(i2[at - 1] + e2, h[at - 1] + o2 + e2) if two else BIG
            if i > 0 or j > 0:
                var best = min(min(d1[at], d2[at]), min(i1[at], i2[at]))
                if i > 0 and j > 0:
                    best = min(best, h[at - w - 1] + (0 if a[i - 1] == b[j - 1] else x))
                h[at] = best
    return h[len(h) - 1]


def _check_clustered(
    got: Clustered, reads: List[List[UInt8]], truths: List[List[UInt8]], truth_of: List[Int], s: Scoring, max_edits: Int
) raises:
    """Members a partition of the reads; each consensus within `max_edits` of a haplotype; each spanning read placed
    in its own haplotype's cluster, its CIGAR spelling it whole against that consensus at the cost the scoring gives
    its CIGAR, and that the cheapest global cost."""
    var n = len(reads)
    var seen = List[Int](length=n, fill=0)
    for k in range(len(got.members)):
        for r in got.members[k]:
            seen[r] += 1
            assert_equal(got.placements[r].cluster, k)
    for r in range(n):
        assert_equal(seen[r], 1, String(t"read {r} in {seen[r]} clusters"))
    assert_equal(len(got.placements), n)
    for k in range(len(got.consensus)):
        var best = Int.max
        for t in truths:
            best = min(best, _edit(got.consensus[k], t))
        assert_true(best <= max_edits, String(t"cluster {k}: {best} edits from every haplotype"))
    for r in range(n):
        ref p = got.placements[r]
        ref cons = got.consensus[p.cluster]
        assert_true(_edit(cons, truths[truth_of[r]]) <= max_edits, String(t"read {r} in another haplotype's cluster"))
        assert_equal(p.consensus_start, 0)
        assert_equal(p.read_start, 0)
        var ends = _replayed_cost(p.cigar, cons, reads[r], 0, 0, s)
        assert_equal(ends[0], len(cons), String(t"read {r}: CIGAR ends inside the consensus"))
        assert_equal(ends[1], len(reads[r]), String(t"read {r}: CIGAR ends inside the read"))
        assert_equal(p.consensus_end, ends[0])
        assert_equal(p.read_end, ends[1])
        assert_equal(p.cost, ends[2], String(t"read {r}: cost {p.cost}, its CIGAR costs {ends[2]}"))
        assert_equal(p.cost, _cheapest(cons, reads[r], s), String(t"read {r}: not the cheapest alignment"))


def _exact_upper_tail(k: Int, n: Int) -> Float64:
    """P(X >= k), X binomial(n, 1/2), each term in log space."""
    var total = 0.0
    for i in range(max(k, 0), n + 1):
        total += exp(
            lgamma(Float64(n + 1)) - lgamma(Float64(i + 1)) - lgamma(Float64(n - i + 1)) - Float64(n) * log(2.0)
        )
    return total


# ---- cluster_rows --------------------------------------------------------------------------------------------------


def _check_partition(clusters: List[List[Int]], n: Int, max_clusters: Int) raises:
    """Rows 0..n-1 each in exactly one cluster, each cluster ascending and non-empty, the clusters in order of their
    first rows, at most max(1, max_clusters) of them. No rows: one empty cluster (as cluster_rows gives it)."""
    if n == 0:
        assert_equal(len(clusters), 1)
        assert_equal(len(clusters[0]), 0)
        return
    var seen = List[Int](length=n, fill=0)
    for c in clusters:
        assert_true(len(c) > 0, "an empty cluster")
        for a in range(1, len(c)):
            assert_true(c[a - 1] < c[a], "a cluster's rows out of order")
        for r in c:
            assert_true(r >= 0 and r < n, String(t"row {r} of {n}"))
            seen[r] += 1
    for r in range(n):
        assert_equal(seen[r], 1, String(t"row {r} in {seen[r]} clusters"))
    for k in range(1, len(clusters)):
        assert_true(clusters[k - 1][0] < clusters[k][0], "clusters not in order of first row")
    assert_true(len(clusters) <= max(1, max_clusters))


def test_cluster_rows_partitions_random_msas() raises:
    seed(101)
    var alphabet = "ACGT-.".as_bytes()
    for trial in range(20):
        var n = Int(random_ui64(0, 40))
        var width = Int(random_ui64(1, 30))
        var groups = Int(random_ui64(1, 4))
        var modes = List[List[UInt8]]()
        for _ in range(groups):
            var m = List[UInt8]()
            for _ in range(width):
                m.append(alphabet[Int(random_ui64(0, 4))])
            modes.append(m^)
        var rows = List[String]()
        for _ in range(n):
            var row = modes[Int(random_ui64(0, UInt64(groups - 1)))].copy()
            for c in range(width):
                if random_ui64(0, 9) == 0:
                    row[c] = alphabet[Int(random_ui64(0, 5))]
            rows.append(String(unsafe_from_utf8=row))
        for max_clusters in range(0, 5):
            for freq in [0.0, 0.1, 0.25, 0.5, 1.0]:
                _check_partition(cluster_rows(rows, max_clusters, freq), n, max_clusters)
        _check_partition(cluster_rows(rows, 3, 0.1, threads=4), n, 3)
        assert_equal(cluster_rows(rows, 3, 0.1, threads=4), cluster_rows(rows, 3, 0.1), String(t"trial {trial}"))


def test_cluster_rows_recovers_planted_groups() raises:
    """Three groups of rows apart at many columns, a few errors each: max_clusters 3 gives them back exactly, 2 merges
    two of them, 1 gives one cluster."""
    seed(103)
    var a = _random(40)
    var b = _snps(a, 0, 3)
    var c = _snps(a, 1, 3)
    var truths: List[List[UInt8]] = [a.copy(), b.copy(), c.copy()]
    var rows = List[String]()
    for k in range(30):
        var row = truths[k % 3].copy()
        row[Int(random_ui64(0, 39))] = UInt8(ord("-"))
        rows.append(String(unsafe_from_utf8=row))
    var three = cluster_rows(rows, 3, 0.2)
    assert_equal(len(three), 3)
    for k in range(3):
        for r in three[k]:
            assert_equal(r % 3, k)
    var two = cluster_rows(rows, 2, 0.2)
    _check_partition(two, 30, 2)
    assert_equal(len(two), 2)
    assert_equal(len(cluster_rows(rows, 1, 0.2)), 1)
    # A group under the floor joins another: 3 of 30 rows at min_freq 0.2.
    var thin = List[String]()
    for k in range(30):
        thin.append(rows[0] if k % 10 != 0 else rows[1])
    var got = cluster_rows(thin, 2, 0.2)
    assert_equal(len(got), 1)


def test_cluster_rows_missing_letters_split_nothing() raises:
    """Rows apart only where one of them is MISSING are one cluster."""
    var rows = List[String]()
    for k in range(10):
        var row = List[UInt8]("ACGTACGTAC".as_bytes())
        if k < 5:
            for c in range(5, 10):
                row[c] = MISSING
        rows.append(String(unsafe_from_utf8=row))
    assert_equal(len(cluster_rows(rows, 2, 0.1)), 1)


# ---- clustered and phased ------------------------------------------------------------------------------------------


def test_clustered_two_haplotypes_against_the_oracles() raises:
    seed(201)
    var one = _random(300)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 25, 50)]
    var reads = List[List[UInt8]]()
    var truth_of = List[Int]()
    for k in range(14):
        reads.append(_mutated(truths[k % 2], 0.02))
        truth_of.append(k % 2)
    var options = _unpinned()
    var got = clustered_consensus(reads.copy(), max_clusters=2, min_freq=0.25, options=options)
    assert_equal(len(got.consensus), 2)
    _check_clustered(got, reads, truths, truth_of, options.poa.scoring, 0)
    # Pinned, and on four threads: the same invariants.
    var pinned = ConsensusOptions()
    pinned.poa.threads = 4
    _check_clustered(
        clustered_consensus(reads.copy(), max_clusters=2, min_freq=0.25, options=pinned),
        reads,
        truths,
        truth_of,
        pinned.poa.scoring,
        0,
    )


def test_clustered_affine_and_linear_scoring() raises:
    seed(203)
    var one = _random(300)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 20, 40)]
    var reads = List[List[UInt8]]()
    var truth_of = List[Int]()
    for k in range(12):
        reads.append(_mutated(truths[k % 2], 0.02))
        truth_of.append(k % 2)
    for piece in range(2):
        var options = _unpinned()
        if piece == 0:
            options.poa.scoring.open2 = 0
        else:
            options.poa.scoring.open1 = 0
        var got = clustered_consensus(reads.copy(), max_clusters=2, min_freq=0.25, options=options)
        _check_clustered(got, reads, truths, truth_of, options.poa.scoring, 1)


def test_clustered_three_haplotypes_max_clusters_3() raises:
    seed(205)
    var base = _random(400)
    var truths: List[List[UInt8]] = [_snps(base, 10, 23), _snps(base, 17, 29), base.copy()]
    var reads = List[List[UInt8]]()
    var truth_of = List[Int]()
    for k in range(18):
        reads.append(_mutated(truths[k % 3], 0.01))
        truth_of.append(k % 3)
    var options = _unpinned()
    var got = clustered_consensus(reads.copy(), max_clusters=3, min_freq=0.2, options=options)
    assert_equal(len(got.consensus), 3)
    _check_clustered(got, reads, truths, truth_of, options.poa.scoring, 0)
    # The three consensus sequences are the three haplotypes, one each.
    for k in range(3):
        var hits = 0
        for c in got.consensus:
            hits += Int(c == truths[k])
        assert_equal(hits, 1, String(t"haplotype {k} is {hits} clusters' consensus"))
    # Two haplotypes' reads at max_clusters 3: two clusters, not three.
    var pair = List[List[UInt8]]()
    var pair_of = List[Int]()
    for k in range(12):
        pair.append(_mutated(truths[k % 2], 0.01))
        pair_of.append(k % 2)
    var two = clustered_consensus(pair.copy(), max_clusters=3, min_freq=0.2, options=options)
    assert_equal(len(two.consensus), 2)
    _check_clustered(two, pair, truths, pair_of, options.poa.scoring, 0)


def test_phased_against_the_oracles() raises:
    seed(207)
    var one = _random(300)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 40, 50)]
    var reads = List[List[UInt8]]()
    var truth_of = List[Int]()
    var haps = List[Int]()
    for k in range(16):
        reads.append(_mutated(truths[k % 2], 0.02))
        truth_of.append(k % 2)
        haps.append(k % 2 if k < 12 else -1)
    var options = _unpinned()
    var got = phased_consensus(reads.copy(), haps, options=options)
    assert_equal(len(got.consensus), 2)
    assert_true(got.consensus[0] == truths[0] and got.consensus[1] == truths[1], "each haplotype's consensus")
    _check_clustered(got, reads, truths, truth_of, options.poa.scoring, 0)
    for r in range(12):
        assert_equal(got.placements[r].cluster, haps[r])


# ---- region rules --------------------------------------------------------------------------------------------------


def test_phased_region_takes_the_reads_its_rules_say() raises:
    """The reads phased_region takes: phase set 5's labelled reads (haplotype 1's, then 2's), then, a haplotype short of 8,
    the unlabelled reads not INSIDE; never another phase set's; each placed; each consensus its haplotype."""
    seed(301)
    var one = _random(400)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 30, 60)]
    var reads = RegionReads()
    var expected = List[Int]()
    for k in range(10):
        reads.add(_mutated(truths[k % 2], 0.01), BOTH, True, 0, 1 + k % 2, 5, True)
    reads.add(_mutated(truths[0], 0.01), BOTH, True, 0, 1, 9, True)  # another phase set
    reads.add(_mutated(truths[1], 0.01), BOTH, True, 0, 0, 0, True)  # unlabelled
    reads.add(_mutated(List[UInt8](truths[1][100:300]), 0.01), INSIDE, False, 0, 0, 0, True)  # unlabelled, inside
    for hap in range(2):
        for k in range(10):
            if k % 2 == hap:
                expected.append(k)
    expected.append(11)
    var scratch = ConsensusScratch()
    var got = phased_region(scratch, reads, 5, False, _unpinned(), HomopolymerModel())
    assert_equal(got.labelled, 10)
    assert_equal(got.reads, expected)
    assert_equal(len(got.clustered.placements), len(got.reads))
    assert_true(got.clustered.consensus[0] == truths[0] and got.clustered.consensus[1] == truths[1])
    for k in range(len(got.reads)):
        var r = got.reads[k]
        var hap = reads.haps[r] - 1 if reads.haps[r] > 0 else (0 if r % 2 == 0 else 1)
        assert_equal(got.clustered.placements[k].cluster, hap, String(t"read {r}"))


def test_clustered_region_two_haplotypes() raises:
    """clustered_region on 12 spanning reads of each haplotype and reads over the left end: its reads the spanning
    ones (no thin cluster, no polish), the clusters the haplotypes, the placements one per read."""
    seed(303)
    var one = _random(500)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 30, 60)]
    var reads = RegionReads()
    for k in range(24):
        reads.add(_mutated(truths[k % 2], 0.01), BOTH, True, 0, 0, 0, True)
    for k in range(10):
        reads.add(_mutated(List[UInt8](truths[k % 2][:300]), 0.01), LEFT, False, 0, 0, 0, True)
    var scratch = ConsensusScratch()
    var got = clustered_region(scratch, reads, 2, 0.25, False, _unpinned(), HomopolymerModel())
    var expected = List[Int]()
    for k in range(24):
        expected.append(k)
    assert_equal(got.reads, expected)
    assert_equal(got.labelled, 24)
    assert_true(not got.thin.checked)
    assert_equal(len(got.clustered.placements), 24)
    for k in range(24):
        var mine = got.clustered.consensus[got.clustered.placements[k].cluster].copy()
        assert_true(mine == truths[k % 2], String(t"read {k}"))


def test_clustered_region_thin_polish_keeps_both_haplotypes() raises:
    """A 2-cluster call under THIN_SPAN_POLISH_MAX spanning reads remade with the reads over the left end (the path
    ran: reads grows past the spanning ones); every spanning read stays, the flank reads each with the haplotype it
    fits, the consensus sequences the haplotypes."""
    seed(305)
    var one = _random(600)
    var truths: List[List[UInt8]] = [one.copy(), _snps(one, 10, 23)]
    var reads = RegionReads()
    for k in range(8):
        reads.add(_mutated(truths[k % 2], 0.005), BOTH, True, 0, 0, 0, True)
    for k in range(12):
        reads.add(_mutated(List[UInt8](truths[k % 2][:400]), 0.005), LEFT, False, 0, 0, 0, True)
    var scratch = ConsensusScratch()
    var got = clustered_region(scratch, reads, 2, 0.25, False, _unpinned(), HomopolymerModel())
    assert_true(len(got.reads) > 8, "the polish did not run")
    for k in range(8):
        assert_true(k in got.reads, String(t"spanning read {k} dropped"))
    assert_equal(len(got.clustered.placements), len(got.reads))
    for i in range(len(got.reads)):
        var r = got.reads[i]
        var mine = got.clustered.consensus[got.clustered.placements[i].cluster].copy()
        assert_true(mine == truths[(r - 8) % 2 if r >= 8 else r % 2], String(t"read {r}"))


def test_binomial_tail_is_exact_below_1000() raises:
    for n in [1, 2, 5, 10, 40, 100, 300, 1000]:
        for k in range(0, n + 2, max(1, n // 7)):
            var got = _binomial_upper_tail(k, n, 0.5)
            var want = min(1.0, _exact_upper_tail(k, n))
            assert_true(abs(got - want) < 1e-9, String(t"P(X >= {k}), n {n}: {got}, exact {want}"))


def test_pick_costs_are_the_scoring_when_convex() raises:
    """At the default (convex) scoring a k-letter gap costs Scoring.gap(k) under the pick costs."""
    seed(307)
    var options = _unpinned()
    var costs = _pick_costs(options)
    var scratch = ConsensusScratch()
    var c = _random(300)
    for k in [1, 3, 10, 30, 100]:
        var read = List[UInt8](c[:100])
        read.extend(List[UInt8](c[100 + k :]))
        var got = scratch.aligner.distance(Span(c), Span(read), costs, Mode.GLOBAL)
        assert_equal(got, Int(options.poa.scoring.gap(k)), String(t"a {k}-letter gap"))


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
