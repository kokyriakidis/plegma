"""Regression tests for the bugs the stage review found in clusters, clustered, phased and region (docs/refactor.md):
each failed before its fix."""

from std.math import lgamma, exp, log
from std.random import random_ui64, seed
from std.testing import assert_equal, assert_raises, assert_true, TestSuite

from karan import Mode

from plegma.alphabet import reverse_complement
from plegma.clustered import clustered_consensus, clustered_consensus_batch
from plegma.clusters import cluster_rows
from plegma.consensus import ConsensusOptions, ConsensusScratch
from plegma.homopolymer import HomopolymerModel
from plegma.phased import phased_consensus
from plegma.kernel import BOTH, LEFT, Scoring
from plegma.region import (
    RegionReads,
    _binomial_upper_tail,
    _pick_costs,
    _thin_stands,
    clustered_region,
)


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
    """`seq` with the letter at `first`, `first + every`, ... changed to the next of ACGT: another allele."""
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


def _exact_upper_tail(k: Int, n: Int) -> Float64:
    """P(X >= k), X binomial(n, 1/2), summed in log space (no underflow): the oracle."""
    var total = 0.0
    for i in range(k, n + 1):
        total += exp(
            lgamma(Float64(n + 1)) - lgamma(Float64(i + 1)) - lgamma(Float64(n - i + 1)) - Float64(n) * log(2.0)
        )
    return total


def test_j_thin_stands_even_votes_past_1074_reads() raises:
    """j. 550 reads over an end bearing each cluster out are as even as can be: the cluster stands. The tail is summed
    from (1/2)^n, which is 0 in a Float64 at n >= 1075, so the tail comes out 1 and the cluster falls."""
    var exact = _exact_upper_tail(551, 1100)
    assert_true(abs(exact - 0.4880) < 1e-3, String(t"oracle {exact}"))
    var first_wrong = -1
    for n in range(1000, 1101):
        if first_wrong < 0 and abs(_binomial_upper_tail(n // 2 + 1, n, 0.5) - _exact_upper_tail(n // 2 + 1, n)) > 1e-6:
            first_wrong = n
    assert_equal(first_wrong, -1, String(t"P(X > n / 2) first off by more than 1e-6 at n {first_wrong}"))
    var got = _binomial_upper_tail(551, 1100, 0.5)
    assert_true(abs(got - exact) < 1e-6, String(t"_binomial_upper_tail(551, 1100) = {got}, exact {exact}"))
    assert_true(_thin_stands(1, 550, 550), "_thin_stands(1, 550, 550) is False")


def test_c_pick_costs_follow_the_scoring_when_affine() raises:
    """c. With open2 0 the scoring is affine (Scoring.gap(k) = open1 + k extend1); the region's pick costs are karan's
    two-piece costs of all four values regardless, so a k-letter gap costs min(open1 + k extend1, open2 + k extend2)."""
    var options = _unpinned()
    options.poa.scoring.open2 = 0
    options.poa.scoring.extend2 = 1
    options.check()
    var costs = _pick_costs(options)
    var scratch = ConsensusScratch()
    var c = _random(200)
    var read = List[UInt8](c[:100])
    read.extend(List[UInt8](c[130:]))
    var got = scratch.aligner.distance(Span(c), Span(read), costs, Mode.GLOBAL)
    var want = Int(options.poa.scoring.gap(30))
    assert_equal(got, want, String(t"a 30-letter deletion costs {got} under the pick costs, the scoring says {want}"))


def _thin_region() -> RegionReads:
    """test_region's thin case: 7 spanning reads of one haplotype, 1 of the other, 15 reads over the left end of each.
    """
    seed(7)
    var one = _random(800)
    var two = _snps(one, 30, 60)
    var reads = RegionReads()
    for k in range(8):
        reads.add(_mutated(one.copy() if k < 7 else two.copy(), 0.005), BOTH, True, 0, 0, 0, True)
    for k in range(30):
        var source = one.copy() if k < 15 else two.copy()
        reads.add(_mutated(List[UInt8](source[:500]), 0.01), LEFT, False, 0, 0, 0, True)
    return reads^


def test_c_affine_scoring_with_extend2_zero_raises_in_the_thin_check() raises:
    """c. -O 4,0 -E 2,0 passes ConsensusOptions.check (open2 0: affine, extend2 unused), and clustered_consensus runs
    with it; clustered_region's thin check builds karan two_piece(..., 0, 0), which raises."""
    var options = _unpinned()
    options.poa.scoring.open2 = 0
    options.poa.scoring.extend2 = 0
    options.check()
    var reads = _thin_region()
    var scratch = ConsensusScratch()
    var raised = String()
    try:
        _ = clustered_region(scratch, reads, 2, 0.1, False, options, HomopolymerModel())
    except e:
        raised = String(e)
    assert_equal(raised, String(), "clustered_region raised on a scoring ConsensusOptions.check accepts")


def test_f_cluster_rows_refuses_rows_of_another_width() raises:
    """f. Rows of one MSA share a width; cluster_rows read past a shorter row's end (an abort, or silently past it
    under ASSERT=none). It raises now."""
    var raised = False
    try:
        _ = cluster_rows(["ACGT", "AC"], 2, 0.25)
    except e:
        raised = "not one MSA" in String(e)
    assert_true(raised, "rows of two widths taken")


def test_h_a_hap_label_past_2_counts_for_the_other_cluster() raises:
    """h. RegionReads' labels are 1 or 2 (0 none), unchecked. Reads over the left end that bear out cluster 0 and are
    labelled 3 are counted at labels[2 * 0 + 3 - 1] = labels[2], cluster 1's haplotype-1 count. (Cluster 1's such
    reads wrote labels[4] of a 4-element list.) Only labels 1 and 2 count now."""
    var reads = _thin_region()
    for i in range(8, 23):
        reads.haps[i] = 3
        reads.phase_sets[i] = 5
    var scratch = ConsensusScratch()
    var got = clustered_region(scratch, reads, 2, 0.1, False, _unpinned(), HomopolymerModel())
    assert_true(got.thin.checked, "the thin check did not run")
    assert_true(got.thin.votes[0] > 0, "no read over the end bore out cluster 0")
    assert_equal(got.thin.labels[2], 0, String(t"cluster 1's haplotype-1 labels: {got.thin.labels[2]}"))


def test_k_a_long_read_makes_no_consensus_in_any_position() raises:
    """k. 'Longer read segments make no consensus' (MAX_READ_SEGMENT 50,000): only the first spanning read was checked; any is now.
    Permutation oracle: a 49,999-letter read and the same read with one more letter, either order, the same outcome."""
    seed(3)
    var short = _random(49999)
    var long = short.copy()
    long.append(UInt8(ord("A")))
    var options = ConsensusOptions()
    options.polish_rounds = 0
    options.likely_rounds = 0
    var scratch = ConsensusScratch()
    var first = RegionReads()
    first.add(long.copy(), BOTH, True, 0, 0, 0, True)
    first.add(short.copy(), BOTH, True, 0, 0, 0, True)
    var a = clustered_region(scratch, first, 2, 0.25, False, options, HomopolymerModel())
    var second = RegionReads()
    second.add(short.copy(), BOTH, True, 0, 0, 0, True)
    second.add(long.copy(), BOTH, True, 0, 0, 0, True)
    var b = clustered_region(scratch, second, 2, 0.25, False, options, HomopolymerModel())
    assert_equal(len(a.reads), 0)
    assert_equal(len(b.reads), len(a.reads), "the 50,000-letter read second makes a consensus")


def test_g_three_clusters_keep_every_spanning_read() raises:
    """g. max_clusters 3, three haplotypes of 6 spanning reads each and reads over the left end of the first two:
    `_polish_thin` remade clusters 0 and 1 and replaced the call, the third cluster's reads gone from `reads`; the
    two-cluster rules now run on two clusters alone."""
    seed(5)
    var base = _random(700)
    var haps: List[List[UInt8]] = [_snps(base, 10, 23), _snps(base, 17, 29), base.copy()]
    var reads = RegionReads()
    for k in range(18):
        reads.add(_mutated(haps[k % 3], 0.005), BOTH, True, 0, 0, 0, True)
    for k in range(20):
        reads.add(_mutated(List[UInt8](haps[k % 2][:450]), 0.005), LEFT, False, 0, 0, 0, True)
    var scratch = ConsensusScratch()
    # The spanning reads alone make three clusters.
    var spanning = List[List[UInt8]]()
    for k in range(18):
        spanning.append(reads.seqs[k].copy())
    var three = clustered_consensus(spanning^, max_clusters=3, min_freq=0.2, options=_unpinned())
    assert_equal(len(three.consensus), 3, "the spanning reads should make three clusters")
    var got = clustered_region(scratch, reads, 3, 0.2, False, _unpinned(), HomopolymerModel())
    var kept = 0
    for k in range(18):
        if k in got.reads:
            kept += 1
    assert_equal(
        kept,
        18,
        String(t"{len(got.clustered.consensus)} consensus sequences; {kept} of 18 spanning reads kept in reads"),
    )


def test_i_strand_checked_reads_are_placed_on_their_strand() raises:
    """i. With options.poa.strand, the POA builds on reverse-complemented copies of the reads that score poorly, but
    clustered_consensus moved and placed each read as given: half the reads of two haplotypes given reverse-
    complemented, every such read landed in cluster 0 at a cost of ~2,970. Every spanning read is now turned to one
    strand first (`_oriented`), and its placement says so (`reversed`)."""
    seed(3)
    var one = _random(500)
    var two = _snps(one, 25, 50)
    var reads = List[List[UInt8]]()
    for k in range(20):
        var s = one.copy() if k % 2 == 0 else two.copy()
        reads.append(reverse_complement(s) if k % 4 >= 2 else s^)
    var o = _unpinned()
    o.poa.strand = True
    var got = clustered_consensus(reads.copy(), max_clusters=2, min_freq=0.25, options=o)
    assert_equal(len(got.consensus), 2)
    var wrong = 0
    var worst = 0
    for r in range(20):
        ref p = got.placements[r]
        var truth = one.copy() if r % 2 == 0 else two.copy()
        if got.consensus[p.cluster] != truth:
            wrong += 1
        worst = max(worst, p.cost)
        assert_equal(p.reversed, r % 4 >= 2, String(t"read {r}'s orientation"))
    assert_equal(
        wrong, 0, String(t"{wrong} of 20 reads in the other haplotype's cluster; worst placement cost {worst}")
    )
    assert_true(worst == 0, String(t"an error-free read placed at cost {worst}"))


def test_i_phased_places_strand_checked_reads_as_given() raises:
    """i, phased_consensus: the same reads labelled by haplotype make both haplotypes right, and the reverse-
    complemented ones were placed as given, at cost ~2,970; they are placed on the strand they were turned to now."""
    seed(3)
    var one = _random(500)
    var two = _snps(one, 25, 50)
    var reads = List[List[UInt8]]()
    var haps = List[Int]()
    for k in range(20):
        var s = one.copy() if k % 2 == 0 else two.copy()
        reads.append(reverse_complement(s) if k % 4 >= 2 else s^)
        haps.append(k % 2)
    var o = _unpinned()
    o.poa.strand = True
    var phased = phased_consensus(reads.copy(), haps, options=o)
    var phased_worst = 0
    for r in range(20):
        phased_worst = max(phased_worst, phased.placements[r].cost)
    assert_true(phased.consensus[0] == one and phased.consensus[1] == two, "phased: the haplotypes")
    assert_equal(phased_worst, 0, String(t"phased: an error-free read placed at cost {phased_worst}"))


def test_clustered_consensus_batch_validates_on_empty_batch() raises:
    var empty = List[List[List[UInt8]]]()
    with assert_raises():
        _ = clustered_consensus_batch(empty, max_clusters=0)
    with assert_raises():
        _ = clustered_consensus_batch(empty, min_freq=-0.1)
    with assert_raises():
        _ = clustered_consensus_batch(empty, min_freq=1.5)
    var bad_opts = ConsensusOptions()
    bad_opts.poa.order = 99
    with assert_raises():
        _ = clustered_consensus_batch(empty, options=bad_opts)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
