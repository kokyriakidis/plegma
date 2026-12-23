"""Regression tests of the bugs the second review found in clusters, clustered, phased and region: each failed at
e7a04f3 and says in its docstring what it shows."""

from std.math import log10
from std.random import random_ui64, seed
from std.testing import assert_equal, assert_true, TestSuite

from plegma.clustered import clustered_consensus
from plegma.clusters import cluster_rows
from plegma.consensus import ConsensusOptions, ConsensusScratch
from plegma.homopolymer import HomopolymerModel
from plegma.kernel import BOTH, LEFT
from plegma.phased import phased_consensus
from plegma.region import RegionReads, _binomial_upper_tail, phased_region


def _random(length: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=length)
    var letters = "ACGT".as_bytes()
    for _ in range(length):
        out.append(letters[Int(random_ui64(0, 3))])
    return out^


def _unpinned() -> ConsensusOptions:
    var options = ConsensusOptions()
    options.poa.seeded = False
    return options^


def _exact_model(longest: Int) raises -> HomopolymerModel:
    """Every base and true length n 2 to `longest` read m long: n with 0.8, one off 0.07 each side, two off 0.02, any
    other m 1e-4; both strands alike. No row under 2, as shasta2's models have none."""
    var text = String("base,strand,left,right,n,m,count,probability,logProbabilityDb\n")
    for base in [String("A"), String("C"), String("G"), String("T")]:
        for strand in range(2):
            for n in range(2, longest + 1):
                for m in range(longest + 6):
                    var off = abs(m - n)
                    var p = 0.8 if off == 0 else (0.07 if off == 1 else (0.02 if off == 2 else 1e-4))
                    text.write(base, ",", strand, ",*,*,", n, ",", m, ",", 100, ",", p, ",", 10.0 * log10(p), "\n")
    return HomopolymerModel.parse(text)


def test_a_row_missing_at_every_heterozygous_column_undoes_the_split() raises:
    """Clusters.mojo:143-199 (the only way into the block at 197). A row MISSING (`.`) at every heterozygous column
    is at distance 0 from every row, so it has the least summed distance and becomes the first mode; every row is
    then at distance 0 from the modes so far, no second mode is found, and all rows come back as one cluster.

    Expected: the row says nothing of the split (the module's docstring: MISSING letters "count for no column and set
    it apart from none"), so the other rows split as they do without it: [[0, 1], [2, 3]] plus row 4 in either."""
    var rows: List[String] = ["GA", "GA", "GC", "GC"]
    assert_equal(len(cluster_rows(rows, 2, 0.25)), 2)  # passes: two clusters without the short row
    rows.append("G.")
    var got = cluster_rows(rows, 2, 0.25)
    assert_equal(len(got), 2, String(t"with a row that stops before the column: {got}"))


def test_one_short_read_at_one_end_undoes_the_split_of_one_sided_reads() raises:
    """The same through clustered_consensus (`_first_split` with every read anchored LEFT). Twelve exact reads of two
    haplotypes, 340 to 395 letters, apart at letters 160, 220 and 300, make two clusters of six. One more read of
    100 letters, which ends before the first difference, makes them one cluster of thirteen with one consensus.

    Expected: two clusters still, the twelve reads split as before (the short read in either)."""
    seed(11)
    var one = _random(400)
    var two = one.copy()
    for at in [160, 220, 300]:
        two[at] = UInt8(ord("A")) if two[at] != UInt8(ord("A")) else UInt8(ord("C"))
    var truths: List[List[UInt8]] = [one.copy(), two.copy()]
    var reads = List[List[UInt8]]()
    for r in range(12):
        reads.append(List[UInt8](truths[r % 2][0 : 340 + 5 * r]))
    var before = clustered_consensus(
        reads.copy(), List[Int](length=12, fill=LEFT), max_clusters=2, min_freq=0.25, options=_unpinned()
    )
    assert_equal(len(before.consensus), 2)  # passes
    for k in range(2):
        for r in before.members[k]:
            assert_equal(r % 2, before.members[k][0] % 2)
    reads.append(List[UInt8](one[0:100]))
    var got = clustered_consensus(
        reads.copy(), List[Int](length=13, fill=LEFT), max_clusters=2, min_freq=0.25, options=_unpinned()
    )
    assert_equal(len(got.consensus), 2, "one 100-letter read made the two haplotypes one cluster")


def test_one_empty_read_at_one_end_undoes_the_split_of_one_sided_reads() raises:
    """As above with a read of no letters (a read with no base in the window) in place of the short one: its row is
    MISSING throughout, and the twelve reads that made two clusters make one.

    Expected: two clusters still."""
    seed(11)
    var one = _random(400)
    var two = one.copy()
    for at in [160, 220, 300]:
        two[at] = UInt8(ord("A")) if two[at] != UInt8(ord("A")) else UInt8(ord("C"))
    var truths: List[List[UInt8]] = [one.copy(), two.copy()]
    var reads = List[List[UInt8]]()
    for r in range(12):
        reads.append(List[UInt8](truths[r % 2][0 : 340 + 5 * r]))
    reads.append(List[UInt8]())
    var got = clustered_consensus(
        reads.copy(), List[Int](length=13, fill=LEFT), max_clusters=2, min_freq=0.25, options=_unpinned()
    )
    assert_equal(len(got.consensus), 2, "one empty read made the two haplotypes one cluster")


def test_binomial_tail_at_p_1_is_0_past_n() raises:
    """Region.mojo:514. P(X >= k) for X binomial(n, 1): X is n, so the tail is 0 for k > n. `_binomial_upper_tail`
    returns 1.0 for any k > 0 at p >= 1. No caller passes p other than 1/2 (`_thin_stands`), where k = n + 1 does
    give 0, so nothing is wrong today; the branch is dead and wrong for a later caller."""
    assert_equal(_binomial_upper_tail(6, 5, 0.5), 0.0)  # passes
    assert_equal(_binomial_upper_tail(6, 5, 1.0), 0.0)


def test_one_letter_against_a_run_joins_the_clusters_at_noise_run_2_with_a_model() raises:
    """Clustered.mojo:438-500. Two haplotypes apart only where one has T and the other TTT, six exact reads each, a
    model given, `noise_run` 2 (so a run of one letter against three counts as a run pair). The two-lengths test
    searches lengths from 2 up (the model has no row for 1), so six reads showing 1 and six showing 3 are never two
    lengths (here 5 dB for the pair 2, 3 against the one length 3; `two_lengths_db` 15), and the clusters join on
    `only_runs and not two`: one cluster of twelve reads.

    Expected: two clusters, T and TTT, as the same call gives without the model, as it gives at `noise_run` 3 with
    it (both pass below), and as `phased_consensus` gives with it at `noise_run` 2 (it applies `reads_say_one`).
    Not the default (`noise_run` 3 never pairs a single letter with a run)."""
    seed(427)
    var left = _random(100)
    var right = _random(100)
    var truths = List[List[UInt8]]()
    for count in [1, 3]:
        var hap = left.copy()
        hap.append(UInt8(ord("A")))
        for _ in range(count):
            hap.append(UInt8(ord("T")))
        hap.append(UInt8(ord("A")))
        hap.extend(right.copy())
        truths.append(hap^)
    var reads = List[List[UInt8]]()
    var haps = List[Int]()
    for k in range(12):
        reads.append(truths[k % 2].copy())
        haps.append(k % 2)
    var model = _exact_model(20)
    var options = _unpinned()
    assert_equal(len(clustered_consensus(reads.copy(), options=options, homopolymers=model).consensus), 2)  # passes
    options.noise_run = 2
    assert_equal(len(clustered_consensus(reads.copy(), options=options).consensus), 2)  # passes: no model
    var phased = phased_consensus(reads.copy(), haps, options=options, homopolymers=model)
    assert_true(phased.consensus[0] == truths[0] and phased.consensus[1] == truths[1])  # passes
    var got = clustered_consensus(reads.copy(), options=options, homopolymers=model)
    assert_equal(len(got.consensus), 2, "T and TTT, six exact reads each, joined into one cluster")


def test_phased_labelled_haplotype_outnumbered_by_unlabelled_reads_keeps_its_consensus() raises:
    """Phased.mojo:441-472. Three reads labelled 0, exact copies of haplotype A; none labelled 1; six unlabelled
    reads, exact copies of haplotype B (4 letters apart). Haplotype 1 starts as a copy of haplotype 0's consensus,
    so `_sides` finds no place the two differ and sends every unlabelled read to BOTH haplotypes; haplotype 0 is
    then made again from 3 reads of A and 6 of B and comes out B. Both consensus sequences are B, the heterozygote
    is lost, and the three labelled reads sit in a cluster whose consensus is the other haplotype's.

    Expected: consensus 0 is A (its labelled reads are three identical copies of A) and consensus 1 is B, as
    tests/test_clustered.mojo's test_phased_haplotype_without_labels_is_its_unlabelled_reads has it with 8 labelled
    and 5 unlabelled reads ("so the heterozygote stays"); the outcome should not turn on which are more.
    `phased_region` reaches this whenever a phase set labels one haplotype only with fewer reads than there are
    unlabelled reads of the other (it adds the unlabelled reads under 8 labelled a haplotype)."""
    seed(13)
    var a = _random(400)
    var b = a.copy()
    var letters = "ACGT".as_bytes()
    for i in [60, 170, 280, 390]:
        b[i] = letters[0] if b[i] != letters[0] else letters[1]
    var reads = List[List[UInt8]]()
    var labels = List[Int]()
    for k in range(9):
        reads.append(a.copy() if k < 3 else b.copy())
        labels.append(0 if k < 3 else -1)
    var got = phased_consensus(reads^, labels, options=_unpinned())
    assert_true(got.consensus[1] == b, "haplotype 1: the unlabelled reads'")  # passes
    assert_true(got.consensus[0] == a, "haplotype 0 is not its three labelled reads' sequence")


def test_phased_region_loses_a_thinly_labelled_haplotype_to_the_unlabelled_reads() raises:
    """The same through `phased_region`: phase set 5 labels three spanning reads haplotype 1 (all of A) and none
    haplotype 2; six unlabelled spanning reads are B. Under MIN_LABELLED_PER_HAP labelled reads the unlabelled ones
    join, and both consensus sequences come out B.

    Expected: consensus 0 (haplotype 1) is A, its labelled reads' sequence; consensus 1 is B."""
    seed(13)
    var a = _random(400)
    var b = a.copy()
    var letters = "ACGT".as_bytes()
    for i in [60, 170, 280, 390]:
        b[i] = letters[0] if b[i] != letters[0] else letters[1]
    var reads = RegionReads()
    for k in range(9):
        if k < 3:
            reads.add(a.copy(), BOTH, True, 0, 1, 5, True)
        else:
            reads.add(b.copy(), BOTH, True, 0, 0, 0, True)
    var scratch = ConsensusScratch()
    var got = phased_region(scratch, reads, 5, False, _unpinned(), HomopolymerModel())
    assert_equal(got.labelled, 3)  # passes
    assert_equal(len(got.reads), 9)  # passes
    assert_true(got.clustered.consensus[1] == b, "haplotype 2: the unlabelled reads'")  # passes
    assert_true(got.clustered.consensus[0] == a, "haplotype 1 is not its three labelled reads' sequence")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
