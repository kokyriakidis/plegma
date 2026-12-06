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
    """clusters.mojo:143-199 (the only way into the block at 197). A row MISSING (`.`) at every heterozygous column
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
    """region.mojo:514. P(X >= k) for X binomial(n, 1): X is n, so the tail is 0 for k > n. `_binomial_upper_tail`
    returns 1.0 for any k > 0 at p >= 1. No caller passes p other than 1/2 (`_thin_stands`), where k = n + 1 does
    give 0, so nothing is wrong today; the branch is dead and wrong for a later caller."""
    assert_equal(_binomial_upper_tail(6, 5, 0.5), 0.0)  # passes
    assert_equal(_binomial_upper_tail(6, 5, 1.0), 0.0)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
