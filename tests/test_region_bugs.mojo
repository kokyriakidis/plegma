"""Regression tests for the bugs the stage review found in clusters, clustered, phased and region (docs/refactor.md):
each failed before its fix."""

from std.math import lgamma, exp, log
from std.random import random_ui64, seed
from std.testing import assert_equal, assert_true, TestSuite

from karan import Mode

from plegma.alphabet import reverse_complement
from plegma.clustered import clustered_consensus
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


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
