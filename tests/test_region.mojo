"""The region rules of a diploid caller (plegma.region, moved from pgphaseMojo's msa.mojo)."""

from std.random import random_ui64, seed
from std.testing import assert_equal, assert_true, TestSuite

from plegma.consensus import ConsensusOptions, ConsensusScratch
from plegma.homopolymer import HomopolymerModel
from plegma.kernel import BOTH, LEFT, RIGHT
from karan import Aligner, Costs, Mode
from plegma.placement import _affine_crossover, _costs_gap, _distance_bounded, _distance_fast, _max_gap_for_cost
from plegma.sweep import SweepScratch, sweep_distance_two_piece

from plegma.region import (
    RegionConsensus,
    RegionReads,
    _members,
    _pick_consensus,
    _polish_thin,
    _binomial_upper_tail,
    _labels_split,
    _thin_stands,
    clustered_region,
    phased_region,
)


def _random(length: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=length)
    var letters = "ACGT".as_bytes()
    for _ in range(length):
        out.append(letters[Int(random_ui64(0, 3))])
    return out^


def _mutated(seq: List[UInt8], rate: Float64) -> List[UInt8]:
    """`seq` with substitutions, deletions and insertions, each at `rate` / 3 per letter."""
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


def _other_haplotype(seq: List[UInt8]) -> List[UInt8]:
    """`seq` with a SNP every 60 letters and a 3-letter deletion and insertion: another allele of the place."""
    var out = List[UInt8]()
    var letters = "ACGT".as_bytes()
    for i in range(len(seq)):
        if i == 200 or i == 201 or i == 202:
            continue
        if i % 60 == 30:
            var code = 0
            for b in range(4):
                if letters[b] == seq[i]:
                    code = b
            out.append(letters[(code + 1) % 4])
            continue
        out.append(seq[i])
        if i == 400:
            out.append(letters[1])
            out.append(letters[2])
            out.append(letters[3])
    return out^


def _unpinned() -> ConsensusOptions:
    var options = ConsensusOptions()
    options.poa.seeded = False
    return options^


def test_region_thin_rules() raises:
    assert_true(abs(_binomial_upper_tail(2, 4, 0.5) - 11.0 / 16.0) < 1e-12)
    assert_equal(_binomial_upper_tail(0, 4, 0.5), 1.0)
    # Labels 9:1 against 1:9 put the clusters on different haplotypes; 6:4 is short of the share.
    assert_true(_labels_split(9, 1, 1, 9))
    assert_true(not _labels_split(6, 4, 1, 9))
    assert_true(not _labels_split(9, 1, 9, 1))
    assert_true(_thin_stands(2, 0, 50))
    assert_true(not _thin_stands(1, 0, 50))
    # One bearer against 50: too few for even haplotypes, unless the labels split them.
    assert_true(not _thin_stands(1, 1, 50))
    assert_true(_thin_stands(1, 19, 20))
    assert_true(_thin_stands(0, 9, 52, 0, 9, 50, 2))


def _region(one: List[UInt8], two: List[UInt8], n_one: Int, n_two: Int, flank_one: Int, flank_two: Int) -> RegionReads:
    """`n_one` and `n_two` spanning reads of the two haplotypes, then reads over the left end, prefixes of each."""
    var reads = RegionReads()
    for k in range(n_one + n_two):
        reads.add(_mutated(one.copy() if k < n_one else two.copy(), 0.005), BOTH, True, 0, 0, 0, True)
    for k in range(flank_one + flank_two):
        var source = one.copy() if k < flank_one else two.copy()
        var prefix = List[UInt8](source[:500])
        reads.add(_mutated(prefix, 0.01), LEFT, False, 0, 0, 0, True)
    return reads^


def test_clustered_region_a_lone_read_no_flank_bears_out_is_clustered_again() raises:
    seed(7)
    var one = _random(800)
    var two = _other_haplotype(one)
    var scratch = ConsensusScratch()
    var model = HomopolymerModel()
    var lone = _region(one, two, 7, 1, 30, 0)
    var got = clustered_region(scratch, lone, 2, 0.1, False, _unpinned(), model)
    assert_true(got.thin.checked)
    assert_true(got.thin.thin >= 0)
    assert_equal(got.thin.spanning, 8)
    assert_equal(len(got.clustered.consensus), 1)
    # The same read borne out by reads over the left end stands.
    var held = _region(one, two, 7, 1, 15, 15)
    var kept = clustered_region(scratch, held, 2, 0.1, False, _unpinned(), model)
    assert_true(kept.thin.checked)
    assert_equal(kept.thin.thin, -1)
    assert_equal(len(kept.clustered.consensus), 2)
    assert_equal(len(kept.reads), len(kept.clustered.placements))


def test_phased_region_tops_up_thin_haplotypes_with_unlabelled_reads() raises:
    seed(11)
    var one = _random(600)
    var two = _other_haplotype(one)
    var reads = RegionReads()
    for k in range(6):
        reads.add(_mutated(one.copy() if k % 2 == 0 else two.copy(), 0.02), BOTH, True, 0, 1 + k % 2, 5, True)
    for k in range(6):
        reads.add(_mutated(one.copy() if k % 2 == 0 else two.copy(), 0.02), BOTH, True, 0, 0, 0, True)
    reads.add(_mutated(one, 0.02), BOTH, True, 0, 1, 9, True)
    var scratch = ConsensusScratch()
    var got = phased_region(scratch, reads, 5, False, _unpinned(), HomopolymerModel())
    assert_equal(got.labelled, 6)
    assert_equal(len(got.reads), 12)
    assert_equal(len(got.clustered.consensus), 2)
    for k in range(6):
        assert_equal(got.reads[k], 2 * (k % 3) + k // 3)


def _pgphase_options() -> ConsensusOptions:
    """pgphase's scoring, unpinned."""
    var o = _unpinned()
    o.poa.scoring.match_score = 2
    o.poa.scoring.mismatch = 6
    o.poa.scoring.open1 = 6
    o.poa.scoring.extend1 = 2
    o.poa.scoring.open2 = 24
    o.poa.scoring.extend2 = 1
    return o^


def _bases(n: Int, seed: Int) -> List[UInt8]:
    """`n` letters from a fixed linear congruential sequence."""
    var out = List[UInt8](capacity=n)
    var letters = "ACGT".as_bytes()
    var x = seed
    for _ in range(n):
        x = (x * 1103515245 + 12345) % 2147483648
        out.append(letters[Int((x >> 16) % 4)])
    return out^


def test_thin_cluster_needs_its_share() raises:
    """A cluster of one spanning read stands when partial reads or phasing labels bear it out (pgphaseMojo's cases)."""
    assert_true(_thin_stands(1, 19, 20))
    assert_true(not _thin_stands(1, 9, 52))
    assert_true(not _thin_stands(1, 1, 59))
    assert_true(not _thin_stands(1, 0, 0))
    assert_true(_thin_stands(2, 0, 30))
    assert_true(not _thin_stands(0, 1, 2))
    assert_true(_thin_stands(1, 28, 78, 27, 0, 0, 24))
    assert_true(not _thin_stands(1, 9, 52, 5, 0, 6, 0))
    assert_true(not _thin_stands(1, 9, 52, 1, 0, 0, 1))


def _polished(n_long: Int, n_short: Int) raises -> List[Int]:
    """Members per consensus after polishing a 1-vs-2 spanning split, an insertion against none, with `n_long` and
    `n_short` right-anchored reads that fit only the insertion's or only the other consensus."""
    var flank = _bases(600, 7)
    var insertion = _bases(400, 11)
    var long = List[UInt8](flank[:300])
    long.extend(insertion^)
    long.extend(flank[300:])
    var reads = RegionReads()
    reads.add(long.copy(), BOTH, True, 0, 0, 0, True)
    reads.add(flank.copy(), BOTH, True, 0, 0, 0, True)
    reads.add(flank.copy(), BOTH, True, 0, 0, 0, True)
    for _ in range(n_long):
        reads.add(List[UInt8](long[len(long) - 500 :]), RIGHT, False, 0, 0, 0, True)
    for _ in range(n_short):
        reads.add(List[UInt8](flank[200:]), RIGHT, False, 0, 0, 0, True)
    var out = RegionConsensus()
    out.clustered.consensus = [long.copy(), flank.copy()]
    out.reads = [0, 1, 2]
    var members: List[List[Int]] = [[0], [1, 2]]
    var scratch = ConsensusScratch()
    _polish_thin(scratch, reads, members, _pgphase_options(), HomopolymerModel(), List[Int](), out)
    if len(out.reads) == 3:
        return [1, 2]
    var got = _members(out.clustered, out.reads)
    return [len(got[0]), len(got[1])]


def test_polish_needs_both_consensuses() raises:
    """The thin-span polish adds flank reads only when they fit each consensus: flank reads that all fit one (HG00171
    HLA-DRB4: reads ending inside an insertion both haplotypes carry are laid as reference) leave the call alone."""
    var one_sided = _polished(8, 0)
    assert_equal(one_sided[0], 1)
    assert_equal(one_sided[1], 2)
    var both = _polished(8, 6)
    assert_true(both[0] > 1)
    assert_true(both[1] > 2)


def test_pick_consensus_length_order_symmetry() raises:
    var scratch = ConsensusScratch()
    var options = _pgphase_options()
    var costs = Costs.two_piece(6, 6, 2, 24, 1)
    var c_short = _bases(60, 21)
    var c_long = List[UInt8](c_short.copy())
    c_long.extend(_bases(50, 29))
    var q_long = List[UInt8](c_long.copy())
    # Exact match to c_long prefix, 50 bp overflow against c_short.
    for mode in [Mode.PREFIX, Mode.SUFFIX]:
        assert_equal(_pick_consensus(scratch, c_short, c_long, q_long, costs, mode, options), 1)
        assert_equal(_pick_consensus(scratch, c_long, c_short, q_long, costs, mode, options), 0)
        # An ambiguous near-tie is -1 either way round.
        var q_tie = List[UInt8](c_short.copy())
        var c_tie = List[UInt8](c_short.copy())
        c_tie[10] = UInt8(ord("A")) if c_tie[10] != UInt8(ord("A")) else UInt8(ord("C"))
        assert_equal(_pick_consensus(scratch, c_short, c_tie, q_tie, costs, mode, options), -1)
        assert_equal(_pick_consensus(scratch, c_tie, c_short, q_tie, costs, mode, options), -1)


def test_affine_crossover_matches_two_piece_karan() raises:
    var aligner = Aligner(warm=False)
    var costs = Costs.two_piece(6, 6, 2, 24, 1)
    var affine, limit = _affine_crossover(costs)
    assert_true(limit > 0)
    # Check exact gap and inverse gap consistency across k = 0..60.
    for k in range(61):
        var g = _costs_gap(costs, k)
        var inv = _max_gap_for_cost(costs, g)
        assert_true(inv >= k)
        if g > 0:
            assert_true(_max_gap_for_cost(costs, g - 1) < k)
    var base = _bases(100, 91)
    var mut_q = base.copy()
    mut_q[15] = UInt8(ord("A")) if mut_q[15] != UInt8(ord("A")) else UInt8(ord("G"))
    # Include a long deletion case that exceeds the crossover limit.
    var del_q = List[UInt8](Span(base)[0:30])
    del_q.extend(Span(base)[70:100])
    for q in [base.copy(), mut_q.copy(), del_q.copy()]:
        for mode in [Mode.GLOBAL, Mode.PREFIX, Mode.SUFFIX]:
            var want = aligner.distance(Span(base), Span(q), costs, mode)
            var got = _distance_fast(aligner, Span(base), Span(q), costs, affine, limit, mode)
            assert_equal(got, want)
            for cap in [0, want - 1, want, want + 5, limit - 1, limit + 10]:
                if cap < 0:
                    continue
                var wb = aligner.distance(Span(base), Span(q), costs, mode, max_cost=cap)
                var gb = _distance_bounded(aligner, Span(base), Span(q), costs, affine, limit, mode, cap)
                assert_equal(Bool(gb), Bool(wb))
                if wb:
                    assert_equal(gb.value(), wb.value())


def test_sweep_matches_karan() raises:
    """Exhaustively verifies `sweep_distance_two_piece` matches `karan` exactly for both `Int8` (`_pick_costs`) and
    `Int16` (`alignment_costs // 2`) across `GLOBAL`, `PREFIX`, and `SUFFIX` with indels, overhangs, and edge cases."""
    var aligner = Aligner(warm=False)
    var sw = SweepScratch()
    var cost_sets = [Costs.two_piece(6, 6, 2, 24, 1), Costs.two_piece(16, 12, 6, 48, 4)]
    var modes = [Mode.GLOBAL, Mode.PREFIX, Mode.SUFFIX]
    seed(777)
    var pairs = List[Tuple[List[UInt8], List[UInt8]]]()
    pairs.append((List[UInt8](), List[UInt8]()))
    pairs.append((_bases(0, 1), _bases(12, 2)))
    pairs.append((_bases(12, 3), _bases(0, 4)))
    pairs.append((_bases(1, 5), _bases(1, 6)))
    pairs.append((_bases(1, 7), _bases(1, 7)))
    for i in range(60):
        var rlen = 1 + (i * 17) % 180
        var r = _bases(rlen, 2000 + i)
        var q: List[UInt8]
        if i % 5 == 0:
            # Long overhang past reference
            q = r.copy()
            q.extend(_bases(15 + (i % 70), 3000 + i))
        elif i % 5 == 1:
            # Internal deletion triggering 2nd affine piece
            var cut = min(rlen // 2, 25 + (i % 30))
            var keep_l = rlen // 4
            q = List[UInt8](Span(r)[0:keep_l])
            if keep_l + cut < rlen:
                q.extend(Span(r)[keep_l + cut : rlen])
        elif i % 5 == 2:
            # Heavy mutations + random length
            q = _bases(max(1, rlen + (i % 41) - 20), 4000 + i)
        elif i % 5 == 3:
            # Prefix/suffix with random substitutions
            q = List[UInt8](Span(r)[0 : max(1, rlen // 2)])
            for p in range(0, len(q), 7):
                q[p] = UInt8(ord("A")) if q[p] != UInt8(ord("A")) else UInt8(ord("C"))
        else:
            # Long insertion triggering 2nd affine piece
            var mid = rlen // 2
            q = List[UInt8](Span(r)[0:mid])
            q.extend(_bases(20 + (i % 50), 5000 + i))
            q.extend(Span(r)[mid:rlen])
        pairs.append((r^, q^))
    for c_idx in range(len(cost_sets)):
        var costs = cost_sets[c_idx]
        for m_idx in range(len(modes)):
            var mode = modes[m_idx]
            for p_idx in range(len(pairs)):
                ref r = pairs[p_idx][0]
                ref q = pairs[p_idx][1]
                var want = aligner.distance(Span(r), Span(q), costs, mode)
                var got = sweep_distance_two_piece(Span(r), Span(q), costs, mode, sw)
                assert_equal(got, want, String(t"c={c_idx} m={m_idx} p={p_idx} r={len(r)} q={len(q)}"))


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
