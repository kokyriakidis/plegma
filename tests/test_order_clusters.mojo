"""Unit tests for `plegma/order.mojo`, `plegma/clusters.mojo`, and `plegma/bands.mojo`."""

from std.testing import TestSuite, assert_equal, assert_true

from plegma.bands import REPEAT_DISTANCE, REPEAT_K, RepeatMask, _periods, _segments
from plegma.clusters import GAP, MISSING, cluster_graph, cluster_rows
from plegma.dedup import SeqDedup, seq_hash
from plegma.graph import Graph
from plegma.kernel import BOTH, LEFT, RIGHT
from plegma.order import _before, _ranks, guide_order


def _rng_seq(seed: UInt64, length: Int) -> List[UInt8]:
    comptime ALPH = "ACGT"
    var s = seed
    var out = List[UInt8](capacity=length)
    for _ in range(length):
        s = s * 6364136223846793005 + 1442695040888963407
        out.append(ALPH.as_bytes()[Int((s >> 33) & 3)])
    return out^


def _mutate(seq: List[UInt8], seed: UInt64) -> List[UInt8]:
    comptime ALPH = "ACGT"
    var s = seed
    var out = List[UInt8](capacity=len(seq))
    for i in range(len(seq)):
        s = s * 6364136223846793005 + 1442695040888963407
        var r = Int((s >> 33) % 40)
        if r == 0:
            out.append(ALPH.as_bytes()[Int((s >> 17) & 3)])
        else:
            out.append(seq[i])
    return out^


def test_ranks_are_the_content_order() raises:
    """`_ranks` against `_before` on every pair: reads of several lengths, some identical, some alike to their last
    letter."""
    var base = _rng_seq(5, 300)
    var seqs = List[List[UInt8]]()
    for i in range(40):
        var read = _mutate(base, UInt64(i % 13)) if i % 3 > 0 else base.copy()
        if i % 5 == 0:
            read.resize(280 + i, UInt8(65))
        if i % 7 == 0:
            read[len(read) - 1] = UInt8(67)
        seqs.append(read^)
    var ranks = _ranks(seqs)
    for i in range(len(seqs)):
        for j in range(len(seqs)):
            assert_equal(ranks[i] < ranks[j], _before(seqs[i], seqs[j]))


def test_guide_order_parallel_matches_serial_and_is_permutation() raises:
    var base = _rng_seq(17, 600)
    var seqs = List[List[UInt8]]()
    for i in range(28):
        seqs.append(_mutate(base, UInt64(1000 + i)))
    var o1 = guide_order(seqs, threads=1)
    var o4 = guide_order(seqs, threads=4)
    assert_equal(len(o1), len(seqs))
    assert_equal(o4, o1)
    var seen = List[Bool](length=len(seqs), fill=False)
    for x in o1:
        assert_true(not seen[x])
        seen[x] = True

    # Duplicate-sequence tie-breaking must not depend on input order.
    var s_dup = _rng_seq(99, 200)
    var s_a = _rng_seq(100, 200)
    var s_b = _rng_seq(101, 200)
    var fwd: List[List[UInt8]] = [s_dup.copy(), s_b.copy(), s_dup.copy(), s_a.copy()]
    var rev: List[List[UInt8]] = [s_a.copy(), s_dup.copy(), s_b.copy(), s_dup.copy()]
    var ofwd = guide_order(fwd, threads=1)
    var orev = guide_order(rev, threads=1)
    for i in range(4):
        assert_equal(fwd[ofwd[i]], rev[orev[i]])


def test_cluster_rows_parallel_matches_serial() raises:
    var rows = List[String]()
    for i in range(48):
        if i % 2 == 0:
            rows.append("ACGTACGTACGTACGTACGT")
        else:
            rows.append("ACGTTCGATCGAACGTACGT")
    var c1 = cluster_rows(rows, 2, 0.25, threads=1)
    var c4 = cluster_rows(rows, 2, 0.25, threads=4)
    assert_equal(len(c1), 2)
    assert_equal(len(c4), 2)
    assert_equal(c4[0], c1[0])
    assert_equal(c4[1], c1[1])


def test_repeat_mask_segments_and_periods() raises:
    var unit = _rng_seq(55, 15)
    var seq = List[UInt8]()
    for b in _rng_seq(56, 120):
        seq.append(b)
    var rep_start = len(seq)
    for _ in range(8):
        for b in unit:
            seq.append(b)
    var rep_end = len(seq)
    for b in _rng_seq(57, 120):
        seq.append(b)
    var mask = RepeatMask(Span(seq), REPEAT_K, REPEAT_DISTANCE)
    assert_true(mask.covers(rep_start, rep_end))
    assert_true(not mask.covers(0, 80))

    var discord = List[Int32](length=len(seq) + 1, fill=0)
    var bounds = _segments(seq, discord, mask)
    assert_equal(bounds[0], 0)
    assert_equal(bounds[len(bounds) - 1], len(seq))
    # No segment boundary placed deep inside the tandem repeat.
    for k in range(1, len(bounds) - 1):
        assert_true(bounds[k] <= rep_start or bounds[k] >= rep_end)

    var periods = List[Int]()
    _periods(seq, rep_start + 30, 0, periods)
    assert_true(len(periods) >= 1)
    assert_equal(periods[0], 15)


def test_guide_order_validates_k_and_w_on_small_inputs() raises:
    var small: List[List[UInt8]] = [_rng_seq(1, 10), _rng_seq(2, 10)]
    var saw_bad_k = False
    try:
        _ = guide_order(small, k=0, w=5)
    except:
        saw_bad_k = True
    assert_true(saw_bad_k)
    var saw_bad_w = False
    try:
        _ = guide_order(small, k=5, w=0)
    except:
        saw_bad_w = True
    assert_true(saw_bad_w)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def test_cluster_graph_matches_msa_and_cluster_rows() raises:
    var rows: List[String] = [
        "ACGTACGT--ACGT",
        "ACGTACGT--ACGT",
        "ACGGACGTATACGT",
        "ACGGACGTATACGT",
        "ACGTACGT------",
        "--------------",
    ]
    var names: List[String] = ["r0", "r1", "r2", "r3", "r4", "r5"]
    var graph = Graph.from_msa(names, rows)
    var shown: List[Int] = [0, 1, 2, 3, 4, 5]
    for anchor in [BOTH, LEFT, RIGHT]:
        var expected_rows = List[String]()
        var msa_rows = graph.msa()
        for k in range(len(shown)):
            var row = List[UInt8](msa_rows[shown[k]].as_bytes())
            if anchor == LEFT:
                var c = len(row) - 1
                while c >= 0 and row[c] == GAP:
                    row[c] = MISSING
                    c -= 1
            elif anchor == RIGHT:
                var c = 0
                while c < len(row) and row[c] == GAP:
                    row[c] = MISSING
                    c += 1
            expected_rows.append(String(unsafe_from_utf8=row))
        var want = cluster_rows(expected_rows, 2, 0.25)
        var got = cluster_graph(graph, shown, anchor, 2, 0.25)
        assert_equal(len(got), len(want))
        for c in range(len(want)):
            assert_equal(got[c], want[c])


def test_seq_dedup_handles_salts_and_collisions() raises:
    var seqs = List[List[UInt8]]()
    for i in range(40):
        seqs.append(_rng_seq(UInt64(1000 + i), 50 + (i % 7)))
    # Add exact duplicates.
    for i in range(20):
        seqs.append(seqs[i].copy())
    var table = SeqDedup()
    var slots = List[Int]()
    for i in range(len(seqs)):
        var salt = i % 3
        var h = seq_hash(Span(seqs[i]), salt)
        slots.append(table.get_or_add_slot(h, i, seqs, salt))
    # Every sequence with same content and salt shares the same slot.
    for i in range(20):
        if (i % 3) == ((i + 40) % 3):
            assert_equal(slots[i], slots[i + 40])
    # Force an artificial hash collision across distinct sequences (always hash=7).
    var ctable = SeqDedup()
    var s0 = ctable.get_or_add_slot(7, 0, seqs, 0)
    var s1 = ctable.get_or_add_slot(7, 1, seqs, 0)
    var s0_dup = ctable.get_or_add_slot(7, 40, seqs, 0)
    var s1_diff_salt = ctable.get_or_add_slot(7, 1, seqs, 1)
    assert_equal(s0, 0)
    assert_equal(s1, 1)
    assert_equal(s0_dup, 0)
    assert_true(s1_diff_salt != s1)
    assert_equal(ctable.find(7, seqs[1], seqs, 0), 1)
    assert_equal(ctable.find(7, seqs[2], seqs, 0), -1)
