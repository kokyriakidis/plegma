"""Unit and scratch-reuse stress tests for `vg call`-style consensus windows (`poa.seeded = False`)."""

from std.testing import TestSuite, assert_equal, assert_true

from karan import distance
from karan.common import hardware_threads

from plegma.bands import MIN_OUTLIER_SPAN
from plegma.consensus import ConsensusOptions, ConsensusScratch, consensus, consensus_batch
from plegma.likelihood import MIN_LIKELY_LEN
from plegma.polish import polish


def _bytes(text: String) -> List[UInt8]:
    return List[UInt8](text.as_bytes())


def _text(seq: List[UInt8]) -> String:
    return String(StringSpan(unsafe_from_utf8=Span(seq)))


def _reads(raw: List[String]) -> List[List[UInt8]]:
    var out = List[List[UInt8]](capacity=len(raw))
    for i in range(len(raw)):
        out.append(_bytes(raw[i]))
    return out^


def _vg_options(threads: Int = 1, polish_rounds: Int = 50, likely_rounds: Int = 20) -> ConsensusOptions:
    var opts = ConsensusOptions()
    opts.poa.seeded = False
    opts.poa.threads = threads
    opts.polish_rounds = polish_rounds
    opts.likely_rounds = likely_rounds
    return opts^


def _rng_seq(seed: UInt64, length: Int) -> List[UInt8]:
    comptime ALPH = "ACGT"
    var s = seed
    var out = List[UInt8](capacity=length)
    for _ in range(length):
        s = s * 6364136223846793005 + 1442695040888963407
        out.append(ALPH.as_bytes()[Int((s >> 33) & 3)])
    return out^


def _mutate(seq: List[UInt8], seed: UInt64, rate_pct: Int = 4) -> List[UInt8]:
    comptime ALPH = "ACGT"
    var s = seed
    var out = List[UInt8](capacity=len(seq))
    for i in range(len(seq)):
        s = s * 6364136223846793005 + 1442695040888963407
        var r = Int((s >> 33) % 100)
        if r < rate_pct:
            var kind = Int((s >> 21) % 3)
            if kind == 0:
                out.append(ALPH.as_bytes()[Int((s >> 17) & 3)])
            elif kind == 1:
                continue
            else:
                out.append(seq[i])
                out.append(ALPH.as_bytes()[Int((s >> 17) & 3)])
        else:
            out.append(seq[i])
    return out^


def _sum_distance(cand: List[UInt8], reads: List[List[UInt8]]) raises -> Int:
    var total = 0
    for i in range(len(reads)):
        total += distance(Span(cand), Span(reads[i]))
    return total


def _make_noisy_window(truth: List[UInt8], seed_base: UInt64, count: Int, rate_pct: Int) -> List[List[UInt8]]:
    var out = List[List[UInt8]](capacity=count)
    for r in range(count):
        out.append(_mutate(truth, seed_base + UInt64(r), rate_pct))
    return out^


def test_vg_call_scratch_reuse_heterogeneous_windows() raises:
    """Reusing one `ConsensusScratch` across 12+ alternating `vg call` windows (empty, 1 bp, 4 bp, 50 bp, 500 bp,
    empty-mix, back to 1 bp) must match fresh `ConsensusScratch` calls bit-for-bit with zero state leakage."""
    var windows = List[List[List[UInt8]]]()

    # 0: all empty
    var w0_raw: List[String] = ["", "", "", "", ""]
    windows.append(_reads(w0_raw))

    # 1: 1-bp window
    var w1_raw: List[String] = ["A", "A", "A", "T", "", "A", "AA", "A"]
    windows.append(_reads(w1_raw))

    # 2: 4-bp window
    var w2_raw: List[String] = ["ACGT", "ACGT", "AGGT", "ACG", "ACGT", "ACGTT", "ACGT", ""]
    windows.append(_reads(w2_raw))

    # 3: 50-bp window
    var t50 = _rng_seq(101, 50)
    windows.append(_make_noisy_window(t50, 1000, 12, 4))

    # 4: 500-bp window
    var t500 = _rng_seq(202, 500)
    windows.append(_make_noisy_window(t500, 2000, 12, 3))

    # 5: empty-mix (majority empty)
    var w5_raw: List[String] = ["", "", "", "", "", "", "ACGT", "ACG", "A", ""]
    windows.append(_reads(w5_raw))

    # 6: back to 1-bp right after 500-bp and empty-mix
    var w6_raw: List[String] = ["G", "G", "G", "G", "", "GG", "G"]
    windows.append(_reads(w6_raw))

    # 7: 4-bp homopolymer window
    var w7_raw: List[String] = ["TTTT", "TTTT", "TTT", "TTTTT", "", "TTTT", "TTTT"]
    windows.append(_reads(w7_raw))

    # 8: empty-mix (majority non-empty)
    var w8_raw: List[String] = ["", "", "CTGA", "CTGA", "CTGA", "CTG", "CTGA", ""]
    windows.append(_reads(w8_raw))

    # 9: second 500-bp window with higher noise
    var t500b = _rng_seq(303, 500)
    windows.append(_make_noisy_window(t500b, 3000, 10, 5))

    # 10: 50-bp window after 500-bp
    var t50b = _rng_seq(404, 50)
    windows.append(_make_noisy_window(t50b, 4000, 10, 4))

    # 11: all empty again
    var w11_raw: List[String] = ["", "", ""]
    windows.append(_reads(w11_raw))

    # 12: final 1-bp window
    var w12_raw: List[String] = ["C", "C", "", "C", "C", "T", "C"]
    windows.append(_reads(w12_raw))

    assert_true(len(windows) >= 12)

    var opts = _vg_options()
    var shared = ConsensusScratch()
    for i in range(len(windows)):
        var reused = consensus(shared, windows[i].copy(), options=opts)
        var fresh_scratch = ConsensusScratch()
        var fresh = consensus(fresh_scratch, windows[i].copy(), options=opts)
        assert_equal(len(reused), 1)
        assert_equal(len(fresh), 1)
        assert_equal(
            _text(reused[0]),
            _text(fresh[0]),
            String(t"window {i}: scratch reuse differed from fresh call"),
        )


def test_vg_call_empty_majority_and_ties() raises:
    """Over 50% empty spanning reads return empty `""`; 50/50 empty + diverse non-empty reaches the Levenshtein
    optimum; empty reads on tiny 1-4 bp windows are never dropped as outliers (`MIN_OUTLIER_SPAN`)."""
    assert_true(MIN_OUTLIER_SPAN >= 20)

    # 1. Strictly >50% empty spanning reads return "" with and without polishing.
    for rounds in [50, 0]:
        var opts = _vg_options(polish_rounds=rounds, likely_rounds=20 if rounds > 0 else 0)

        var maj1_raw: List[String] = ["", "", "", "", "", "T", "T", "T", "T"]
        var c1 = consensus(_reads(maj1_raw), options=opts)
        assert_equal(len(c1), 1)
        assert_equal(_text(c1[0]), "")

        var maj2_raw: List[String] = ["", "", "", "", "", "", "ACGT", "ACGT", "ACGT", "ACGT", "ACG"]
        var c2 = consensus(_reads(maj2_raw), options=opts)
        assert_equal(len(c2), 1)
        assert_equal(_text(c2[0]), "")

        var maj3_raw: List[String] = ["", "", "", "", "", "", "", "AAAAAA", "AAA", "A"]
        var c3 = consensus(_reads(maj3_raw), options=opts)
        assert_equal(len(c3), 1)
        assert_equal(_text(c3[0]), "")

    # 2. 50/50 empty + diverse non-empty reaches the exact Levenshtein optimum.
    var opts = _vg_options()

    # 6 empty + 6 diverse A-runs: minimum summed edit distance is 17 (achieved by "" or "A").
    var tie_hom_raw: List[String] = ["", "", "", "", "AAA", "AAA", "AA", "AAAA", "", "", "AAAA", "A"]
    var tie_hom = _reads(tie_hom_raw)
    var tie_hom_out = consensus(tie_hom.copy(), options=opts)
    assert_equal(len(tie_hom_out), 1)
    assert_equal(_sum_distance(tie_hom_out[0], tie_hom), 17)
    assert_true(len(tie_hom_out[0]) <= 1)

    # 5 empty + 5 mutually divergent 3-bp reads: unique Levenshtein optimum is "" (edit sum 15).
    var tie_div_raw: List[String] = ["", "", "", "", "", "ACG", "TGA", "CTC", "GAT", "AGG"]
    var tie_div = _reads(tie_div_raw)
    var tie_div_out = consensus(tie_div.copy(), options=opts)
    assert_equal(len(tie_div_out), 1)
    assert_equal(_text(tie_div_out[0]), "")
    assert_equal(_sum_distance(tie_div_out[0], tie_div), 15)

    # 3. Direct polish check on tiny 1-4 bp windows: empty reads must not be dropped as outliers (`MIN_OUTLIER_SPAN`).
    var members = List[Int](capacity=len(tie_hom))
    for i in range(len(tie_hom)):
        members.append(i)
    var polished_hom = polish(_bytes("AAAA"), tie_hom, members, rounds=50, likely_rounds=20)
    assert_equal(_sum_distance(polished_hom, tie_hom), 17)
    assert_true(len(polished_hom) <= 1)

    var members_div = List[Int](capacity=len(tie_div))
    for i in range(len(tie_div)):
        members_div.append(i)
    var polished_div = polish(_bytes("ACGT"), tie_div, members_div, rounds=50, likely_rounds=20)
    assert_equal(_text(polished_div), "")
    assert_equal(_sum_distance(polished_div, tie_div), 15)


def test_vg_call_short_homopolymer_no_pair_hmm_inflation() raises:
    """Short `vg call` homopolymer windows (`TTTT`, `AAAA`, `AAAT`, `T`) with noisy ONT-like + empty reads are not
    inflated by `_likely` (`MIN_LIKELY_LEN`)."""
    assert_true(MIN_LIKELY_LEN >= 20)

    var cases_raw = List[List[String]]()
    var expected: List[String] = ["TTTT", "AAAA", "AAAT", "T"]

    var tttt_raw: List[String] = [
        "TTTT",
        "TTTTT",
        "TTT",
        "TTTT",
        "",
        "TTTT",
        "TTTT",
        "TTTTT",
        "TTTT",
        "",
        "TTT",
        "TTTT",
        "TTTT",
        "TT",
        "TTTT",
    ]
    cases_raw.append(tttt_raw^)

    var aaaa_raw: List[String] = [
        "AAAA",
        "AAAAA",
        "AAA",
        "AAAA",
        "",
        "AAAA",
        "AAAA",
        "AAAAA",
        "AAAA",
        "",
        "AAA",
        "AAAA",
        "AAAA",
        "AA",
        "AAAA",
    ]
    cases_raw.append(aaaa_raw^)

    var aaat_raw: List[String] = [
        "AAAA",
        "AAAAT",
        "T",
        "AAAT",
        "AAAT",
        "AAAT",
        "",
        "T",
        "AAAA",
        "",
        "AAAT",
        "T",
        "AAAT",
        "T",
        "AAAT",
    ]
    cases_raw.append(aaat_raw^)

    var t_raw: List[String] = [
        "T",
        "TT",
        "T",
        "",
        "T",
        "T",
        "TT",
        "",
        "T",
        "A",
        "T",
        "T",
        "",
        "T",
    ]
    cases_raw.append(t_raw^)

    var opts_with_likely = _vg_options(polish_rounds=50, likely_rounds=20)
    var opts_no_likely = _vg_options(polish_rounds=50, likely_rounds=0)

    for i in range(len(cases_raw)):
        var reads = _reads(cases_raw[i])
        var out_likely = consensus(reads.copy(), options=opts_with_likely)
        var out_edit_only = consensus(reads.copy(), options=opts_no_likely)
        assert_equal(len(out_likely), 1)
        assert_equal(len(out_edit_only), 1)
        assert_equal(_text(out_likely[0]), expected[i])
        assert_equal(_text(out_likely[0]), _text(out_edit_only[0]))

        # Also verify direct `polish` starting from the target does not inflate under `likely_rounds=20`.
        var members = List[Int](capacity=len(reads))
        for k in range(len(reads)):
            members.append(k)
        var pol_likely = polish(_bytes(expected[i]), reads, members, rounds=50, likely_rounds=20)
        var pol_edit_only = polish(_bytes(expected[i]), reads, members, rounds=50, likely_rounds=0)
        assert_equal(_text(pol_likely), expected[i])
        assert_equal(_text(pol_likely), _text(pol_edit_only))


def test_vg_call_single_read_and_unanimous_invariants() raises:
    """1 read returns an exact copy; N identical reads (including all-empty and short/long homopolymers) return an
    exact copy across `polish_rounds=50, likely_rounds=20`."""
    var opts = _vg_options(polish_rounds=50, likely_rounds=20)
    var scratch = ConsensusScratch()

    var targets = List[List[UInt8]]()
    targets.append(_bytes(""))
    targets.append(_bytes("A"))
    targets.append(_bytes("TTTT"))
    targets.append(_bytes("AAAAAA"))
    targets.append(_bytes("ACGTACGTACGTACGTACG"))  # 19 bp (< MIN_LIKELY_LEN)
    targets.append(_bytes("TTTTTTTTTTTTTTTTTTTTTTTTTT"))  # 26 bp (> MIN_LIKELY_LEN)
    targets.append(_rng_seq(501, 60))
    targets.append(_rng_seq(502, 240))

    for i in range(len(targets)):
        ref target = targets[i]
        # Single read invariant.
        var single = List[List[UInt8]]()
        single.append(target.copy())
        var out1 = consensus(scratch, single^, options=opts)
        assert_equal(len(out1), 1)
        assert_equal(_text(out1[0]), _text(target))

        # Unanimous N identical reads invariant across multiple multiplicities.
        for n in [2, 5, 12]:
            var copies = List[List[UInt8]](capacity=n)
            for _ in range(n):
                copies.append(target.copy())
            var out_n = consensus(scratch, copies^, options=opts)
            assert_equal(len(out_n), 1)
            assert_equal(_text(out_n[0]), _text(target))


def _with_backbone(backbone: List[UInt8], weight: Int, reads: List[List[UInt8]]) -> List[List[UInt8]]:
    var out = List[List[UInt8]](capacity=weight + len(reads))
    for _ in range(weight):
        out.append(backbone.copy())
    for i in range(len(reads)):
        out.append(reads[i].copy())
    return out^


def test_vg_call_backbone_weight_monotonicity() raises:
    """Prepending a clean backbone sequence improves and stabilizes noisy ties deterministically."""
    var opts = _vg_options()

    # 1. Symmetric 50/50 split between two distinct alleles (short 4-bp and medium 48-bp):
    # prepending weight >= 1 of either allele breaks the tie deterministically to that allele.
    var short_a = _bytes("ACGT")
    var short_b = _bytes("TGCA")
    var short_tie = List[List[UInt8]]()
    for _ in range(4):
        short_tie.append(short_a.copy())
        short_tie.append(short_b.copy())
    for w in [1, 2, 4]:
        var ca = consensus(_with_backbone(short_a, w, short_tie), options=opts)
        var cb = consensus(_with_backbone(short_b, w, short_tie), options=opts)
        assert_equal(_text(ca[0]), "ACGT")
        assert_equal(_text(cb[0]), "TGCA")

    var med_a = _rng_seq(601, 48)
    var med_b = med_a.copy()
    for pos in [6, 16, 26, 36]:
        med_b[pos] = UInt8(ord("A")) if med_b[pos] != UInt8(ord("A")) else UInt8(ord("T"))
    var med_tie = List[List[UInt8]]()
    for r in range(8):
        med_tie.append(_mutate(med_a if r % 2 == 0 else med_b, UInt64(6100 + r), 2))
    var med_prev_d = 1_000_000
    for w in [0, 1, 2, 4, 6]:
        var out_a = consensus(_with_backbone(med_a, w, med_tie), options=opts)
        var d_a = distance(Span(out_a[0]), Span(med_a))
        assert_true(d_a <= med_prev_d, String(t"backbone weight {w}: distance {d_a} exceeded previous {med_prev_d}"))
        med_prev_d = d_a
        # Deterministic across repeated calls.
        var out_a_repeat = consensus(_with_backbone(med_a, w, med_tie), options=opts)
        assert_equal(_text(out_a_repeat[0]), _text(out_a[0]))
    assert_equal(med_prev_d, 0)

    # 2. Noisy majority-error window: increasing clean backbone weight monotonically reduces edit distance to truth.
    var truth = _rng_seq(701, 90)
    var alt = truth.copy()
    for pos in [10, 25, 40, 55, 70, 80]:
        alt[pos] = UInt8(ord("C")) if alt[pos] != UInt8(ord("C")) else UInt8(ord("G"))
    var noisy = List[List[UInt8]]()
    for r in range(2):
        noisy.append(_mutate(truth, UInt64(7100 + r), 2))
    for r in range(5):
        noisy.append(_mutate(alt, UInt64(7200 + r), 2))

    var prev_d = 1_000_000
    var d0 = -1
    for w in [0, 1, 2, 4, 6, 8]:
        var out = consensus(_with_backbone(truth, w, noisy), options=opts)
        var d = distance(Span(out[0]), Span(truth))
        if w == 0:
            d0 = d
        assert_true(d <= prev_d, String(t"noisy window weight {w}: distance {d} exceeded previous {prev_d}"))
        prev_d = d
    assert_true(d0 > 0)
    assert_equal(prev_d, 0)


def test_vg_call_all_core_determinism() raises:
    """`consensus_batch` over 24 mixed `vg call` windows produces bit-exact identical output at `threads=1` vs
    `threads=hardware_threads()`, and matches serial per-window `consensus` calls."""
    var hw = hardware_threads()
    assert_true(hw >= 1)

    var batch = List[List[List[UInt8]]](capacity=24)

    # 0-3: empty, 1-bp, empty-majority, 50/50 empty-mix
    var b0: List[String] = ["", "", "", ""]
    batch.append(_reads(b0))
    var b1: List[String] = ["T", "T", "", "T", "TT", "T", "T"]
    batch.append(_reads(b1))
    var b2: List[String] = ["", "", "", "", "", "", "ACGT", "ACG", "A", ""]
    batch.append(_reads(b2))
    var b3: List[String] = ["", "", "", "", "AAA", "AAA", "AA", "AAAA", "", "", "AAAA", "A"]
    batch.append(_reads(b3))

    # 4-7: short homopolymers & single/unanimous windows
    var b4: List[String] = ["TTTT", "TTTTT", "TTT", "TTTT", "", "TTTT", "TTTT", "TTT", "TTTT"]
    batch.append(_reads(b4))
    var b5: List[String] = ["AAAA", "AAAAT", "T", "AAAT", "AAAT", "AAAT", "", "T", "AAAT", "AAAT"]
    batch.append(_reads(b5))
    var b6: List[String] = ["GCTAGCTA"]
    batch.append(_reads(b6))
    var b7: List[String] = ["GGGGGG", "GGGGGG", "GGGGGG", "GGGGGG", "GGGGGG"]
    batch.append(_reads(b7))

    # 8-23: 16 diverse noisy windows ranging from 4 bp to 520 bp, some with empty reads mixed in.
    var lengths: List[Int] = [4, 8, 15, 19, 20, 28, 45, 75, 110, 150, 210, 280, 340, 400, 460, 520]
    for i in range(len(lengths)):
        var truth = _rng_seq(UInt64(8000 + i), lengths[i])
        var reads = _make_noisy_window(truth, UInt64(9000 + i * 32), 10 + (i % 5), 3 + (i % 3))
        if i % 4 == 0:
            reads.append(List[UInt8]())
            reads.append(List[UInt8]())
        batch.append(reads^)

    assert_equal(len(batch), 24)

    var o1 = _vg_options(threads=1)
    var ohw = _vg_options(threads=hw)

    var res1 = consensus_batch(batch, options=o1)
    var res_hw = consensus_batch(batch, options=ohw)
    assert_equal(len(res1), 24)
    assert_equal(len(res_hw), 24)

    var scratch = ConsensusScratch()
    for i in range(24):
        assert_equal(len(res1[i]), 1)
        assert_equal(len(res_hw[i]), 1)
        assert_equal(
            _text(res_hw[i][0]),
            _text(res1[i][0]),
            String(t"batch window {i}: threads={hw} differed from threads=1"),
        )
        var serial = consensus(scratch, batch[i].copy(), options=o1)
        assert_equal(len(serial), 1)
        assert_equal(
            _text(res1[i][0]),
            _text(serial[0]),
            String(t"batch window {i}: batch 1T differed from serial consensus"),
        )


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
