"""Regression tests for the bugs the stage review found in polishing (docs/refactor.md): each failed before its fix."""

from std.random import random_ui64, seed
from std.sys import CompilationTarget
from std.testing import TestSuite, assert_equal, assert_raises, assert_true

from karan import distance
from sporos.fasta import read_file

from plegma.homopolymer import HomopolymerModel, _Fields
from plegma.kernel import BOTH, INSIDE
from plegma.polish import polish

comptime MODEL = "tests/data/regions/hifi_homopolymer_model.csv.gz"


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


def _text(seq: List[UInt8]) -> String:
    return String(unsafe_from_utf8=seq.copy())


def test_b1_inside_reads_are_aligned_whole() raises:
    """B1. Three reads span the consensus (`BOTH`) and equal it; six `INSIDE` reads are exact copies of its middle 80%.
    Every read already agrees with the consensus at zero cost (the inside ones as infixes), so polishing has nothing
    to mend. `_align_one` aligns `INSIDE` as `GLOBAL`, the inside reads pay for the uncovered ends, and the edit stage
    cuts the consensus toward them."""
    seed(41)
    var truth = _random(300)
    var reads = List[List[UInt8]]()
    var anchors = List[Int]()
    var members = List[Int]()
    for k in range(9):
        if k < 3:
            reads.append(truth.copy())
            anchors.append(BOTH)
        else:
            reads.append(List[UInt8](truth[30:270]))
            anchors.append(INSIDE)
        members.append(k)
    var polished = polish(truth, reads, members, 10, likely_rounds=0, anchors=anchors)
    assert_equal(_text(polished), _text(truth))


def test_b3_most_likely_counts_a_missing_length_as_zero() raises:
    """B3. A length of -1 means "no length here" in `reads_say_one` and `runs._best_length` (such reads do not vote);
    `most_likely` clamps it to m = 0, a read that skipped the run. Under the HiFi model each such read scores every n
    by P(0 | n): 50 of them beside one read saying 3 make the run 50 long (the model's longest), where 3 alone says 3.
    """
    var model = HomopolymerModel.parse(String(StringSpan(unsafe_from_utf8=Span(read_file(MODEL)))), MODEL)
    var lengths = List[Int](length=50, fill=-1)
    lengths.append(3)
    var strands = List[Int](length=51, fill=0)
    assert_equal(model.most_likely(0, 4, 4, [3], [0]), 3)
    assert_equal(model.most_likely(0, 4, 4, lengths, strands), 3)


def test_b4_a_long_insertion_at_the_start_underflows_the_likelihood() raises:
    """B4. Nine reads equal the consensus but for 1% errors; a tenth carries 160 extra letters before it (not an
    outlier: 160 edits over 760 letters). In the first segment that read's backward cell at column 0, read offset 0,
    is some stay^160 below its column's largest and underflows to 0, so `base` is -1e300 and every gain the read
    gives the segment +1e300, while its forward matrix (stay^136 at the band's edge) survives: the likelihood stage
    prepends a letter every round (8 A's). Insertions of 152..172 letters do it at these rates; shorter ones do not
    underflow, longer ones zero the forward matrix too and the read drops out."""
    seed(7)
    var truth = _random(600)
    var reads = List[List[UInt8]]()
    var members = List[Int]()
    for k in range(10):
        if k < 9:
            reads.append(_mutated(truth, 0.01))
        else:
            var junk = _random(160)
            junk.extend(truth.copy())
            reads.append(junk^)
        members.append(k)
    var polished = polish(truth, reads, members, 0, likely_rounds=20)
    assert_equal(_text(polished), _text(truth))


def test_b2_polish_checks_anchors_length() raises:
    """B2. `anchors` one long for three sequences: `_groups` reads `anchors[1]` and `anchors[2]` out of bounds instead
    of raising (`consensus` raises "anchors for" on the same input)."""
    seed(3)
    var truth = _random(100)
    var reads = List[List[UInt8]]()
    for _ in range(3):
        reads.append(truth.copy())
    with assert_raises():
        _ = polish(truth, reads, [0, 1, 2], 2, anchors=[BOTH])


def test_b2_polish_checks_member_indices() raises:
    """B2. A member index past the sequences: read out of bounds instead of raising."""
    seed(3)
    var truth = _random(100)
    var reads = List[List[UInt8]]()
    for _ in range(2):
        reads.append(truth.copy())
    with assert_raises():
        _ = polish(truth, reads, [0, 1, 5], 2)


def test_b5_model_values_are_correctly_rounded() raises:
    """B5. `_Fields.decimal` added 0.1^k digit by digit: the HiFi model's `-31.6376` parsed to -31.637600000000003,
    one ulp off (29,896 of the file's 76,092 values off, by up to 3 ulp). It is now atof's, correctly rounded."""
    var model = HomopolymerModel.parse(String(StringSpan(unsafe_from_utf8=Span(read_file(MODEL)))), MODEL)
    assert_equal(model.log_probability(0, 4, 4, 2, 1, 0), -31.637691)


def test_decimal_is_atof_on_both_paths() raises:
    """`_Fields.decimal` reads up to 15 digits without an exponent itself (an exact integer over an exact power of
    ten) and leaves the rest to `atof`: both give `atof`'s value, bit for bit, signs and zeros too."""
    var texts: List[String] = [
        "-31.6376",
        "0.1",
        "-0",
        "-0.0",
        "+7.25",
        "123456789012345",
        ".5",
        "5.",
        "0.000000000000001",
        "99999.9999999999",
        "1234567890123456",
        "0.1234567890123456789",
        "1e-3",
        "-2.5E+10",
        "6.02e23",
    ]
    seed(11)
    for _ in range(2000):
        var digits = 1 + Int(random_ui64(0, 16))
        var point = Int(random_ui64(0, UInt64(digits)))
        var text = String("-") if random_ui64(0, 1) == 1 else String()
        for d in range(digits):
            if d == point:
                text += "."
            text += String(Int(random_ui64(0, 9)))
        texts.append(text)
    for text in texts:
        var bytes = text.as_bytes()
        var fields = _Fields(0, len(bytes))
        var got = fields.decimal(bytes.unsafe_ptr())
        assert_true(got.to_bits() == atof(text).to_bits(), String(t"{text}: {got} is not atof's {atof(text)}"))
        assert_equal(fields.at, len(bytes))


def _peak_kb() raises -> Int:
    """The process's peak resident memory (VmHWM) in kB."""
    var status: String
    with open("/proc/self/status", "r") as f:
        status = f.read()
    for line in status.split("\n"):
        if line.startswith("VmHWM:"):
            var words = line.split()
            return Int(String(words[1]))
    raise Error("no VmHWM")


def test_b6_one_model_line_stays_small() raises:
    """B6. An 86-byte csv, its one line a run of n = m = 1000 (then `MAX_RUN`), sized the model's table n_count by
    m_count over 200 rows a length: 200 M floats, 1.6 GB, filled before the file was refused for a missing row.
    MAX_RUN is 200 now (shasta2's models stop at 50-60): 1000 is refused as it is read, and the longest line allowed
    stays under 500 MB."""
    for longest in [1000, 200]:
        var csv = String(
            t"base,strand,left,right,n,m,count,probability,logProbabilityDb\nA,0,*,*,{longest},{longest},1,1,0\n"
        )
        try:
            _ = HomopolymerModel.parse(csv)
        except:
            pass
    comptime if CompilationTarget.is_linux():
        assert_true(_peak_kb() < 500_000, String(t"peak {_peak_kb()} kB for one model line"))


def test_b7_short_window_empty_reads_not_dropped_as_outliers() raises:
    """B7. On tiny windows (e.g. vg call 0-4 bp snarls), `_without_outliers` previously dropped empty reads and 1-bp
    variants because `cost / extent > 0.3` whenever `extent <= 3`. With `MIN_OUTLIER_SPAN`, empty and shorter reads
    remain voters so edit-distance polishing reaches the true Levenshtein minimum."""
    var raw: List[String] = ["", "", "", "", "AAA", "AAA", "AA", "AAAA", "", "", "AAAA", "A"]
    var seqs = List[List[UInt8]]()
    var members = List[Int]()
    for i in range(len(raw)):
        seqs.append(List[UInt8](raw[i].as_bytes()))
        members.append(i)
    var start = List[UInt8]("AAAA".as_bytes())
    var out = polish(start, seqs, members, rounds=50, likely_rounds=20)
    assert_true(len(out) <= 1, String(t"expected length <= 1 (edit sum 17), got length {len(out)}"))


def test_b8_short_window_likelihood_no_homopolymer_inflation() raises:
    """B8. On short windows (< MIN_LIKELY_LEN), pair-HMM rate estimation has too few bases for `MAX_COPYING` to fire,
    which previously inflated short homopolymers (e.g. TTTT -> TTTTTT, AAAT -> AAAAT) that edit polishing solved."""
    var raw: List[String] = [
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
    var seqs = List[List[UInt8]]()
    var members = List[Int]()
    for i in range(len(raw)):
        seqs.append(List[UInt8](raw[i].as_bytes()))
        members.append(i)
    var start = List[UInt8]("AAAT".as_bytes())
    var out = polish(start, seqs, members, rounds=50, likely_rounds=20)
    assert_equal(String(StringSpan(unsafe_from_utf8=Span(out))), "AAAT")


def test_b9_likely_does_not_inflate_past_longest_anchored_read() raises:
    """B9. On fully-anchored read sets (modeled on chr21_16756434_16756457, max read 24 bp), deletion entropy in
    `_likely` previously inflated the consensus to 30 bp, longer than every input read."""
    var raw: List[String] = [
        "AAAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAATCTG",
        "AAAAAAAAAAAAAAAAAAAAAA",
        "AAAAAAAAAAAAAAAA",
    ]
    var seqs = List[List[UInt8]]()
    var members = List[Int]()
    var max_len = 0
    for i in range(len(raw)):
        var b = List[UInt8](raw[i].as_bytes())
        if len(b) > max_len:
            max_len = len(b)
        seqs.append(b^)
        members.append(i)
    var start = List[UInt8]("AAAAAAAAAAAAAAAAAATCTG".as_bytes())
    var out = polish(start, seqs, members, rounds=50, likely_rounds=20)
    assert_true(
        len(out) <= max_len,
        String(t"expected consensus length <= max read length {max_len}, got {len(out)}"),
    )


def test_b10_short_window_deletion_copying_guard() raises:
    """B10. On short windows (<= MAX_COPYING_DEL_LEN), deletion-dominated homopolymers where >70% of indels copy a
    neighbour must stop `_likely` so deletion entropy does not inflate the run (chr20_33803493 / chr20_42849056)."""
    var raw: List[String] = [
        "AAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAAAAAGG",
        "AAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAAGGG",
        "AAAAAAAAAAAAAAAAAAAAAAAAAAAGGG",
    ]
    var seqs = List[List[UInt8]]()
    var members = List[Int]()
    for i in range(len(raw)):
        seqs.append(List[UInt8](raw[i].as_bytes()))
        members.append(i)
    var start = List[UInt8]("AAAAAAAAAAAAAAAAAAAAAAAGGG".as_bytes())
    var out = polish(start, seqs, members, rounds=50, likely_rounds=20)
    assert_equal(String(StringSpan(unsafe_from_utf8=Span(out))), "AAAAAAAAAAAAAAAAAAAAAAAGGG")


def test_b11_without_outliers_never_drops_spanning_majority() raises:
    """B11. When every read spans both anchors (`BOTH`) and half or more exceed `OUTLIER` against a bloated initial
    consensus (modeled on chr20_5857775_5857787_0), `_without_outliers` keeps all reads so edit polishing recovers
    the true consensus instead of locking onto the minority bloat."""
    var raw: List[String] = [
        "TCTCTGTGTGTG",
        "TCTCTGTGTGTG",
        "TCTCTGTGTGTG",
        "TCTCTGTGTGTG",
        "TCTCTGTGTGTG",
        "TCTCTGTGTGTG",
        "TCTCTCTGTGTG",
        "TCTCTCTGTGTG",
        "TCTCTCTGTGTG",
        "TCTCTCTCTCTGTGTGTG",
        "TCTCTCTCTCTGTGTGTG",
        "TCTCTCTCTCTGTGTGTG",
        "TCTCTCTCTGTGTGTG",
        "TCTCTCTCTGTGTGTG",
        "GTGTGTG",
        "GTGTGTG",
        "TCTCTCTGTGTGTG",
        "TCTCTCTCTCTCTGTGTGTG",
        "TCTGTGTGTGTG",
    ]
    var seqs = List[List[UInt8]]()
    var members = List[Int]()
    for i in range(len(raw)):
        seqs.append(List[UInt8](raw[i].as_bytes()))
        members.append(i)
    var start = List[UInt8]("TCTCTCTCTCTCTGTGTGTG".as_bytes())
    var out = polish(start, seqs, members, rounds=50, likely_rounds=20)
    assert_equal(String(StringSpan(unsafe_from_utf8=Span(out))), "TCTCTGTGTGTG")


def test_b12_without_outliers_filters_divergent_reads_on_long_windows() raises:
    """B12. On long windows (`> MAX_KEEP_ALL_SPAN`), `_without_outliers` keeps filtering `> OUTLIER` divergent reads
    even when half or more exceed `OUTLIER`, preventing noisy repeat-copy reads from corrupting the consensus."""
    var unit = String("ACGTACGTAC")  # 10 bp
    var true_str = String("")
    for _ in range(30):
        true_str += unit  # 300 bp
    var div_str = String("")
    for _ in range(30):
        div_str += "TTTTGGGGAA"  # 300 bp, ~70% divergent from true_str
    var seqs = List[List[UInt8]]()
    var members = List[Int]()
    for i in range(4):
        seqs.append(List[UInt8](true_str.as_bytes()))
        members.append(i)
    for i in range(6):
        seqs.append(List[UInt8](div_str.as_bytes()))
        members.append(4 + i)
    var start = List[UInt8](true_str.as_bytes())
    var out = polish(start, seqs, members, rounds=50, likely_rounds=0)
    assert_equal(String(StringSpan(unsafe_from_utf8=Span(out))), true_str)


def test_b13_without_outliers_never_collapses_long_window_to_singleton() raises:
    """B13. On long windows (`> MAX_KEEP_ALL_SPAN`), `_without_outliers` must not drop the spanning majority when
    fewer than 2 reads agree with the initial POA backbone (`kept_both < 2`); otherwise a single read hijacks
    polishing (HG002 chr12:111305294-111307161.0: 3-read cluster [19, 3] kept a false 337 bp deletion)."""
    var unit = String("ACGTACGTAC")  # 10 bp
    var true_str = String("")
    for _ in range(30):
        true_str += unit  # 300 bp
    var maj_str = String("")
    for _ in range(16):
        maj_str += unit  # 160 bp (~47% shorter than 300 bp -> exceeds OUTLIER=0.3)
    var seqs = List[List[UInt8]]()
    var members = List[Int]()
    seqs.append(List[UInt8](true_str.as_bytes()))
    members.append(0)
    for i in range(2):
        seqs.append(List[UInt8](maj_str.as_bytes()))
        members.append(1 + i)
    var start = List[UInt8](true_str.as_bytes())
    var out = polish(start, seqs, members, rounds=50, likely_rounds=0)
    assert_true(
        len(out) < true_str.byte_length(), String(t"expected majority to pull consensus shorter, got {len(out)}")
    )


def test_b14_short_str_pure_indel_reads_not_dropped_as_outliers() raises:
    """B14. On short STR windows (<= SHORT_INDEL_OUTLIER_SPAN), BOTH-anchored reads whose edits are pure length
    differences (<= SHORT_INDEL_MAX_EXCESS non-length edits) are retained instead of dropped as outliers, allowing
    edit-distance polishing to reach the true optimum (chr20_33210619 / chr21_38064254)."""
    var raw: List[String] = [
        "GAGAGAGAGAGAGACAGAGAG",
        "GAGAGAGAGAGAGACAGAGAG",
        "GAGAGAGAGAGAGACAGAGAG",
        "GAGAGAGAGAGAGAGACAGAGAGAG",
        "GAGAGAGAGAGAGAGACAGAGAGAG",
        "GAGAGAGAGAGAGACAGAG",
        "GAGAGAGAGAGAGACAGAG",
        "GAGAGAGAGAGAGAGAGACAGAGAG",
        "GAGAGAGAGAGAC",
        "GAGAGAGAGACAGAGAG",
        "GAGAGAGAGAGAGACAGAGAGAG",
        "GAGAGAGAGACAGAGAGAGAGAG",
        "GAGAGAGAGACAGAGAGAGAG",
        "GAGAGAGAGAGAGAGAGAGACAGAGAGAGAGAG",
        "GAGAGAGAGAGAGAGAG",
        "GAGAGAGAGAGAGAGA",
        "GAGAGAGAGAGAGACAG",
    ]
    var seqs = List[List[UInt8]]()
    var members = List[Int]()
    for i in range(len(raw)):
        seqs.append(List[UInt8](raw[i].as_bytes()))
        members.append(i)
    var start = List[UInt8]("GAGAGAGAGAGAGAGAGAGACAGAGAGAG".as_bytes())
    var out = polish(start, seqs, members, rounds=50, likely_rounds=20)
    assert_equal(String(StringSpan(unsafe_from_utf8=Span(out))), "GAGAGAGAGAGAGACAGAGAG")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
