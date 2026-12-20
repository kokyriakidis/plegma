from std.math import log10
from std.random import random_ui64, seed
from std.testing import assert_equal, assert_true, TestSuite

from plegma.homopolymer import FLANK_UNKNOWN, STRAND_UNKNOWN, HomopolymerModel, reads_say_one
from plegma.polish import polish

comptime PATH = "build/test_homopolymer.csv"


def _rows(mut text: String, base: String, strand: Int, left: String, right: String, n: Int, peak: Int, count: Int):
    """One (base, strand, flanks, n) row of the model, m 0 to 4: 0.9 at `peak`, 0.025 elsewhere."""
    for m in range(5):
        var p = 0.9 if m == peak else 0.025
        text.write(base, ",", strand, ",", left, ",", right, ",", n, ",", m, ",")
        text.write(count if m == peak else 0, ",", p, ",", 10.0 * log10(p), "\n")


def _model() raises -> HomopolymerModel:
    """shasta2's own test model: true lengths 2 and 3, observed 0 to 4, every base alike; in the * rows strand 0 reads
    a run right 90% of the time, strand 1 one letter short 90%; for A between C and G strand 0 reads it short too."""
    var text = _model_text()
    with open(PATH, "w") as f:
        f.write(text)
    return HomopolymerModel.load(PATH)


def _model_text() -> String:
    var text = String("base,strand,left,right,n,m,count,probability,logProbabilityDb\n")
    for base in [String("A"), String("C"), String("G"), String("T")]:
        for strand in range(2):
            for n in range(2, 4):
                _rows(text, base, strand, "*", "*", n, n if strand == 0 else n - 1, 100)
    for n in range(2, 4):
        _rows(text, "A", 0, "C", "G", n, n - 1, 0)
    return text^


def test_strands_and_flanks_as_shasta2_tests_them() raises:
    var model = _model()
    var any = FLANK_UNKNOWN
    # A strand 0 read of 3 and a strand 1 read of 2 both say 3; as one strand they tie, and a tie goes to 2.
    assert_equal(model.most_likely(0, any, any, [3, 2], [0, 1]), 3)
    assert_equal(model.most_likely(0, any, any, [3, 2], [0, 0]), 2)
    assert_equal(model.most_likely(0, any, any, [2, 2], [1, 1]), 3)
    # Between C and G a strand 0 read of 2 says 3; between other flanks, with no row of their own, 2.
    assert_equal(model.most_likely(0, 1, 2, [2, 2], [0, 0]), 3)
    assert_equal(model.most_likely(0, 2, 1, [2, 2], [0, 0]), 2)
    assert_equal(model.most_likely(0, 3, 2, [2, 2], [0, 0]), 2)
    # Strand unknown: the two strands half each; strand 0's read of 3 then outweighs nothing else.
    assert_equal(model.most_likely(0, any, any, [3], [STRAND_UNKNOWN]), 3)


def test_polish_takes_the_runs_most_likely_length() raises:
    # A truth with one run (TTT) and no other: three strand 0 reads report it whole, five strand 1 reads one short,
    # as the model says strand 1 reads it. Their vote makes it TT; the model, TTT.
    seed(7)
    var model = _model()
    # Random A, C and G, no letter twice in a row, and TTT in the middle.
    var letters = "ACG".as_bytes()
    var truth = List[UInt8]()
    var short = List[UInt8]()
    for i in range(120):
        if i == 60:
            for t in range(3):
                truth.append(UInt8(ord("T")))
                if t > 0:
                    short.append(UInt8(ord("T")))
            continue
        var c = letters[Int(random_ui64(0, 2))]
        while len(truth) > 0 and c == truth[len(truth) - 1]:
            c = letters[Int(random_ui64(0, 2))]
        truth.append(c)
        short.append(c)
    var reads = List[List[UInt8]]()
    var strands = List[Int]()
    var members = List[Int]()
    for k in range(8):
        reads.append(truth.copy() if k < 3 else short.copy())
        strands.append(0 if k < 3 else 1)
        members.append(k)
    var plain = polish(short, reads, members, 50, likely_rounds=0)
    assert_true(plain == short)
    var modelled = polish(short, reads, members, 50, likely_rounds=0, homopolymers=model, strands=strands)
    assert_true(modelled == truth)


def test_reads_say_one_counts_only_reads_with_a_length() raises:
    # Reads with no length there (-1) do not vote: counted, they took the lower median to 1.
    assert_true(not reads_say_one(_lengths("-1,-1,1,1,3,3,3")))
    assert_true(reads_say_one(_lengths("1,1,1,-1,-1,-1,-1")))
    assert_true(not reads_say_one(_lengths("1,1,-1,-1")))


def _lengths(text: String) raises -> List[Int]:
    var out = List[Int]()
    for word in text.split(","):
        out.append(Int(word))
    return out^


def test_malformed_model_lines_raise() raises:
    """A line the table cannot hold, or one whose numbers or fields are malformed, raises for that reason; none is
    read into some other row or written past the table."""
    var text = _model_text()
    _ = HomopolymerModel.parse(text)
    var lines: List[String] = [
        "A,1,*,*,65538,1,10,0.9,-3.0",  # n past 16 bits once wrapped into another row
        "A,0,*,*,2,9223372036854775809,10,0.9,-0.45",  # m wraps negative
        "A,0,*,*,2,1,10,0.9,-0.45,",  # a trailing comma
        "A,0,*,*,2,1,10,0.9,-3.0e",  # an exponent without digits
    ]
    var reasons: List[String] = ["a run past", "a number out of range", "9 fields expected", "an exponent without"]
    for k in range(len(lines)):
        var message = String()
        try:
            _ = HomopolymerModel.parse(text + lines[k] + "\n")
        except e:
            message = String(e)
        assert_true(reasons[k] in message, message)


def test_most_likely_avoids_bimodal_valley() raises:
    """Bimodal read distributions should pick a supported peak rather than a zero/deep valley, while one-sided
    strand-biased shifts keep the shifted true length."""
    var text = String("base,strand,left,right,n,m,count,probability,logProbabilityDb\n")
    for base in [String("A"), String("C"), String("G"), String("T")]:
        for strand in range(2):
            for n in range(2, 5):
                for m in range(6):
                    var d = abs(m - n)
                    var p = 0.70 if d == 0 else (0.13 if d == 1 else 0.01)
                    var cnt = 700 if d == 0 else (130 if d == 1 else 10)
                    text.write(base, ",", strand, ",*,*,", n, ",", m, ",", cnt, ",", p, ",", 10.0 * log10(p), "\n")
    var model = HomopolymerModel.parse(text)
    var any = FLANK_UNKNOWN

    # Case 1: zero-read valley at n=3 between peaks n=2 (5 reads) and n=4 (3 reads) -> picks n=2.
    assert_equal(model.most_likely(0, any, any, [2, 2, 2, 2, 2, 4, 4, 4], [0, 0, 0, 0, 0, 0, 0, 0]), 2)

    # Case 2: deep-dip valley at n=3 (4 reads) between n=2 (15 reads) and n=4 (8 reads) -> picks n=2.
    var dip_lens = List[Int]()
    var dip_strands = List[Int]()
    for _ in range(15):
        dip_lens.append(2)
        dip_strands.append(0)
    for _ in range(4):
        dip_lens.append(3)
        dip_strands.append(0)
    for _ in range(8):
        dip_lens.append(4)
        dip_strands.append(0)
    assert_equal(model.most_likely(0, any, any, dip_lens, dip_strands), 2)

    # Case 3: one-sided systematic strand shift ([2, 2, 2] on strand 1 where model says n=3) stays at n=3.
    var shifted = _model()
    assert_equal(shifted.most_likely(0, any, any, [2, 2, 2], [1, 1, 1]), 3)

    # Case 4: broad, -1-skewed distribution (p0 - pl < 6 dB) does not suppress a legitimate dip at n=3.
    var broad_text = String("base,strand,left,right,n,m,count,probability,logProbabilityDb\n")
    for base in [String("A"), String("C"), String("G"), String("T")]:
        for strand in range(2):
            for n in range(2, 5):
                for m in range(6):
                    var p = 0.46 if m == n else (0.34 if m == n - 1 else (0.11 if m == n + 1 else 0.03))
                    var cnt = Int(p * 1000.0)
                    broad_text.write(
                        base, ",", strand, ",*,*,", n, ",", m, ",", cnt, ",", p, ",", 10.0 * log10(p), "\n"
                    )
    var broad = HomopolymerModel.parse(broad_text)
    var broad_lens = List[Int]()
    var broad_strands = List[Int]()
    for _ in range(12):
        broad_lens.append(2)
        broad_strands.append(0)
    for _ in range(3):
        broad_lens.append(3)
        broad_strands.append(0)
    for _ in range(5):
        broad_lens.append(4)
        broad_strands.append(0)
    assert_equal(broad.most_likely(0, any, any, broad_lens, broad_strands), 3)


def test_most_likely_bounds_sparse_high_n_jumps() raises:
    # A sparse model where n=2 has a huge prior and n=29 has a slightly flatter tail than n=21 must not
    # jump from obs=[46]*16 to n=2 or from obs=[21]*16 to n=29, while still allowing +2 correction at 20 -> 22.
    var text = String("base,strand,left,right,n,m,count,probability,logProbabilityDb\n")
    for base in [String("A"), String("C"), String("G"), String("T")]:
        for strand in range(2):
            for n in [2, 20, 21, 22, 29, 46]:
                var row_count = 100000 if n == 2 else (500 if n in [20, 21, 22] else 10)
                for m in range(50):
                    var p = 0.001
                    if n == 2 and m == 46:
                        p = 0.02  # combined with huge prior, beats n=46 if unbounded
                    elif n == 46 and m == 46:
                        p = 0.05
                    elif n == 29 and m == 21:
                        p = 0.40  # beats n=21 if unbounded
                    elif n == 21 and m == 21:
                        p = 0.25
                    elif n == 22 and m == 20:
                        p = 0.60  # genuine +2 shift within [p10 - margin, p90 + margin]
                    elif n == 20 and m == 20:
                        p = 0.20
                    elif m == n:
                        p = 0.50
                    var c = row_count if m == n else 0
                    text.write(base, ",", strand, ",*,*,", n, ",", m, ",", c, ",", p, ",", 10.0 * log10(p), "\n")
    var model = HomopolymerModel.parse(text)
    var obs46 = List[Int](length=16, fill=46)
    var obs21 = List[Int](length=16, fill=21)
    var obs20 = List[Int](length=16, fill=20)
    var s = List[Int](length=16, fill=0)
    var any = FLANK_UNKNOWN
    assert_equal(model.most_likely(1, any, any, obs46, s), 46)
    assert_equal(model.most_likely(1, any, any, obs21, s), 21)
    assert_equal(model.most_likely(1, any, any, obs20, s), 22)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
