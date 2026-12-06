"""Regression tests for the bugs the stage review found in building the POA (docs/refactor.md): each failed before its
fix."""

from std.random import random_ui64, seed
from std.testing import TestSuite, assert_equal, assert_raises, assert_true

from plegma.consensus import ConsensusOptions, ConsensusScratch, consensus, polished
from plegma.graph import Graph
from plegma.homopolymer import HomopolymerModel
from plegma.join import _Placing, _pick_unambiguous, repeat_period
from plegma.kernel import BOTH, INSIDE, LEFT, RIGHT
from plegma.poa import PoaOptions, poa
from plegma.trace import Trace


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


def _slice(seq: List[UInt8], start: Int, end: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=end - start)
    for i in range(start, end):
        out.append(seq[i])
    return out^


def _three() -> List[List[UInt8]]:
    seed(3)
    var truth = _random(400)
    return [truth.copy(), _mutated(truth, 0.03), _mutated(truth, 0.03)]


def test_poa_rejects_options_check_rejects() raises:
    """`poa` never calls `PoaOptions.check()`: an order that is none of INPUT_ORDER, GUIDE_ORDER and LONGEST_FIRST
    (99) runs silently as the input order. `consensus` raises on it; `poa` must too."""
    var options = PoaOptions()
    options.order = 99
    with assert_raises():
        options.check()
    var names: List[String] = ["a", "b", "c"]
    var seqs = _three()
    with assert_raises():
        _ = poa(names, seqs, [BOTH, BOTH, BOTH], options, Graph())


def test_poa_rejects_more_anchors_than_reads() raises:
    """`poa` never compares `len(anchors)` with `len(seqs)`: four anchors for three reads run silently, the fourth
    ignored. `consensus` raises on it; `poa` must too."""
    var names: List[String] = ["a", "b", "c"]
    var seqs = _three()
    with assert_raises():
        _ = poa(names, seqs, [BOTH, BOTH, BOTH, LEFT], PoaOptions(), Graph())


def test_poa_does_not_build_an_inside_read_as_spanning() raises:
    """`poa` documents `BOTH`, `LEFT` or `RIGHT`; an `INSIDE` read (a 200-letter piece from the middle) falls into
    the `else` of the anchor split (poa.mojo, `spanning.append(r)`) and is aligned globally as a spanning read.
    It raises."""
    seed(7)
    var truth = _random(600)
    var names: List[String] = ["a", "b", "c", "d"]
    var seqs: List[List[UInt8]] = [truth.copy(), truth.copy(), truth.copy(), _slice(truth, 200, 400)]
    var raised = False
    try:
        var made = poa(names, seqs, [BOTH, BOTH, BOTH, INSIDE], PoaOptions(), Graph())
        assert_true(3 not in made.spanning, "the INSIDE read was built as a spanning read")
    except e:
        raised = "INSIDE" in String(e)
    assert_true(raised, "poa took an INSIDE read")


def test_poa_with_fewer_anchors_than_reads_raises() raises:
    """`poa` never compares `len(anchors)` with `len(seqs)`: three reads with one anchor read `anchors[1]` out of
    bounds in `ends_checked` (anchored.mojo, `anchors[r]` over `range(len(seqs))`). Under bounds assertions (the
    default build) the process aborts here instead of raising; under `-D ASSERT=none` it reads past the list. Last,
    as the abort ends the run."""
    var names: List[String] = ["a", "b", "c"]
    var seqs = _three()
    with assert_raises():
        _ = poa(names, seqs, [BOTH], PoaOptions(), Graph())


def test_one_sided_reads_give_one_consensus_in_any_input_order() raises:
    """`plegma poa -p` (the default) promises "the consensus is the same in any input order". With no spanning read
    each side is built longest read first; ties went by input place (`_longest_first`), so two one-sided reads of
    one length changed places with the input order. Ties now go by letter order. Six left and six right reads at 8% (the tenth set of seed 5): left
    reads 2 and 3 are both 801 letters, and swapping only those two changes the unpolished consensus (1199 letters
    one way; polished, 1200 against 1201). The guide order of spanning reads is order-free
    (test_verify_poa.mojo::test_guide_order_gives_one_consensus_for_any_input_order)."""
    seed(5)
    _ = _random(600)
    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    for _ in range(10):
        var t = _random(1200)
        seqs = List[List[UInt8]]()
        anchors = List[Int]()
        for k in range(12):
            var anchor = LEFT if k < 6 else RIGHT
            seqs.append(_mutated(_slice(t, 0, 800) if anchor == LEFT else _slice(t, 400, 1200), 0.08))
            anchors.append(anchor)
    assert_equal(len(seqs[2]), len(seqs[3]))
    var options = ConsensusOptions()
    options.polish_rounds = 0
    options.likely_rounds = 0
    var swapped = seqs.copy()
    var held = swapped[2].copy()
    swapped[2] = swapped[3].copy()
    swapped[3] = held^
    assert_true(consensus(swapped^, anchors, options=options) == consensus(seqs^, anchors, options=options))


def test_repeat_period_is_the_unit_length() raises:
    """Brute-force oracle: a perfect tandem array of a random unit of length p has smallest period p (every letter
    equals the one p on, and no shorter shift does that). `repeat_period` returns the smallest candidate whose
    +-max(1, p // 20) window covers the true distance: p - 1 for p < 40 (2 for a period-3 array, which is no period
    of it), 96 for 100, 239 for 250. `join_sides` shifts copies by this period."""
    seed(11)
    for p in [3, 5, 10, 27, 100, 250]:
        var unit = _random(p)
        var array = List[UInt8]()
        while len(array) < max(6 * p, 300):
            array.extend(unit.copy())
        var smallest = 0
        for d in range(1, len(array)):
            var periodic = True
            for i in range(len(array) - d):
                if array[i] != array[i + d]:
                    periodic = False
                    break
            if periodic:
                smallest = d
                break
        assert_equal(smallest, p)
        assert_equal(repeat_period(array, 0, len(array)), p, String(t"unit {p}"))


def test_a_starting_msa_without_a_letter_is_refused() raises:
    """`poa` into a graph made of an MSA whose rows hold no letter (`from_msa(["e"], ["----"])`: columns and a path,
    no node) took the branch for a graph with paths, where one-sided reads are aligned between the paths' ends: there
    are none, every node a read aligned to was dropped, and three exact left and three exact right reads of one
    200-letter sequence gave an empty consensus over 404 columns. It is refused now."""
    var reads = List[List[UInt8]]()
    var anchors = List[Int]()
    var names = List[String]()
    for k in range(6):
        reads.append(List[UInt8](length=200, fill=UInt8(ord("A")) + UInt8(k % 2)))
        anchors.append(LEFT if k < 3 else RIGHT)
        names.append(String(t"r{k}"))
    with assert_raises(contains="hold no letter"):
        _ = poa(names, reads, anchors, PoaOptions(), Graph.from_msa(["e"], ["----"]))


def test_poa_rejects_mismatched_names_length() raises:
    var seqs = _three()
    var names: List[String] = ["a", "b"]
    with assert_raises():
        _ = poa(names, seqs, [BOTH, BOTH, BOTH], PoaOptions(), Graph())


def test_polished_validates_options_and_lengths() raises:
    var seqs = _three()
    var names: List[String] = ["a", "b", "c"]
    var made = poa(names, seqs, [BOTH, BOTH, BOTH], PoaOptions(), Graph())
    var scratch = ConsensusScratch()
    var bad_opts = ConsensusOptions()
    bad_opts.poa.order = 99
    with assert_raises():
        _ = polished(scratch, made, seqs, [BOTH, BOTH, BOTH], List[Int](), bad_opts, HomopolymerModel())
    with assert_raises():
        _ = polished(scratch, made, seqs, [BOTH, BOTH], List[Int](), ConsensusOptions(), HomopolymerModel())
    with assert_raises():
        _ = polished(scratch, made, seqs, [BOTH, BOTH, BOTH], [0, 1], ConsensusOptions(), HomopolymerModel())


def test_pick_unambiguous_skips_best_self_comparison() raises:
    var left = List[UInt8](length=300, fill=UInt8(ord("A")))
    var right = List[UInt8](length=300, fill=UInt8(ord("A")))
    var placings: List[_Placing] = [
        _Placing(
            diagonal=-50,
            cut_left=250,
            cut_right=250,
            edits=0,
            letters=250,
            how="self",
            path=List[Int](),
            path_from=0,
            edits_after=List[Int](),
        )
    ]
    var joined = _pick_unambiguous(left, right, placings, 0, Trace())
    assert_equal(len(joined), 300)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
