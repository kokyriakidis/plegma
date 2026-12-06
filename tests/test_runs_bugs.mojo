"""Regression tests of the run-noise bugs the second review found in runs.mojo: each failed at e7a04f3 and says in its
docstring what it shows."""

from std.random import random_ui64, seed
from std.testing import TestSuite, assert_equal, assert_true

from karan import Aligner

from plegma.graph import Graph
from plegma.kernel import LEFT, RIGHT
from plegma.poa import PoaOptions, poa
from plegma.runs import _apart_by_runs_alone

comptime LETTERS = "ACGT"


def _bytes(text: String) -> List[UInt8]:
    return List[UInt8](text.as_bytes())


def _text(seq: List[UInt8]) -> String:
    return String(unsafe_from_utf8=seq.copy())


def _every(alphabet: Int, longest: Int) -> List[List[UInt8]]:
    """Every sequence of 1 to `longest` letters over the first `alphabet` letters."""
    var out = List[List[UInt8]]()
    var last = List[List[UInt8]]()
    last.append(List[UInt8]())
    for _ in range(longest):
        var longer = List[List[UInt8]]()
        for seq in last:
            for x in range(alphabet):
                var s = seq.copy()
                s.append(LETTERS.as_bytes()[x])
                longer.append(s^)
        for seq in longer:
            out.append(seq.copy())
        last = longer^
    return out^


def test_apart_by_runs_alone_is_the_same_for_a_pair_and_its_swap() raises:
    """`runs._apart_by_runs_alone(a, b)` answers whether two sequences differ only by letters added to or dropped from
    runs, which does not depend on which of the two is called `a`. It does here: AACAC against ACAACC (three runs each
    a letter apart) is yes at `noise_run` 2, ACAACC against AACAC is no, because the unit-cost alignment (ties to the
    left) is all gaps one way and takes substitutions the other. `clustered_consensus` (no homopolymer model) joins
    two clusters on this answer, so whether they join depends on which cluster comes first. Expected: no pair of
    sequences of A and C (up to 8 letters at `noise_run` 2, up to 10 at 3, the default; lengths within 3 of each
    other) answers differently when swapped."""
    var aligner = Aligner(warm=False)
    var runs = List[Int]()
    var single = False
    var report = String()
    var total = 0
    for noise_run in [2, 3]:
        var seqs = _every(2, 8 if noise_run == 2 else 10)
        var differ = 0
        var example = String()
        var join_differ = 0
        var join_example = String()
        for a in seqs:
            for b in seqs:
                if len(b) > len(a) + 3 or len(a) > len(b) + 3:
                    continue
                var one = _apart_by_runs_alone(aligner, a, b, noise_run, runs, single)
                var joins = one and single
                var other = _apart_by_runs_alone(aligner, b, a, noise_run, runs, single)
                if one != other:
                    differ += 1
                    if differ == 1:
                        example = String(t"{_text(a)} against {_text(b)}: {one}, swapped: {other}")
                if joins != (other and single):
                    join_differ += 1
                    if join_differ == 1:
                        join_example = String(t"{_text(a)} against {_text(b)}")
        total += differ
        report += String(
            t"noise_run {noise_run}: {differ} ordered pairs differ from their swap ({example}), {join_differ} of them"
            t" in what clustered_consensus joins on, yes and single ({join_example}); "
        )
    assert_equal(total, 0, report)


def test_apart_by_runs_alone_at_noise_run_1_treats_a_run_dropped_and_a_run_added_alike() raises:
    """At `noise_run` 1 (allowed: `ConsensusOptions.check` takes 0 or more) a run that goes altogether counts as run
    noise (CAT against CT: yes), the same run coming does not (CT against CAT: no); likewise A against nothing and
    nothing against A. Expected: the same answer both ways, whichever it is."""
    var aligner = Aligner(warm=False)
    var runs = List[Int]()
    var single = False
    for pair in [("CAT", "CT"), ("A", ""), ("CAAT", "CAACT")]:
        var a = _bytes(String(pair[0]))
        var b = _bytes(String(pair[1]))
        var one = _apart_by_runs_alone(aligner, a, b, 1, runs, single)
        var other = _apart_by_runs_alone(aligner, b, a, 1, runs, single)
        assert_equal(one, other, String(t"'{pair[0]}' against '{pair[1]}': {one}, swapped: {other}"))


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
