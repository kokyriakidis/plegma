"""Regression tests for the defects the stage review found in the kernel and the graph (docs/refactor.md): each
failed before its fix."""

from std.testing import TestSuite, assert_equal, assert_true

from plegma.cigar import pairing_from_cigar
from plegma.graph import Graph
from plegma.kernel import GLOBAL, Scoring, align_to_graph
from plegma.order import _minimizer_keys, guide_order
from plegma.seeds import sketch
from plegma.topology import Topology
from sporos import minimizer_positions


def _bytes(text: StringSpan) -> List[UInt8]:
    return List[UInt8](text.as_bytes())


def _random(n: Int, seed: Int) -> List[UInt8]:
    var out = List[UInt8]()
    var state = UInt64(seed) * 0x9E3779B97F4A7C15 + 1
    for _ in range(n):
        state ^= state >> 12
        state ^= state << 25
        state ^= state >> 27
        out.append("ACGT".as_bytes()[Int((state * 0x2545F4914F6CDD1D) >> 62)])
    return out^


def test_heaviest_path_into_a_partial_order_ignores_old_scratch() raises:
    """Claim 3. `heaviest_path_into` promises `heaviest_path(order)`. Its `score` and `next` keep, for nodes outside
    `order`, what an earlier call left: given the order of part of the graph (`Topology(graph, allowed)`) after a
    call over the whole graph, the walk leaves the part through an old `next` and runs on to the graph's end, where
    `heaviest_path` stops at the first node outside. Latent: every caller in plegma passes a full order today."""
    var graph = Graph()
    _ = graph.add("a", _bytes("ACGTACGTAC"))
    _ = graph.add_twin_path("b", 0)
    var starts = List[Int]()
    var ends = List[Int]()
    var score = List[Int]()
    var next = List[Int]()
    var out = List[Int]()
    graph.heaviest_path_into(Topology(graph).order, starts, ends, score, next, out)
    var allowed = List[Bool](length=len(graph), fill=False)
    for v in range(5):
        allowed[v] = True
    var part = Topology(graph, allowed).order.copy()
    graph.heaviest_path_into(part, starts, ends, score, next, out)
    var want = graph.heaviest_path(part)
    assert_equal(len(out), len(want), String(t"into {len(out)} nodes, fresh {len(want)}"))
    assert_equal(out, want)


def test_a_letter_the_kernel_matches_lands_on_its_node() raises:
    """Claim 4. The kernel scores letters by `encode_base`, where U is T: ACGU against the path ACGT scores four
    matches, 8. `fuse_nodes` lands letters by their bytes, so the U the kernel matched to T's node gets a node of
    its own beside it, and the read's path leaves T's. (`base_code`, which the minimap2 port's seeds use, says U is
    no base at all, and `plegma.consensus` documents "any other letter matches none".) The kernel and the graph
    should agree on which letters are one."""
    var graph = Graph()
    _ = graph.add("t", _bytes("ACGT"))
    var read = _bytes("ACGU")
    var found = align_to_graph(graph, Topology(graph), Span(read), Scoring(), GLOBAL, -1)
    _ = graph.fuse_nodes("u", Span(read), found.nodes)
    var matched = found.score == 4 * Int(Scoring().match_score)
    var shared = graph.paths[1][3] == graph.paths[0][3]
    assert_true(matched == shared, String(t"kernel score {found.score}, read on T's node: {shared}"))


def test_guide_order_refuses_k_past_31() raises:
    """A k-mer's 2k bits and a spare must fit in 64: k = 32 shifted a UInt64 by 64 (undefined); it raises now."""
    var a = _random(80, 11)
    var raised = False
    try:
        _ = _minimizer_keys(Span(a), 32, 5)
    except e:
        raised = "k 32" in String(e)
    assert_true(raised, "k = 32 taken")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
