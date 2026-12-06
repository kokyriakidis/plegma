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


def test_one_full_window_has_a_minimizer() raises:
    """Claim 5. k + w - 1 letters hold w k-mers, one full window, so one minimizer at least (sporos's
    `minimizer_positions` gives it; minimap2's `mm_sketch` keeps a short sequence's too). `_minimizer_keys` gave
    none below k + w letters."""
    var seq = _random(19 + 10 - 1, 5)
    assert_true(len(minimizer_positions(Span(seq), k=19, w=10)) > 0, "sporos gives none either")
    assert_true(len(_minimizer_keys(Span(seq), 19, 10)) > 0, "no key for one full window")


def test_guide_order_puts_identical_short_reads_first() raises:
    """Claim 5, seen in the order. Three reads of k + w - 1 = 28 letters: two identical, one unrelated and first in
    letter order. The identical pair is the most similar (multiset Jaccard 1), so `guide_order`'s docstring puts it
    first; with no keys every similarity is 0 and the order is the reads' letter order. At 29 letters it is right."""
    for length in [29, 28]:
        var twin = _random(length, 7)
        twin[0] = UInt8(ord("T"))
        var other = _random(length, 8)
        other[0] = UInt8(ord("A"))
        var seqs = List[List[UInt8]]()
        seqs.append(other.copy())
        seqs.append(twin.copy())
        seqs.append(twin.copy())
        var order = guide_order(seqs)
        assert_true(order[0] != 0 and order[1] != 0, String(t"{length} letters: the unrelated read placed first"))


def test_from_msa_then_msa_keeps_an_all_gap_column_in_place() raises:
    """Claim 2. `from_msa(rows).msa()` should give the rows back. An all-gap column has no node and no edge, so
    `column_order` (Kahn's, columns in index order among the ready) places it first among the columns ready at the
    start: AC-G comes back A-CG. The rows still spell their sequences."""
    var names: List[String] = ["a", "b"]
    var rows: List[String] = ["AC-G", "AC-G"]
    var again = Graph.from_msa(names, rows).msa()
    assert_equal(again[0], rows[0])


def test_from_msa_then_msa_keeps_unlinked_columns_in_place() raises:
    """Claim 2, without an all-gap column: a column no row links to the one before it (G of --G, after AC-) is
    ready at the start too and moves ahead of C: AC-/--G comes back A-C/-G-, an MSA with the same columns in
    another order."""
    var names: List[String] = ["a", "b"]
    var rows: List[String] = ["AC-", "--G"]
    var again = Graph.from_msa(names, rows).msa()
    assert_equal(again[0], rows[0])
    assert_equal(again[1], rows[1])


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
