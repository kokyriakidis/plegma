"""Regression tests for the defects the stage review found in the kernel and the graph (docs/refactor.md): each
failed before its fix."""

from std.testing import TestSuite, assert_equal, assert_true

from plegma.cigar import pairing_from_cigar
from plegma.graph import Graph
from plegma.kernel import GLOBAL, PREFIX, Scoring, Workspace, align_between, align_to_graph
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


def test_prefix_empty_query_and_direct_edge() raises:
    var graph = Graph()
    var ref_seq = _bytes("ACGTACGT")
    _ = graph.add("r", Span(ref_seq))
    var topo = Topology()
    var topo_in = List[Int32]()
    var topo_ready = List[Int]()
    topo.compute(graph, topo_in, topo_ready)

    var empty_got = align_to_graph(graph, topo, Span(List[UInt8]()), Scoring(), PREFIX)
    assert_equal(empty_got.score, 0)
    assert_equal(len(empty_got.nodes), 0)

    # Branching graph with direct edge 0 -> 2 and a mismatching detour node 1 ('C') between node 0 and node 2.
    var branch = Graph()
    var p0 = _bytes("AC")
    var p1 = _bytes("AGC")
    _ = branch.add("p0", Span(p0))
    var branch_topo = Topology()
    branch_topo.compute(branch, topo_in, topo_ready)
    var g_al = align_to_graph(branch, branch_topo, Span(p1), Scoring(), GLOBAL)
    _ = branch.fuse_nodes("p1", Span(p1), g_al.nodes)
    branch_topo.compute(branch, topo_in, topo_ready)
    var g_node = -1
    var c_node = -1
    var a_node = -1
    for i in range(len(branch)):
        if branch.bases[i] == UInt8(ord("G")):
            g_node = i
        elif branch.bases[i] == UInt8(ord("C")):
            c_node = i
        elif branch.bases[i] == UInt8(ord("A")):
            a_node = i
    var row_of = List[Int](length=len(branch), fill=-1)
    var ws = Workspace()
    var sub_nodes: List[Int] = [g_node]
    # Direct edge a_node -> c_node exists; query "T" mismatches G (-4), so direct edge scores 0 (unaligned -1).
    var direct_got = ws.align(
        branch, branch_topo, sub_nodes, a_node, c_node, Span(_bytes("T")), Scoring(), row_of, PREFIX
    )
    assert_equal(direct_got.score, 0)
    assert_equal(direct_got.nodes, [-1])


def test_prefix_rebased_16bit_matches_32bit_under_high_match_score() raises:
    # Wide-enough band with high match_score and mismatches so `value - letters_on` / `span + V` would wrap Int16
    # without `_rebased_span_fits(scoring, span + V)` and PREFIX `value - letters_on` underflow clamping.
    var seq = List[UInt8](length=300, fill=UInt8(ord("A")))
    var graph = Graph()
    _ = graph.add("r", Span(seq))
    var topo = Topology()
    var topo_in = List[Int32]()
    var topo_ready = List[Int]()
    topo.compute(graph, topo_in, topo_ready)
    var query = List[UInt8](length=300, fill=UInt8(ord("T")))
    var scoring = Scoring(match_score=110, mismatch=4, open1=4, extend1=2, open2=24, extend2=1)
    var ws = Workspace()
    var row_of = List[Int](length=len(graph), fill=-1)
    var got16 = ws.align(graph, topo, topo.order, -1, -2, Span(query), scoring, row_of, PREFIX, band_b=128, band_f=0.0)
    var got32 = ws._align[.int32](
        graph, topo, topo.order, -1, -2, Span(query), scoring, row_of, PREFIX, band_b=128, band_f=0.0
    )
    assert_equal(got16.score, got32.score)
    assert_equal(got16.nodes, got32.nodes)


def test_rebased_16bit_fallback_when_padded_span_exceeds_limit_and_prefix_underflow() raises:
    # 1) With `match_score=195, extend1=195, band_b=72, m=300`, `span = 145` passes `_rebased_fits`,
    #    while SIMD-padded width (`span + V`) exceeds Int16 `index_peak` bounds without runtime check on `span + V`.
    # 2) In `PREFIX` stopping, `value - self.letters_on` can underflow Int16 below `NEG` and wrap positive.
    var seq = List[UInt8](length=150, fill=UInt8(ord("A")))
    seq.resize(300, UInt8(ord("C")))
    var graph = Graph()
    _ = graph.add("r", Span(seq))
    var topo = Topology()
    var topo_in = List[Int32]()
    var topo_ready = List[Int]()
    topo.compute(graph, topo_in, topo_ready)

    var query = List[UInt8](length=150, fill=UInt8(ord("A")))
    query.resize(300, UInt8(ord("T")))
    var scoring = Scoring(match_score=195, mismatch=4, open1=4, extend1=90, open2=0, extend2=0)
    var ws = Workspace()
    var row_of = List[Int](length=len(graph), fill=-1)
    var got = ws.align(graph, topo, topo.order, -1, -2, Span(query), scoring, row_of, PREFIX, band_b=72, band_f=0.0)
    var direct16 = ws._align[.int16](
        graph, topo, topo.order, -1, -2, Span(query), scoring, row_of, PREFIX, band_b=72, band_f=0.0, rebase=True
    )
    assert_true(direct16.cells < 0, "expected 16-bit fallback when padded span exceeds _rebased_span_fits")
    var got32 = ws._align[.int32](
        graph, topo, topo.order, -1, -2, Span(query), scoring, row_of, PREFIX, band_b=72, band_f=0.0
    )
    assert_equal(got.score, got32.score)
    assert_equal(got.nodes, got32.nodes)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
