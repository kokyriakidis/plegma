"""The alignment kernel and the graph, each stage checked against an oracle written here or an external tool.

The stages: kernel, kernel_simd, topology, graph, cigar, alphabet, order, trace. The oracles:

- `_oracle`: a scalar, unbanded DP over the graph written from the `Scoring` docstring and each mode's docstring;
- `_rescored`: the best score an alignment placing the letters where a traceback put them can have;
- `_Bundle`, `_remaining_of`: the heaviest bundle and the heaviest remaining path by recursion over the graph,
  with edge weights counted from the paths, from the docstrings' weight and tie rules;
- abPOA 1.5.7's scores (`-b -1 -V 2`) and MSA consensus (`-i`), karan's `Ties.KSW2` alignments, the SAM CIGAR rules.
"""

from std.os import setenv
from std.testing import TestSuite, assert_equal, assert_false, assert_true

from karan import Aligner, Alignment, Costs, Mode, Ties

from plegma.alphabet import N_CODE, base_code, encode_base, encode_into, reverse_complement
from plegma.cigar import append_pairing_from_cigar, haplotype_at, pairing_from_cigar, query_at
from plegma.graph import Graph
from plegma.kernel import EXTENSION, GLOBAL, LOCAL, PREFIX, SINK, SOURCE, SUFFIX, Scoring, Workspace, align_to_graph
from plegma.order import guide_order
from plegma.topology import Topology
from plegma.trace import CLUSTERED, PHASED, PINS, POA, POLISH, REFERENCE, Trace


comptime _NEG = -(1 << 40)
"""A cell no alignment reaches, in the oracle's 64-bit scores."""


struct _Rng(Movable):
    var state: UInt64

    def __init__(out self, seed: Int):
        self.state = UInt64(seed) * 0x9E3779B97F4A7C15 + 0x1234567

    def next(mut self) -> UInt64:
        self.state ^= self.state >> 12
        self.state ^= self.state << 25
        self.state ^= self.state >> 27
        return self.state * 0x2545F4914F6CDD1D

    def below(mut self, n: Int) -> Int:
        return Int((self.next() >> 20) % UInt64(n))


def _base(code: Int) -> UInt8:
    return "ACGT".as_bytes()[code]


def _letters(mut rng: _Rng, n: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=n)
    for _ in range(n):
        out.append(_base(rng.below(4)))
    return out^


def _bytes(text: StringSpan) -> List[UInt8]:
    return List[UInt8](text.as_bytes())


def _mutated(mut rng: _Rng, src: List[UInt8], percent: Int) -> List[UInt8]:
    """`src` with about `percent`% of its letters substituted, deleted or followed by an inserted one."""
    var out = List[UInt8]()
    for c in src:
        if rng.below(100) < percent:
            var kind = rng.below(3)
            if kind == 0:
                out.append(_base(rng.below(4)))
            elif kind == 2:
                out.append(c)
                out.append(_base(rng.below(4)))
            continue
        out.append(c)
    return out^


def _joined(var a: List[UInt8], b: List[UInt8]) -> List[UInt8]:
    a.extend(b.copy())
    return a^


def _slice(src: List[UInt8], start: Int, end: Int) -> List[UInt8]:
    var out = List[UInt8]()
    for i in range(max(start, 0), min(end, len(src))):
        out.append(src[i])
    return out^


def _spelled(graph: Graph, path: Int) -> List[UInt8]:
    var out = List[UInt8]()
    for node in graph.paths[path]:
        out.append(graph.bases[Int(node)])
    return out^


def _random_graph(mut rng: _Rng, length: Int, reads: Int) raises -> Graph:
    """A path of `length` random letters and `reads` mutated copies fused along their alignments: some with letters
    of their own before and after (new sources and sinks), some fused along a local alignment, one a long deletion."""
    var base = _letters(rng, length)
    var graph = Graph()
    _ = graph.add("s0", Span(base))
    for k in range(1, reads + 1):
        var read = _mutated(rng, base, 15)
        var how = rng.below(5)
        if how == 1:
            read = _joined(_letters(rng, 1 + rng.below(4)), read)
            read = _joined(read^, _letters(rng, 1 + rng.below(4)))
        elif how == 2 and len(read) > 8:
            var cut = 2 + rng.below(len(read) - 6)
            read = _joined(_slice(read, 0, cut), _slice(read, cut + 2 + rng.below(6), len(read)))
        var topology = Topology(graph)
        var mode = LOCAL if how == 3 else GLOBAL
        var found = align_to_graph(graph, topology, Span(read), Scoring(), mode, -1)
        _ = graph.fuse_nodes(String(t"s{k}"), Span(read), found.nodes)
    return graph^


def _query(mut rng: _Rng, graph: Graph, kind: Int) -> List[UInt8]:
    """A query for `graph`: a mutated path (0), a path's head and letters of its own (1), letters of its own and a
    path's tail (2), a path's middle between letters of its own (3), unrelated letters (4), a path with a long gap
    (5)."""
    var path = _spelled(graph, rng.below(len(graph.paths)))
    var n = len(path)
    if kind == 1:
        return _joined(_mutated(rng, _slice(path, 0, n // 2 + rng.below(n // 2 + 1)), 8), _letters(rng, rng.below(6)))
    if kind == 2:
        return _joined(_letters(rng, rng.below(6)), _mutated(rng, _slice(path, rng.below(n // 2 + 1), n), 8))
    if kind == 3:
        var a = rng.below(n // 3 + 1)
        var middle = _mutated(rng, _slice(path, a, a + n // 3 + rng.below(n // 3 + 1)), 8)
        return _joined(_joined(_letters(rng, rng.below(5)), middle), _letters(rng, rng.below(5)))
    if kind == 4:
        return _letters(rng, 1 + rng.below(30))
    var read = _mutated(rng, path, 10)
    if kind == 5 and len(read) > 10:
        var cut = 1 + rng.below(len(read) // 2)
        if rng.below(2) == 0:
            return _joined(_slice(read, 0, cut), _slice(read, cut + 5 + rng.below(20), len(read)))
        return _joined(_joined(_slice(read, 0, cut), _letters(rng, 5 + rng.below(20))), _slice(read, cut, len(read)))
    return read^


def _scorings() -> List[Scoring]:
    """Convex (abPOA's default, and one whose second piece wins from 4 letters on), affine, linear."""
    return [
        Scoring(),
        Scoring(2, 4, 4, 2, 10, 1),
        Scoring(1, 3, 5, 2, 9, 1),
        Scoring(2, 4, 4, 2, 0, 0),
        Scoring(2, 4, 0, 2, 0, 0),
    ]


def _gap(s: Scoring, k: Int) -> Int:
    """From the `Scoring` docstring: `open1 + extend1 k` and `open2 + extend2 k`, the less (convex); the first alone
    when `open2` is 0 (affine); `extend1 k` when `open1` is 0 (linear)."""
    if k == 0:
        return 0
    var first = Int(s.open1) + Int(s.extend1) * k
    if s.open1 == 0 or s.open2 == 0:
        return first
    return min(first, Int(s.open2) + Int(s.extend2) * k)


def _letter_score(s: Scoring, node: UInt8, letter: UInt8) -> Int:
    """`match` for the same one of A, C, G, T (either case), `-mismatch` otherwise (N matches nothing)."""
    var a = node | 0x20
    var b = letter | 0x20
    var acgt = a == 0x61 or a == 0x63 or a == 0x67 or a == 0x74
    return Int(s.match_score) if acgt and a == b else -Int(s.mismatch)


def _topological(graph: Graph) raises -> List[Int]:
    """The nodes in an order where every edge points forward (Kahn's); raises on a cycle."""
    var n = len(graph)
    var incoming = List[Int](length=n, fill=0)
    for v in range(n):
        incoming[v] = len(graph.predecessors(v))
    var out = List[Int]()
    for v in range(n):
        if incoming[v] == 0:
            out.append(v)
    var at = 0
    while at < len(out):
        var v = out[at]
        at += 1
        for s in graph.successors(v):
            incoming[s] -= 1
            if incoming[s] == 0:
                out.append(s)
    if len(out) != n:
        raise Error("a cycle")
    return out^


def _hops(graph: Graph, start: Int) -> List[Int]:
    """The fewest edges from `start` to each node (-1: not reached)."""
    var hops = List[Int](length=len(graph), fill=-1)
    hops[start] = 0
    var queue: List[Int] = [start]
    var at = 0
    while at < len(queue):
        var node = queue[at]
        at += 1
        for next in graph.successors(node):
            if hops[next] < 0:
                hops[next] = hops[node] + 1
                queue.append(next)
    return hops^


def _oracle(graph: Graph, query: Span[UInt8, _], s: Scoring, mode: Int, placing: Bool = True) raises -> Int:
    """`_oracle_between` over the whole graph."""
    return _oracle_between(graph, List[Bool](length=len(graph), fill=True), SOURCE, SINK, query, s, mode, placing)


def _oracle_between(
    graph: Graph,
    inside: List[Bool],
    left: Int,
    right: Int,
    query: Span[UInt8, _],
    s: Scoring,
    mode: Int,
    placing: Bool = True,
) raises -> Int:
    """The best score of `query` against the nodes `inside` (those strictly between node `left` and node `right`,
    `SOURCE` and `SINK` for the graph's ends) in `mode`, by a plain DP over a virtual start row (`left`) and one row
    per node, each cell the best of a match or mismatch from a predecessor's cell diagonally before, a deletion run
    of either gap piece through the predecessors (this node skipped), an insertion run in this row (the letter
    skipped). A node with no predecessor inside (nor `left`) follows the start row. The start row: each letter there
    inserted (-gap(j)); free (0) for LOCAL and SUFFIX. LOCAL floors every cell at 0; SUFFIX may start at any node
    with no letter used (a cell (node, 0) at least 0). An end is a node with an edge to `right`, or for `SINK` one
    with no successor inside; with no node inside, or an edge from `left` to `right`, the start row itself (all
    letters inserted). GLOBAL and SUFFIX end with the last letter at an end; LOCAL at any cell (at least the empty
    0); EXTENSION at any node's cell; PREFIX with the last letter at any node or on the start row, or at any cell of
    an end (the letters after it free; the start row is one when `left` has an edge to `right`); PREFIX and EXTENSION
    on no node score 0. Without `placing`, no letter on a node: the best
    alignment of gaps alone."""
    var n = len(graph)
    var m = len(query)
    var width = m + 1
    var pieces = 2 if s.open1 > 0 and s.open2 > 0 else 1
    var opens: List[Int] = [Int(s.open1), Int(s.open2)]
    var extends: List[Int] = [Int(s.extend1), Int(s.extend2)]
    var free_row = mode == LOCAL or mode == SUFFIX
    var h = List[Int](length=(n + 1) * width, fill=_NEG)
    var d = List[Int](length=2 * (n + 1) * width, fill=_NEG)
    var inserted: List[Int] = [_NEG, _NEG]
    h[0] = 0
    for j in range(1, width):
        var best = _NEG
        for p in range(pieces):
            inserted[p] = max(h[j - 1] - opens[p] - extends[p], inserted[p] - extends[p])
            best = max(best, inserted[p])
        h[j] = 0 if free_row else best
    var count = 0
    for v in _topological(graph):
        if not inside[v]:
            continue
        count += 1
        var row = v + 1
        var rows = List[Int]()
        for p in graph.predecessors(v):
            if p == left:
                rows.append(0)
            elif inside[p]:
                rows.append(p + 1)
        if len(rows) == 0:
            rows.append(0)
        inserted[0] = _NEG
        inserted[1] = _NEG
        for j in range(width):
            var best = _NEG
            for p in range(pieces):
                var deleted = _NEG
                for r in rows:
                    deleted = max(
                        deleted,
                        max(h[r * width + j] - opens[p] - extends[p], d[(p * (n + 1) + r) * width + j] - extends[p]),
                    )
                d[(p * (n + 1) + row) * width + j] = deleted
                best = max(best, deleted)
            if j > 0:
                var letter = _letter_score(s, graph.bases[v], query[j - 1])
                for r in rows:
                    if placing:
                        best = max(best, h[r * width + j - 1] + letter)
                for p in range(pieces):
                    inserted[p] = max(h[row * width + j - 1] - opens[p] - extends[p], inserted[p] - extends[p])
                    best = max(best, inserted[p])
            if mode == LOCAL or (mode == SUFFIX and j == 0):
                best = max(best, 0)
            h[row * width + j] = best
    var best = _NEG
    if mode == LOCAL:
        best = 0
        for x in h:
            best = max(best, x)
        return best
    if count == 0 and (mode == PREFIX or mode == EXTENSION):
        return 0
    var direct = count == 0 or (left >= 0 and right >= 0 and graph.edge(left, right) >= 0)
    if direct and (mode == GLOBAL or mode == SUFFIX):
        best = h[m]
    if mode == PREFIX:
        # The start row is a place to end too: every letter inserted there, or, reaching `right` directly, any cell.
        best = max(best, h[m])
        if direct:
            for j in range(width):
                best = max(best, h[j])
    for v in range(n):
        if not inside[v]:
            continue
        var row = v + 1
        var end = False
        for x in graph.successors(v):
            end = end or x == right
        if right == SINK:
            end = True
            for x in graph.successors(v):
                end = end and not inside[x]
        if mode == EXTENSION or (mode == PREFIX and end):
            for j in range(width):
                best = max(best, h[row * width + j])
        elif mode == PREFIX or end:
            best = max(best, h[row * width + m])
    return best


def _rescored(graph: Graph, query: Span[UInt8, _], nodes: List[Int], s: Scoring, mode: Int) raises -> Int:
    """The best score an alignment in `mode` that puts letter `j` on node `nodes[j]` (-1: on none) can have, from the
    scoring alone: matches and mismatches; between two placed letters an insertion run of the letters between and
    a deletion run of the fewest nodes between; before the first and after the last what the mode makes free (see
    `_oracle`); placing none, the best alignment of gaps alone."""
    var m = len(query)
    var score = 0
    var first_j = -1
    var last_j = -1
    var last = -1
    for j in range(m):
        var v = nodes[j]
        if v < 0:
            continue
        if last >= 0:
            var hops = _hops(graph, last)[v]
            assert_true(hops >= 1, "two placed letters not along a path")
            score -= _gap(s, hops - 1) + _gap(s, j - last_j - 1)
        else:
            first_j = j
        score += _letter_score(s, graph.bases[v], query[j])
        last = v
        last_j = j
    if last < 0:
        return _oracle(graph, query, s, mode, placing=False)
    var from_source = Int.max
    var first = nodes[first_j]
    for u in range(len(graph)):
        if len(graph.predecessors(u)) == 0:
            var hops = _hops(graph, u)[first]
            if hops >= 0:
                from_source = min(from_source, hops)
    var to_sink = Int.max
    var after = _hops(graph, last)
    for u in range(len(graph)):
        if len(graph.successors(u)) == 0 and after[u] >= 0:
            to_sink = min(to_sink, after[u])
    if mode == GLOBAL or mode == PREFIX or mode == EXTENSION:
        score -= _gap(s, first_j) + _gap(s, from_source)
    elif mode == SUFFIX and first_j > 0 and from_source > 0:
        score -= min(_gap(s, from_source), _gap(s, first_j))
    var trailing = m - 1 - last_j
    if mode == GLOBAL or mode == SUFFIX:
        score -= _gap(s, trailing) + _gap(s, to_sink)
    elif mode == PREFIX:
        score -= min(_gap(s, trailing), _gap(s, to_sink))
    return score


def _modes() -> List[Int]:
    return [GLOBAL, LOCAL, EXTENSION, PREFIX, SUFFIX]


def _all_unset(row_of: List[Int]) -> Bool:
    for x in row_of:
        if x != -1:
            return False
    return True


def test_kernel_scores_equal_a_plain_graph_dp() raises:
    """Oracle: `_oracle`. `align_to_graph` unbanded, the 32-bit lanes directly, and one `Workspace` kept across every
    alignment of every graph, score what it does in every mode and gap model on random graphs of fused reads
    (several sources and sinks); GLOBAL, PREFIX and SUFFIX in a band never score above it, and in a band wider than
    the query score it exactly. `row_of` is left all -1, as `Workspace.align` promises."""
    var rng = _Rng(1)
    var scorings = _scorings()
    var shared = Workspace()
    for case_id in range(40):
        var graph = _random_graph(rng, 8 + rng.below(40), 1 + rng.below(5))
        var topology = Topology(graph)
        var row_of = List[Int](length=len(graph), fill=-1)
        for q in range(3):
            var query = _query(rng, graph, (case_id + q) % 6)
            for k in range(len(scorings)):
                var s = scorings[k]
                for mode in _modes():
                    var at_case = String(t"case {case_id} query {q} scoring {k} mode {mode}")
                    var want = _oracle(graph, Span(query), s, mode)
                    var got = align_to_graph(graph, topology, Span(query), s, mode, -1)
                    assert_equal(got.score, want, at_case)
                    var wide = Workspace()
                    var lanes32 = wide._align[DType.int32](
                        graph, topology, topology.order, SOURCE, SINK, Span(query), s, row_of, mode, -1, 0.0
                    )
                    assert_equal(lanes32.score, want, at_case)
                    assert_true(_all_unset(row_of), at_case)
                    var reused = shared.align(
                        graph, topology, topology.order, SOURCE, SINK, Span(query), s, row_of, mode, -1
                    )
                    assert_equal(reused.score, want, at_case)
                    assert_true(_all_unset(row_of), at_case)
                    if mode == GLOBAL or mode == PREFIX or mode == SUFFIX:
                        for band in [0, 1, 3]:
                            var banded = shared.align(
                                graph, topology, topology.order, SOURCE, SINK, Span(query), s, row_of, mode, band, 0.0
                            )
                            assert_true(banded.score <= want, at_case)
                            assert_true(_all_unset(row_of), at_case)
                        var broad = align_to_graph(
                            graph, topology, Span(query), s, mode, len(query) + len(graph) + 1, 0.0
                        )
                        assert_equal(broad.score, want, at_case)


def _between(graph: Graph, left: Int, right: Int) -> List[Bool]:
    """The nodes strictly between `left` and `right`: reached from `left` (any node for `SOURCE`) and reaching
    `right` (any for `SINK`)."""
    var n = len(graph)
    var after = List[Bool](length=n, fill=left < 0)
    if left >= 0:
        var hops = _hops(graph, left)
        for v in range(n):
            after[v] = hops[v] > 0
    var inside = List[Bool](length=n, fill=False)
    for v in range(n):
        if after[v] and v != right:
            inside[v] = right < 0 or _hops(graph, v)[right] > 0
    return inside^


def test_alignment_between_two_nodes_equals_the_plain_dp() raises:
    """Oracle: `_oracle_between`. `Workspace.align` over the nodes strictly between two nodes of the graph (or one
    node and an end), as the pinned windows call it: the score of the plain DP over those nodes, starting from
    `left` and, globally, reaching `right`, in every mode and gap model, unbanded; in a band never above it."""
    var rng = _Rng(12)
    var scorings = _scorings()
    var workspace = Workspace()
    for case_id in range(60):
        var graph = _random_graph(rng, 12 + rng.below(40), 1 + rng.below(5))
        var topology = Topology(graph)
        var row_of = List[Int](length=len(graph), fill=-1)
        ref path = graph.paths[rng.below(len(graph.paths))]
        var a = rng.below(len(path))
        var b = rng.below(len(path))
        var left = Int(path[min(a, b)]) if case_id % 3 != 1 else SOURCE
        var right = Int(path[max(a, b)]) if case_id % 3 != 2 else SINK
        if left == right:
            continue
        var inside = _between(graph, left, right)
        var nodes = List[Int]()
        for v in topology.order:
            if inside[v]:
                nodes.append(v)
        var letters = List[UInt8]()
        for v in nodes:
            if rng.below(2) == 0:
                letters.append(graph.bases[v])
        var query = _mutated(rng, letters, 10)
        for k in range(len(scorings)):
            var s = scorings[k]
            for mode in _modes():
                var at_case = String(t"case {case_id} left {left} right {right} scoring {k} mode {mode}")
                var want = _oracle_between(graph, inside, left, right, Span(query), s, mode)
                var got = workspace.align(graph, topology, nodes, left, right, Span(query), s, row_of, mode, -1)
                assert_equal(got.score, want, at_case)
                assert_true(_all_unset(row_of), at_case)
                var banded = workspace.align(graph, topology, nodes, left, right, Span(query), s, row_of, mode, 2, 0.0)
                assert_true(banded.score <= want, at_case)


def test_long_alignments_in_rebased_16_bit_lanes() raises:
    """Oracle: `_oracle` and `_rescored`. Reads of some 2,500 letters whose scores pass 16 bits (a match 12), aligned
    in abPOA's band: the rows kept on bases of their own (16-bit lanes) score no more than the plain DP, the same
    as 32-bit lanes in that band, and the traceback spells at least that score; with the band off the DP's own
    score."""
    var rng = _Rng(13)
    var s = Scoring(12, 4, 4, 2, 24, 1)
    for case_id in range(3):
        var graph = _random_graph(rng, 2200 + rng.below(400), 3)
        var topology = Topology(graph)
        var query = _mutated(rng, _spelled(graph, case_id % len(graph.paths)), 8)
        for mode in [GLOBAL, PREFIX, SUFFIX]:
            var at_case = String(t"case {case_id} mode {mode}")
            var want = _oracle(graph, Span(query), s, mode)
            var row_of = List[Int](length=len(graph), fill=-1)
            var narrow = Workspace()
            var got = narrow.align(graph, topology, topology.order, SOURCE, SINK, Span(query), s, row_of, mode)
            var wide = Workspace()
            var lanes32 = wide._align[DType.int32](
                graph, topology, topology.order, SOURCE, SINK, Span(query), s, row_of, mode, 10, 0.01
            )
            assert_true(got.score <= want, at_case)
            assert_equal(got.score, lanes32.score, at_case)
            assert_true(_rescored(graph, Span(query), got.nodes, s, mode) >= got.score, at_case)
            assert_equal(align_to_graph(graph, topology, Span(query), s, mode, -1).score, want, at_case)


def test_kernel_edge_cases_equal_the_plain_dp() raises:
    """Oracle: `_oracle`. An empty query, a one-letter query, an empty graph, a one-node graph, in every mode and gap
    model: the kernel scores what the plain DP does."""
    var queries: List[String] = ["", "A", "T", "ACGTAC", "TTTTTTTTTT"]
    for g in range(3):
        var graph = _small_graph(g)
        var topology = Topology(graph)
        for query in queries:
            for s in _scorings():
                for mode in _modes():
                    var at_case = String(t"graph {g} query '{query}' mode {mode}")
                    var want = _oracle(graph, query.as_bytes(), s, mode)
                    assert_equal(align_to_graph(graph, topology, query.as_bytes(), s, mode, -1).score, want, at_case)


def _small_graph(which: Int) -> Graph:
    """The empty graph, one node, or ACGTAC with a C beside its G."""
    var graph = Graph()
    if which == 1:
        _ = graph.add("a", "A".as_bytes())
    elif which == 2:
        _ = graph.add("a", "ACGTAC".as_bytes())
        var aligned: List[Int] = [0, 1, -1, 3, 4, 5]
        _ = graph.fuse_nodes("b", "ACCTAC".as_bytes(), aligned)
    return graph^


def test_traceback_scores_its_alignment_in_every_mode() raises:
    """Oracle: `_rescored`. Unbanded, the alignment the traceback gives (each letter's node, or none placed) scores
    exactly the DP's score in every mode and gap model; in a narrow band it scores at least what the DP claims."""
    var rng = _Rng(2)
    var scorings = _scorings()
    for case_id in range(30):
        var graph = _random_graph(rng, 10 + rng.below(30), 1 + rng.below(4))
        var topology = Topology(graph)
        var query = _query(rng, graph, case_id % 6)
        for k in range(len(scorings)):
            var s = scorings[k]
            for mode in _modes():
                var at_case = String(t"case {case_id} scoring {k} mode {mode}")
                for band in [-1, 2]:
                    var found = align_to_graph(graph, topology, Span(query), s, mode, band, 0.0)
                    var again = _rescored(graph, Span(query), found.nodes, s, mode)
                    if band < 0:
                        assert_equal(again, found.score, at_case)
                    else:
                        assert_true(again >= found.score, at_case)


@fieldwise_init
struct _AbpoaPair(Copyable, Movable):
    var a: String
    var b: String
    var scores: List[Int]


@fieldwise_init
struct _AbpoaMsa(Copyable, Movable):
    var rows: List[String]
    var consensus: String


def test_scores_equal_abpoa() raises:
    """External: abPOA 1.5.7's `best_score` (unbanded, `-b -1`) for random pairs, the first sequence the graph, in
    global, local and extension modes under four gap models; plegma and `_oracle` both give it."""
    var scorings: List[Scoring] = [
        Scoring(2, 4, 4, 2, 24, 1),
        Scoring(2, 4, 4, 2, 10, 1),
        Scoring(2, 4, 4, 2, 0, 0),
        Scoring(2, 4, 0, 2, 0, 0),
    ]
    for pair in _abpoa_pairs():
        var graph = Graph()
        _ = graph.add("a", pair.a.as_bytes())
        var topology = Topology(graph)
        var k = 0
        for s in scorings:
            for mode in [GLOBAL, LOCAL, EXTENSION]:
                var at_case = String(t"{pair.a} {pair.b} value {k}")
                assert_equal(
                    align_to_graph(graph, topology, pair.b.as_bytes(), s, mode, -1).score, pair.scores[k], at_case
                )
                assert_equal(_oracle(graph, pair.b.as_bytes(), s, mode), pair.scores[k], at_case)
                k += 1


def test_extension_takes_abpoas_best_cell_not_the_empty_extension() raises:
    """External: abPOA 1.5.7 `-m 2` on graph AAAA and query TTTT gives `best_score -4` and the MSA AAAA---/T---TTT:
    the first T on the first A, the rest inserted. plegma's EXTENSION does the same: the empty extension (score 0) is
    not offered when the graph has nodes, as in abPOA. `-m 1` puts no letter on the graph (score 0)."""
    var graph = Graph()
    _ = graph.add("a", "AAAA".as_bytes())
    var topology = Topology(graph)
    var found = align_to_graph(graph, topology, "TTTT".as_bytes(), Scoring(), EXTENSION)
    assert_equal(found.score, -4)
    var want: List[Int] = [0, -1, -1, -1]
    assert_equal(found.nodes, want)
    var local = align_to_graph(graph, topology, "TTTT".as_bytes(), Scoring(), LOCAL)
    assert_equal(local.score, 0)
    var none: List[Int] = [-1, -1, -1, -1]
    assert_equal(local.nodes, none)


def test_n_matches_nothing() raises:
    """Oracle: `_letter_score`, where N matches nothing, as the kernel's profile holds it.

    Graph ACGTNACGT: queries ACGTNACGT and ACGTAACGT both score eight matches less a mismatch, 12. (abPOA 1.5.7
    scores N against anything 0, so 16 for both: plegma differs from it here.)"""
    var graph = Graph()
    _ = graph.add("a", "ACGTNACGT".as_bytes())
    var topology = Topology(graph)
    for query in ["ACGTNACGT", "ACGTAACGT"]:
        assert_equal(align_to_graph(graph, topology, query.as_bytes(), Scoring(), GLOBAL, -1).score, 12)
        assert_equal(_oracle(graph, query.as_bytes(), Scoring(), GLOBAL), 12)


def test_single_path_alignment_takes_karans_ksw2_ties() raises:
    """External: karan's exact pairwise alignment under the same scoring (as costs: a mismatch X + M, a gap letter E +
    M / 2, which orders alignments of two given sequences as the scores do) with `Ties.KSW2`, the tie rule
    `align_to_graph`'s docstring names. On a one-path graph each query letter lands on the reference letter karan's
    CIGAR pairs it with, on repetitive sequences where ties abound; also with an N side branch beside every inner
    node (`_with_side_branches`), so the rows take the kernel's path for several predecessors."""
    var rng = _Rng(3)
    var aligner = Aligner()
    var scorings: List[Scoring] = [Scoring(), Scoring(2, 4, 4, 2, 10, 1), Scoring(2, 4, 4, 2, 0, 0)]
    for case_id in range(60):
        var a = List[UInt8]()
        var unit = _letters(rng, 1 + rng.below(4))
        for _ in range(4 + rng.below(12)):
            a.extend(unit.copy())
        a = _mutated(rng, a, 5)
        var b = _query(rng, _one_path(a), case_id % 6)
        for s in scorings:
            var graph = _one_path(a)
            var topology = Topology(graph)
            var found = align_to_graph(graph, topology, Span(b), s, GLOBAL, -1)
            var half = Int(s.match_score) // 2
            var costs: Costs
            if s.open2 > 0:
                costs = Costs.two_piece(
                    Int(s.mismatch) + Int(s.match_score),
                    Int(s.open1),
                    Int(s.extend1) + half,
                    Int(s.open2),
                    Int(s.extend2) + half,
                )
            else:
                costs = Costs.affine(Int(s.mismatch) + Int(s.match_score), Int(s.open1), Int(s.extend1) + half)
            var pairwise = aligner.align(Span(a), Span(b), costs, Mode.GLOBAL, ties=Ties.KSW2)
            var pairing = pairing_from_cigar(pairwise.cigar, len(b))
            var sided = _with_side_branches(a)
            var through = align_to_graph(sided, Topology(sided), Span(b), s, GLOBAL, -1)
            assert_equal(through.score, found.score)
            for j in range(len(b)):
                var want = Int(graph.paths[0][pairing[j]]) if pairing[j] >= 0 else -1
                assert_equal(found.nodes[j], want, String(t"case {case_id} letter {j}"))
                assert_equal(through.nodes[j], want, String(t"case {case_id} letter {j}, side branches"))


def _with_side_branches(letters: List[UInt8]) -> Graph:
    """`letters` as a path (nodes 0 ..< n), and beside each inner node an N joining its neighbours, from two reads
    with N at every other inner place: every inner row has two predecessors, the path's edge the earlier of equal
    weight, and no path through an N scores more than the path's own letter."""
    var graph = _one_path(letters)
    for parity in range(2):
        var read = letters.copy()
        var aligned = List[Int]()
        for i in range(len(letters)):
            aligned.append(i)
            if i > 0 and i + 1 < len(letters) and i % 2 == parity:
                read[i] = UInt8(ord("N"))
        _ = graph.fuse_nodes(String(t"n{parity}"), Span(read), aligned)
    return graph^


def test_equal_moves_take_the_heavier_predecessor() raises:
    """Oracle: `align_to_graph`'s docstring, "of equal predecessors the one whose edge most sequences took". A bubble
    A-[C|G]-T with one branch taken by three reads and the other by one: query ATT mismatches either branch alike,
    and its middle T lands on the heavier branch's node, whichever branch that is."""
    for heavy in range(2):
        var graph = Graph()
        _ = graph.add("c", "ACT".as_bytes())
        var aligned: List[Int] = [0, 1, 2]
        _ = graph.fuse_nodes("g", "AGT".as_bytes(), aligned)
        for k in range(2):
            _ = graph.add_twin_path(String(t"x{k}"), heavy)
        var branch = Int(graph.paths[heavy][1])
        var topology = Topology(graph)
        for band in [-1, 10]:
            var found = align_to_graph(graph, topology, "ATT".as_bytes(), Scoring(), GLOBAL, band)
            assert_equal(found.score, 0)
            assert_equal(found.nodes[1], branch, String(t"heavy branch {heavy}"))


def _one_path(letters: List[UInt8]) -> Graph:
    var graph = Graph()
    _ = graph.add("a", Span(letters))
    return graph^


# ---------------------------------------------------------------------------------------------------------------
# The graph.


def _edge_counts(graph: Graph, members: List[Int]) -> Dict[Int, Int]:
    """How many times the paths `members` step from node u to node v, keyed u * nodes + v."""
    var counts = Dict[Int, Int]()
    var n = len(graph)
    for p in members:
        ref path = graph.paths[p]
        for k in range(len(path) - 1):
            var key = Int(path[k]) * n + Int(path[k + 1])
            counts[key] = counts.get(key, 0) + 1
    return counts^


def _everyone(graph: Graph) -> List[Int]:
    var out = List[Int]()
    for p in range(len(graph.paths)):
        out.append(p)
    return out^


def _ungapped(row: String) -> List[UInt8]:
    var out = List[UInt8]()
    for c in row.as_bytes():
        if c != UInt8(ord("-")):
            out.append(c)
    return out^


def _check_graph(graph: Graph, reads: List[List[UInt8]]) raises:
    """Every structural rule the graph keeps, checked from the paths alone: acyclic (`_topological`, and the
    library's own orders agree with every edge), the columns too (`column_order` follows every edge), each path's
    letters its sequence and its steps edges, each edge weighing the paths that take it and its degrees counted,
    a column holding one node per letter, and every MSA row spelling its sequence."""
    var n = len(graph)
    _ = _topological(graph)
    var rank = graph.node_order()
    var place = graph.column_order()
    var counts = _edge_counts(graph, _everyone(graph))
    var edges = 0
    for u in range(n):
        var successors = graph.successors(u)
        assert_equal(len(successors), Int(graph.out_degree[u]))
        assert_equal(len(graph.predecessors(u)), Int(graph.in_degree[u]))
        for v in successors:
            edges += 1
            assert_true(rank[u] < rank[v])
            assert_true(place[Int(graph.columns[u])] < place[Int(graph.columns[v])])
            var e = graph.edge(u, v)
            assert_equal(Int(graph.edge_weight[e]), counts.get(u * n + v, 0))
    assert_equal(edges, len(counts))
    for c in range(graph.column_count()):
        var seen = List[Bool](length=256, fill=False)
        var m = Int(graph.column_first[c])
        while m >= 0:
            assert_equal(Int(graph.columns[m]), c)
            assert_false(seen[Int(graph.bases[m])], "two nodes of one letter in a column")
            seen[Int(graph.bases[m])] = True
            m = Int(graph.column_next[m])
    var rows = graph.msa()
    for p in range(len(reads)):
        assert_equal(_spelled(graph, p), reads[p])
        assert_equal(_ungapped(rows[p]), reads[p])
        assert_equal(rows[p].byte_length(), graph.column_count())


def test_fused_graph_keeps_its_invariants() raises:
    """Oracle: `_check_graph` after every read joins, reads fused along alignments in all five modes (as the
    anchored assembly fuses them) and identical reads added as twins (`add_twin_path`): the graph and its columns
    stay acyclic, the paths spell the reads, the weights count the paths."""
    var rng = _Rng(4)
    for case_id in range(25):
        var base = _letters(rng, 10 + rng.below(50))
        var graph = Graph()
        var reads = List[List[UInt8]]()
        _ = graph.add("s0", Span(base))
        reads.append(base.copy())
        for k in range(1, 8):
            var topology = Topology(graph)
            if rng.below(5) == 0:
                var twin = rng.below(len(reads))
                _ = graph.add_twin_path(String(t"s{k}"), twin)
                reads.append(reads[twin].copy())
            else:
                var read = _query(rng, graph, rng.below(6))
                var mode = _modes()[rng.below(5)]
                var found = align_to_graph(graph, topology, Span(read), Scoring(), mode, rng.below(3) * 5 - 1)
                _ = graph.fuse_nodes(String(t"s{k}"), Span(read), found.nodes)
                reads.append(read^)
            _check_graph(graph, reads)


def _random_msa(mut rng: _Rng, rows: Int, columns: Int) -> List[String]:
    var out = List[String]()
    var letters = List[UInt8]()
    for _ in range(columns):
        letters.append(_base(rng.below(4)))
    for _ in range(rows):
        var row = List[UInt8]()
        for c in range(columns):
            var r = rng.below(100)
            row.append(UInt8(ord("-")) if r < 25 else _base(rng.below(4)) if r < 35 else letters[c])
        out.append(String(unsafe_from_utf8=row))
    return out^


def _column(rows: List[String], c: Int) -> String:
    var out = List[UInt8]()
    for row in rows:
        out.append(row.as_bytes()[c])
    return String(unsafe_from_utf8=out)


def _names(count: Int) -> List[String]:
    var out = List[String]()
    for r in range(count):
        out.append(String(t"r{r}"))
    return out^


def test_from_msa_then_msa_keeps_every_column() raises:
    """Oracle: the MSA's own columns. `from_msa(rows).msa()` gives rows of the same width spelling the same
    sequences, whose columns are the input's columns (each one's letters by row) in an order every row reads left
    to right; and the very rows when consecutive columns always share a row with letters in both (the only order
    the rows allow)."""
    var rng = _Rng(5)
    for case_id in range(60):
        var rows = _random_msa(rng, 2 + rng.below(7), 3 + rng.below(25))
        var graph = Graph.from_msa(_names(len(rows)), rows)
        var again = graph.msa()
        var width = rows[0].byte_length()
        var chained = True
        var given = List[String]()
        for c in range(width):
            given.append(_column(rows, c))
            if c + 1 < width:
                var shared = False
                for row in rows:
                    shared = shared or (
                        row.as_bytes()[c] != UInt8(ord("-")) and row.as_bytes()[c + 1] != UInt8(ord("-"))
                    )
                chained = chained and shared
        assert_equal(len(again), len(rows))
        var used = List[Bool](length=width, fill=False)
        for c in range(width):
            assert_equal(again[0].byte_length(), width)
            var column = _column(again, c)
            var found = False
            for x in range(width):
                if not used[x] and given[x] == column:
                    used[x] = True
                    found = True
                    break
            assert_true(found, String(t"case {case_id}: column {c} is no input column"))
        for r in range(len(rows)):
            assert_equal(_ungapped(again[r]), _ungapped(rows[r]))
        if chained:
            for r in range(len(rows)):
                assert_equal(again[r], rows[r], String(t"case {case_id}"))


struct _Bundle(Movable):
    """The heaviest bundle by recursion over the graph (no topological order), from `heaviest_path`'s docstring:
    each node followed by its heaviest out-edge, or, walked `backward`, preceded by its heaviest in-edge; the end's
    virtual edge weighing the paths ending (starting) there; of equal weights the heavier rest, and of equal both
    the later edge (abPOA's `<=`). `bounded`: edges into nodes no end is reached from weigh 0."""

    var score: List[Int]
    var step: List[Int]
    var done: List[Bool]
    var reaches: List[Int]
    var bounded: Bool
    var backward: Bool

    def __init__(out self, n: Int, bounded: Bool, backward: Bool):
        self.score = List[Int](length=n, fill=0)
        self.step = List[Int](length=n, fill=-1)
        self.done = List[Bool](length=n, fill=False)
        self.reaches = List[Int](length=n, fill=-1)
        self.bounded = bounded
        self.backward = backward

    def reach(mut self, graph: Graph, last: List[Int], v: Int) -> Bool:
        if self.reaches[v] < 0:
            var yes = last[v] > 0
            for s in graph.successors(v):
                if self.reach(graph, last, s):
                    yes = True
            self.reaches[v] = 1 if yes else 0
        return self.reaches[v] == 1

    def rest(mut self, graph: Graph, last: List[Int], weight: Dict[Int, Int], v: Int) -> Int:
        if self.done[v]:
            return self.score[v]
        var n = len(graph)
        var best_weight = last[v] if last[v] > 0 else -1
        var best_score = 0
        var choice = -1
        var next_nodes = graph.predecessors(v) if self.backward else graph.successors(v)
        for x in next_nodes:
            var w = weight.get(x * n + v if self.backward else v * n + x, 0)
            if self.bounded and not self.reach(graph, last, x):
                w = 0
            if w <= 0:
                continue
            var rest = self.rest(graph, last, weight, x)
            if w > best_weight or (w == best_weight and rest >= best_score):
                best_weight = w
                best_score = rest
                choice = x
        self.step[v] = choice
        self.score[v] = max(best_weight, 0) + (self.score[choice] if choice >= 0 else 0)
        self.done[v] = True
        return self.score[v]


def _walk(step: List[Int], head: Int, backward: Bool) -> List[Int]:
    var out = List[Int]()
    var at = head
    while at >= 0:
        out.append(at)
        at = step[at]
    if backward:
        out.reverse()
    return out^


def _check_bundle(
    graph: Graph,
    path: List[Int],
    starts: List[Int],
    ends: List[Int],
    weight: Dict[Int, Int],
    bounded: Bool,
    backward: Bool,
    spread: Int,
) raises:
    """`path` is the oracle's bundle: it heads (tails, `backward`) at one of the nodes the rule allows (most votes,
    then the heavier walk; with `spread`, the median vote of the best run of `spread` nodes) and follows the
    oracle's steps."""
    var n = len(graph)
    var bundle = _Bundle(n, bounded, backward)
    var last = starts.copy() if backward else ends.copy()
    var votes = ends.copy() if backward else starts.copy()
    for v in range(n):
        _ = bundle.rest(graph, last, weight, v)
    var allowed = List[Bool](length=n, fill=False)
    var any = False
    if spread > 0:
        var best_total = -1
        var best_score = -1
        var totals = List[Int](length=n, fill=-1)
        for v in range(n):
            if votes[v] == 0:
                continue
            var total = 0
            var at = v
            var k = 0
            while at >= 0 and k < spread:
                total += votes[at]
                at = bundle.step[at]
                k += 1
            totals[v] = total
            if total > best_total or (total == best_total and bundle.score[v] > best_score):
                best_total = total
                best_score = bundle.score[v]
        for v in range(n):
            if totals[v] == best_total and bundle.score[v] == best_score:
                var seen = 0
                var at = v
                while at >= 0:
                    seen += votes[at]
                    if 2 * seen >= best_total:
                        allowed[at] = True
                        any = True
                        break
                    at = bundle.step[at]
    else:
        var best_votes = 0
        var best_score = -1
        for v in range(n):
            if votes[v] > best_votes or (votes[v] == best_votes and votes[v] > 0 and bundle.score[v] > best_score):
                best_votes = votes[v]
                best_score = bundle.score[v]
        for v in range(n):
            if votes[v] > 0 and votes[v] == best_votes and bundle.score[v] == best_score:
                allowed[v] = True
                any = True
    if not any:
        assert_equal(len(path), 0)
        return
    assert_true(len(path) > 0)
    var head = path[len(path) - 1] if backward else path[0]
    assert_true(allowed[head], "the bundle heads at a node the rule does not pick")
    assert_equal(path, _walk(bundle.step, head, backward))


def _ends_of(graph: Graph, members: List[Int]) -> Tuple[List[Int], List[Int]]:
    var starts = List[Int](length=len(graph), fill=0)
    var ends = List[Int](length=len(graph), fill=0)
    for p in members:
        ref path = graph.paths[p]
        if len(path) > 0:
            starts[Int(path[0])] += 1
            ends[Int(path[len(path) - 1])] += 1
    return (starts^, ends^)


def _bundle_graph(mut rng: _Rng) raises -> Graph:
    """Reads with many ends and ties: short random paths fused in every mode, and twins."""
    var graph = _random_graph(rng, 6 + rng.below(20), 2 + rng.below(6))
    for k in range(rng.below(4)):
        var topology = Topology(graph)
        var read = _query(rng, graph, 1 + rng.below(3))
        var mode = _modes()[rng.below(5)]
        var found = align_to_graph(graph, topology, Span(read), Scoring(), mode, -1)
        _ = graph.fuse_nodes(String(t"x{k}"), Span(read), found.nodes)
        if rng.below(3) == 0:
            _ = graph.add_twin_path(String(t"t{k}"), len(graph.paths) - 1)
    return graph^


def test_heaviest_paths_follow_the_brute_force_bundle() raises:
    """Oracle: `_Bundle`/`_check_bundle` with weights counted from the paths. `heaviest_path` (every path),
    `heaviest_path` over random members (with and without `spread`), `heaviest_path_backward` (with and without
    `spread`) and `heaviest_path_spanning` (bounded or not, weights times paths + 1 plus the spanning paths', ends
    weighing paths + 1 each) all give the brute-force bundle; `heaviest_path_into` the same as `heaviest_path`,
    its scratch reused across graphs of every size."""
    var rng = _Rng(6)
    var starts_scratch = List[Int]()
    var ends_scratch = List[Int]()
    var score_scratch = List[Int]()
    var next_scratch = List[Int]()
    var out = List[Int]()
    for case_id in range(80):
        var graph = _bundle_graph(rng)
        var n = len(graph)
        var order = Topology(graph).order.copy()
        var everyone = _everyone(graph)
        var all_ends = _ends_of(graph, everyone)
        var all_weight = _edge_counts(graph, everyone)
        var path = graph.heaviest_path(order)
        _check_bundle(graph, path, all_ends[0], all_ends[1], all_weight, False, False, 0)
        graph.heaviest_path_into(order, starts_scratch, ends_scratch, score_scratch, next_scratch, out)
        assert_equal(out, path)
        assert_equal(graph.heaviest_path(order, everyone), path)
        var members = List[Int]()
        for p in range(len(graph.paths)):
            if rng.below(2) == 0:
                members.append(p)
        var member_ends = _ends_of(graph, members)
        var member_weight = _edge_counts(graph, members)
        for spread in [0, 3]:
            _check_bundle(
                graph,
                graph.heaviest_path(order, members, spread),
                member_ends[0],
                member_ends[1],
                member_weight,
                False,
                False,
                spread,
            )
            _check_bundle(
                graph,
                graph.heaviest_path_backward(order, members, spread),
                member_ends[0],
                member_ends[1],
                member_weight,
                False,
                True,
                spread,
            )
        var scale = len(graph.paths) + 1
        var spanning_weight = Dict[Int, Int]()
        for entry in all_weight.items():
            spanning_weight[entry.key] = entry.value * scale + member_weight.get(entry.key, 0)
        var spanning_ends = List[Int](length=n, fill=0)
        for v in range(n):
            spanning_ends[v] = member_ends[1][v] * (scale + 1)
        for bounded in [True, False]:
            _check_bundle(
                graph,
                graph.heaviest_path_spanning(order, members, bounded),
                member_ends[0],
                spanning_ends,
                spanning_weight,
                bounded,
                False,
                0,
            )


def test_heaviest_paths_agree_with_abpoas_consensus() raises:
    """External: abPOA 1.5.7's heaviest-bundle consensus of random MSAs (`abpoa -i msa.fa` with no new reads):
    `from_msa(rows).heaviest_path` spells it."""
    for msa in _abpoa_msas():
        var graph = Graph.from_msa(_names(len(msa.rows)), msa.rows)
        var path = graph.heaviest_path(Topology(graph).order)
        var letters = List[UInt8]()
        for node in path:
            letters.append(graph.bases[node])
        assert_equal(String(unsafe_from_utf8=letters), msa.consensus)


def _remaining_of(graph: Graph, allowed: List[Bool], v: Int, mut memo: List[Int]) -> Int:
    """The length of `v`'s remaining path along the heaviest out-edges into allowed nodes, ties to the longer, by
    recursion (`Topology`'s docstring)."""
    if memo[v] >= 0:
        return memo[v]
    var best_weight = -1
    var length = 0
    for s in graph.successors(v):
        if not allowed[s]:
            continue
        var w = Int(graph.edge_weight[graph.edge(v, s)])
        var rest = _remaining_of(graph, allowed, s, memo) + 1
        if w > best_weight or (w == best_weight and rest > length):
            best_weight = w
            length = rest
    memo[v] = length
    return length


def test_topology_against_brute_force() raises:
    """Oracle: `_remaining_of` and the graph's own edges. `Topology(graph)`: `order` a permutation every edge reads
    forward, `rank` its inverse, `remaining` the brute-force length. `Topology(graph, allowed)`: `order` exactly the
    allowed nodes, every edge between two of them forward; `remaining` through allowed nodes alone (0 outside);
    `rank` the whole graph's. The in-place recomputations agree with fresh ones."""
    var rng = _Rng(7)
    var reused = Topology()
    var incoming = List[Int32]()
    var ready = List[Int]()
    var full = List[Int]()
    for case_id in range(40):
        var graph = _bundle_graph(rng)
        var n = len(graph)
        var every = List[Bool](length=n, fill=True)
        var allowed = List[Bool](length=n, fill=False)
        for v in range(n):
            allowed[v] = rng.below(3) != 0
        for subset in range(2):
            var mask = every.copy() if subset == 0 else allowed.copy()
            var topology = Topology(graph) if subset == 0 else Topology(graph, mask)
            var at = List[Int](length=n, fill=-1)
            for k in range(len(topology.order)):
                var v = topology.order[k]
                assert_true(mask[v])
                assert_equal(at[v], -1)
                at[v] = k
            for v in range(n):
                assert_equal(at[v] >= 0, mask[v])
                assert_equal(topology.order[at[v]] if mask[v] else v, v)
                for s in graph.successors(v):
                    assert_true(topology.rank[v] < topology.rank[s])
                    if mask[v] and mask[s]:
                        assert_true(at[v] < at[s])
            var memo = List[Int](length=n, fill=-1)
            for v in range(n):
                var want = _remaining_of(graph, mask, v, memo) if mask[v] else 0
                assert_equal(topology.remaining[v], want, String(t"case {case_id} node {v}"))
            if subset == 0:
                reused.compute(graph, incoming, ready)
            else:
                reused.compute_allowed(graph, mask, incoming, ready, full)
            assert_equal(reused.order, topology.order)
            assert_equal(reused.remaining, topology.remaining)


# ---------------------------------------------------------------------------------------------------------------
# CIGARs, the alphabet, the guide order, tracing.


def test_cigar_walkers_against_the_columns() raises:
    """Oracle: the SAM rules for =, X, I and D, column by column over a random alignment written out (a column
    each, then run-length encoded): `pairing_from_cigar` pairs each query letter with the reference letter of its
    column (-1 under I), `query_at` gives each reference letter the query letters before its column, `haplotype_at`
    each query letter the reference letters before its column."""
    var rng = _Rng(8)
    for case_id in range(200):
        var columns = List[UInt8]()
        for _ in range(rng.below(30)):
            columns.append("==XID".as_bytes()[rng.below(5)])
        var cigar = String()
        var k = 0
        while k < len(columns):
            var run = 1
            while k + run < len(columns) and columns[k + run] == columns[k]:
                run += 1
            cigar += String(t"{run}{chr(Int(columns[k]))}")
            k += run
        var offset = rng.below(5)
        var pairing = List[Int]()
        var before_ref = List[Int]()
        var before_query = List[Int]()
        var r = offset
        var q = 0
        for c in columns:
            if c == UInt8(ord("I")):
                pairing.append(-1)
                before_query.append(r)
                q += 1
            elif c == UInt8(ord("D")):
                before_ref.append(q)
                r += 1
            else:
                pairing.append(r)
                before_ref.append(q)
                before_query.append(r)
                r += 1
                q += 1
        before_ref.append(q)
        before_query.append(r)
        assert_equal(pairing_from_cigar(cigar, len(pairing), offset), pairing, cigar)
        var out = List[Int]()
        append_pairing_from_cigar(cigar, offset, out)
        assert_equal(out, pairing)
        var alignment = Alignment(0, 0, cigar, offset, r, 0, q)
        assert_equal(query_at(alignment), before_ref, cigar)
        assert_equal(haplotype_at(alignment), before_query, cigar)


def test_cigar_walkers_agree_with_karans_rows() raises:
    """External: karan's own gapped rows (`Alignment.gapped`) of exact alignments, global and free-ended:
    `pairing_from_cigar` pairs letters that share a column, `query_at` and `haplotype_at` count the letters
    before each column from the spans' starts."""
    var rng = _Rng(9)
    var aligner = Aligner()
    for case_id in range(60):
        var a = _letters(rng, 5 + rng.below(40))
        var b = _mutated(rng, a, 20)
        var mode = Mode.GLOBAL
        var found = aligner.align(Span(a), Span(b), Costs.affine(4, 6, 2), mode)
        var rows = found.gapped(String(unsafe_from_utf8=a.copy()), String(unsafe_from_utf8=b.copy()))
        var top = rows[0].as_bytes()
        var bottom = rows[1].as_bytes()
        var pairing = List[Int]()
        var at_ref = List[Int]()
        var at_query = List[Int]()
        var i = found.reference_start
        var j = found.query_start
        for c in range(len(top)):
            var gap_top = top[c] == UInt8(ord("-"))
            var gap_bottom = bottom[c] == UInt8(ord("-"))
            if not gap_top:
                at_ref.append(j)
            if not gap_bottom:
                at_query.append(i)
                pairing.append(-1 if gap_top else i)
            if not gap_top:
                i += 1
            if not gap_bottom:
                j += 1
        at_ref.append(j)
        at_query.append(i)
        assert_equal(pairing_from_cigar(found.cigar, len(b)), pairing)
        assert_equal(query_at(found), at_ref)
        assert_equal(haplotype_at(found), at_query)


def test_alphabet_codes_every_byte() raises:
    """Oracle: the docstrings' tables over all 256 bytes. `encode_base`: A 0, C 1, G 2, T 3 in either case (DNA only: U is another letter),
    4 (`N_CODE`) else; `encode_into` the same at every length about its vector width (and its `n_code`);
    `base_code`: A, C, G, T 0..3 in either case, 4 else; `reverse_complement` of upper-case ACGT the reverse with
    A<->T and C<->G, other bytes kept."""
    for b in range(256):
        var c = UInt8(b)
        var lower = c | 0x20
        var want = 4
        if lower == UInt8(ord("a")):
            want = 0
        elif lower == UInt8(ord("c")):
            want = 1
        elif lower == UInt8(ord("g")):
            want = 2
        elif lower == UInt8(ord("t")):
            want = 3
        assert_equal(Int(encode_base(c)), want, String(t"byte {b}"))
        assert_equal(base_code(c), want, String(t"byte {b}"))
    var rng = _Rng(10)
    for n in [0, 1, 31, 32, 33, 63, 64, 65, 100]:
        var seq = List[UInt8]()
        for _ in range(n):
            seq.append(UInt8(rng.below(256)))
        var codes = List[UInt8](length=n, fill=0)
        encode_into(Span(seq), codes.unsafe_ptr())
        var marked = List[UInt8](length=n, fill=0)
        encode_into(Span(seq), marked.unsafe_ptr(), 9)
        for i in range(n):
            assert_equal(codes[i], encode_base(seq[i]))
            assert_equal(marked[i], UInt8(9) if encode_base(seq[i]) == N_CODE else encode_base(seq[i]))
    var forward = _bytes("ACGTTGCANNA-x")
    assert_equal(String(unsafe_from_utf8=reverse_complement(forward)), "x-TNNTGCAACGT")


def test_guide_order_is_a_permutation_independent_of_input_order() raises:
    """Oracle: `guide_order`'s docstring. The order is a permutation; shuffling the reads gives the same reads in the
    same order (ties decided by the reads, not their places); of reads from two unrelated families, an identical
    pair goes first (Jaccard 1, the most similar)."""
    var rng = _Rng(11)
    for case_id in range(12):
        var family_a = _letters(rng, 80 + rng.below(60))
        var family_b = _letters(rng, 80 + rng.below(60))
        var seqs = List[List[UInt8]]()
        seqs.append(family_a.copy())
        for _ in range(2 + rng.below(4)):
            seqs.append(_mutated(rng, family_a, 6))
        for _ in range(2 + rng.below(4)):
            seqs.append(_mutated(rng, family_b, 6))
        seqs.append(seqs[len(seqs) - 1].copy())
        var order = guide_order(seqs)
        var seen = List[Bool](length=len(seqs), fill=False)
        for i in order:
            assert_false(seen[i])
            seen[i] = True
        assert_equal(len(order), len(seqs))
        assert_equal(seqs[order[0]], seqs[order[1]])
        # The same reads, another order: the same sequence of reads.
        var shuffled = seqs.copy()
        for i in reversed(range(1, len(shuffled))):
            var j = rng.below(i + 1)
            var x = shuffled[i].copy()
            shuffled[i] = shuffled[j].copy()
            shuffled[j] = x^
        var again = guide_order(shuffled)
        for k in range(len(order)):
            assert_equal(shuffled[again[k]], seqs[order[k]])


def test_trace_topics_from_the_environment() raises:
    """Oracle: `trace.mojo`'s docstring: comma-separated topic names (spaces about them ignored), `all` or `1` every
    topic, unknown names nothing."""
    _ = setenv("PLEGMA_TRACE", " poa, polish ,bogus")
    var t = Trace()
    assert_equal(t.topics, POA | POLISH)
    assert_true(t.on(POA) and t.on(POLISH))
    assert_false(t.on(PINS) or t.on(CLUSTERED) or t.on(PHASED) or t.on(REFERENCE))
    for every in ["all", "1", "pins,all"]:
        _ = setenv("PLEGMA_TRACE", every)
        assert_equal(Trace().topics, POA | PINS | POLISH | CLUSTERED | PHASED | REFERENCE)
    _ = setenv("PLEGMA_TRACE", "reference,phased,clustered")
    assert_equal(Trace().topics, REFERENCE | PHASED | CLUSTERED)
    _ = setenv("PLEGMA_TRACE", "")
    assert_equal(Trace().topics, 0)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()


def _abpoa_pairs() -> List[_AbpoaPair]:
    """`experiments/validate/verify_kernel_graph_abpoa.py pairs`: abPOA 1.5.7 (`abpoa -b -1 -V 2`, the first sequence the graph, the second aligned to it): `best_score` for
    each of `-O 4,24 -E 2,1`, `-O 4,10 -E 2,1`, `-O 4,0 -E 2,0` and `-O 0,0 -E 2,0`, in modes `-m 0`, `-m 1`, `-m 2`."""
    return [
        _AbpoaPair("TAATTCAAGCAT", "TAATCTCAAGCAT", [18, 18, 18, 18, 18, 18, 18, 18, 18, 22, 22, 22]),
        _AbpoaPair("TTAAGTCAAGTTACCAA", "TTAAG", [-18, 10, 10, -12, 10, 10, -18, 10, 10, -14, 10, 10]),
        _AbpoaPair(
            "GAAACCCTTGCCTTAAACCTGCGCTTGGAGCT",
            "GGATCTATTTCGTTAAAAAGGTCCCTCAACCACTTGCCCGTGACCTGCGCTTGGAGCT",
            [-20, 32, 2, -6, 32, 2, -24, 32, 2, -6, 40, 2],
        ),
        _AbpoaPair(
            "GTGTTCTCGATAATTTCAATTGATCTCGAGTCCCAGCAGGCTCGTGATCG",
            "CCTGAATGTTTCAGATAATTTCAATTGATCTCGAGTCCGGGCAGGCTCGTAATTCACGTG",
            [32, 62, 46, 32, 62, 46, 32, 62, 46, 56, 70, 62],
        ),
        _AbpoaPair("GCTGCTACGCTCCGAAGT", "GCTGCTACGCTCCGAACT", [30, 32, 32, 30, 32, 32, 30, 32, 32, 30, 32, 32]),
        _AbpoaPair(
            "CTCTTCATTCGAAAGATTCAATTGCTACGTGTAA", "CTCCTTCCGTAA", [-36, 8, 6, -23, 8, 6, -36, 8, 6, -20, 10, 10]
        ),
        _AbpoaPair(
            "TGAGATAAGCCAGGGTATGCCTACACATTCGAGGT",
            "TGAGATAGGCCAGAGTATGCCTAACCACATTAAGGACGTTATGGTTCCTAGGT",
            [10, 38, 38, 18, 38, 38, 10, 38, 38, 22, 42, 42],
        ),
        _AbpoaPair(
            "AAGTCAATAATCTATATATGAACCTGGATCCCACGTATCGTACT",
            "ACTAAAGGTCATAACCAATATATGGCCTGGATCCCACGTATCGGTAATATG",
            [14, 42, 28, 14, 42, 28, 14, 42, 28, 38, 54, 46],
        ),
        _AbpoaPair(
            "ATCACAGCTATGAGCAATTTGAGGGTATTGGAATA",
            "ATCACAAGCTATGGCAATTTGAGGGTATTGAATA",
            [48, 48, 48, 48, 48, 48, 48, 48, 48, 60, 60, 60],
        ),
        _AbpoaPair("CTTTTCTTAGCT", "CCT", [-16, 4, 2, -13, 4, 2, -16, 4, 2, -12, 4, 2]),
        _AbpoaPair(
            "TGACAGGTTGCACCGTTGAGTGCTG",
            "TGACGGGTTGCACCCTACGCAGTTGAGTGCTG",
            [26, 26, 26, 27, 27, 27, 26, 26, 26, 30, 30, 30],
        ),
        _AbpoaPair(
            "AAGAACCCGGACGTCATAGC", "GCTAAGAACCCGGACGTCATAGCGAGCGCTG", [10, 40, 30, 12, 40, 30, 10, 40, 30, 18, 40, 34]
        ),
        _AbpoaPair(
            "TTATCTAGGGTATATCATGTGGAAATTAG",
            "TTATCTAGGGTATATCTGTGCAAATTAG",
            [44, 44, 44, 44, 44, 44, 44, 44, 44, 48, 48, 48],
        ),
        _AbpoaPair("TCTTTGAGGGTATCAGGACAC", "TGTGGTATAAGGACCC", [0, 16, 2, 0, 16, 2, 0, 16, 2, 4, 16, 6]),
        _AbpoaPair(
            "TGGGAATTCGCCAGACTTCACAGGAT",
            "AGGGAGCTGCGTACATTCGCCAGACTTCCAGAT",
            [8, 28, 10, 11, 28, 13, 8, 28, 10, 20, 34, 20],
        ),
        _AbpoaPair(
            "AAAGGAAACAGTAGGTCATC",
            "CGGGTTGATAATCCGTCCCAAAGTGCTGACCGACC",
            [-50, 8, -4, -50, 8, -4, -50, 8, -4, -20, 8, -2],
        ),
    ]


def _abpoa_msas() -> List[_AbpoaMsa]:
    """abPOA 1.5.7's consensus (`abpoa -i msa.fa empty.fa`) of random MSAs (`experiments/validate/verify_kernel_graph_abpoa.py msas`, seed 77).
    """
    return [
        _AbpoaMsa(
            [
                "-TC-ACTTCT-TCG-GA-TG",
                "C--GACT-C-ATCG-TTTT-",
                "C---ACT--T-TCG-TG-TG",
                "C--GATA-CTATCGATTTT-",
                "CT--ACTTCTATCG-TT-G-",
                "-T--ACT-CTATCAATT-TG",
                "CTCGACT--T-TCG-TTTTG",
                "C----CT---ATCG-TTTTG",
                "G---A-T--T-GCGATT-TG",
            ],
            "CTCGACTTATCGTTTTG",
        ),
        _AbpoaMsa(
            [
                "-T-TTAGATACA--C-A-TGGC-GC-T",
                "-T--ATGTTA-A-GA-ACTTGCACCG-",
                "AT-TTAG-AACA--ACAATTG--CA--",
                "ATTTTAGATA-AA-A--CTCGT-CAG-",
                "AT-TTAGATACA-GA-ACTTGC--T--",
            ],
            "ATTTAGATACAGAACTTGCACAG",
        ),
        _AbpoaMsa(
            ["-G--AAAGCA-TTG-TGC", "-GGGAGAGCACTTGTTGC", "CGG-AAAGTA-ATG-TGC", "CGG-AAAGGA-TTGT-G-"], "CGGAAAGCATTGTTGC"
        ),
        _AbpoaMsa(
            [
                "CAC-AA---G-CGGG-ACAT-A-CATAT-A",
                "TAATACG-ATTCA-TAACATT-G-ATAACA",
                "TAATG---TTTC--TA-CCTTACCATAC-A",
                "TAA-AA---TTC--TAACATTAG-ATATCA",
                "CAATTA-AATTCAGTAAT-TT-G-ATCT-A",
                "TAA--AG-ATTCA-TAATTTT-G-TTAT--",
                "TAA-A---ATTCA-TAAGATG-G-AA-C-A",
                "-GA-AC-AATTCA--AACAGT-GCATAT-A",
                "T---AA---CTCC-TGACATGA-C-T-T-A",
            ],
            "TAATAAGATTCATAACATTGATATA",
        ),
        _AbpoaMsa(
            [
                "TCGTACAAC-TG-GGACTC-AG",
                "-AGTAAGT--TGAGGACTC-AG",
                "TA-TAGGTG-TG-G----C-AG",
                "TAG-A-GGGTTG-GGAC-C-AG",
                "TGCTACGTGTTGAGG-C-CCAG",
            ],
            "TAGTACGTGTTGGGACTCAG",
        ),
        _AbpoaMsa(["TAC-T-TG---AGAA-T", "T-T-TATGA--AG-G-T", "TA-C-CTC-CTAGAGGT"], "TACTATGAAGAGGT"),
        _AbpoaMsa(
            [
                "TCGGTGAG-TGACTT-GT-CAT-AGAC",
                "A-GGT-A--TGA-TTCGT-CA--TGTC",
                "ACGGCCA---GACTTCG-TCAT--TAC",
                "ACGGTTAG-TGAATTC-TTC-T-AGA-",
                "ACGGTTAG-TG-AATC-T-CTT-AGAC",
                "--CGTT---T-AATTC-A---T-AGAC",
                "C-GGATAGGT-AATTCGT-CACTAGAC",
                "ACGGGTA-GT-AATTCGTTCATTG-AC",
                "ACGGT-A--TGA-TTC-T-C-T-ACAC",
            ],
            "ACGGTTAGTGAATTCGTCATAGAC",
        ),
        _AbpoaMsa(
            ["TGCCGCAACGA---ATCTGT", "TTCCGA-ACAATCAA--T-T", "TTCCCC-ACAAT-AC--T-T", "TTAAGCAACAAC-AATCTGT"],
            "TTCCGCAACAATCAATCTGT",
        ),
        _AbpoaMsa(
            [
                "--CTCG-A--A-AATT",
                "-CCTCGGA-AA-ACTT",
                "T-ATCG-A-A-AA---",
                "T--TAGGG-A--AAT-",
                "--CCC-GA-A--AATT",
                "TCCAAG-ATAA-ATA-",
            ],
            "TCCTCGAAAAATT",
        ),
        _AbpoaMsa(
            [
                "CATCCAGC-GTC--CT-CTT",
                "CATCC-G--G-CACCTGC-C",
                "CATCC-GCGGT-A-A--CTT",
                "CATCCAG--GCAACCT-CTT",
                "CATAC--CGG-CACCTGCTT",
                "CAT-G--C-GTCA-CTGCTT",
                "CATCT-G--GT-ACCT--CT",
                "CATCC----GT-ACTT--TA",
            ],
            "CATCCAGGTACCTGCTT",
        ),
        _AbpoaMsa(
            [
                "A--GTT---CT-GCGACAGTC",
                "ATCG-G--GCTAGTG-C-GTC",
                "AGCGTTATGCTAGCGACATTC",
                "-GCTTT--GCTA-CG-CA--C",
                "AGCGTG---CTAGCGAA-GTC",
                "ACCTTT---CTAGCGACGGCG",
                "AG-GTT---CTAGCGACAT-C",
            ],
            "AGCGTTCTAGCGACATTC",
        ),
        _AbpoaMsa(
            [
                "GGGCAC-G--CTGC-GATG-GTACATGCT---T",
                "-CA-AC-G---T--AGATGAG---GGGC---GT",
                "---CACCGAC-T--AGATG-GTACA-GCT-CGT",
                "GC--AC-GACCT-CCCATG-G--CA-G-TG-GT",
                "-CA-GC-G---TG-AGAGC-GT-CAT--AG-TT",
            ],
            "GGGCACGACCTGAGATGGTACATGCTGGT",
        ),
        _AbpoaMsa(
            [
                "C-CACCCC-TT-GAT",
                "CCGACCCC--C-GGT",
                "CCCAC-CCG---AAC",
                "CTCACCCCG-C-GAT",
                "CCCACCCCG-CCGAT",
                "G-G-C-CCG-CCGAT",
            ],
            "CCCACCCCGCCGAT",
        ),
        _AbpoaMsa(
            [
                "TCTCG-CT-T--TT-",
                "TC-C-AC--CTCA-T",
                "TGTCG-CAAGACATC",
                "-C-CG-TTAGTCATC",
                "TCGCG-C-A--CA-C",
                "-CTCG-CG-GTCACC",
                "TT-CGA-T-GTCATC",
            ],
            "TCTCGCAAGTCATC",
        ),
        _AbpoaMsa(["CGGT--C-TAGGGT", "CG-TAATCTAGC--", "CGGT-AC-CAGG-T", "CGGT-AC-GAG-GT"], "CGGTACTAGGGT"),
        _AbpoaMsa(["-GTCAAGAT-GCC-A", "AGGC-A-A--TCCG-", "---C--G--CTCCGA", "AGTC--G--CTCCGA"], "AGTCGCTCCGA"),
        _AbpoaMsa(
            [
                "TT---TT---GGC-G",
                "TTC-ATT-G-GCCCG",
                "TC---TAAG-A--CG",
                "TTC-ATTA-CGGACG",
                "TT-A-TT-G--GCCG",
                "TT---T----GCCC-",
                "TT--ATT----GCCG",
            ],
            "TTCATTGGGCCG",
        ),
        _AbpoaMsa(
            ["AC-C--TCCCTCGAC", "ACAC-GT-C-T--AC", "TCACCGGCCCT-GTC", "ACA-CGTCCC-CG-C", "AC-C--GCCCT--AC"],
            "ACACCGTCCCTAC",
        ),
        _AbpoaMsa(
            ["CAAACCCT-GTG-TAC-GGCCTCTTCCCGCT", "G--ACC-TCGT-CTCCCGGC---TTTCTGT-", "GA-AC-CG-GTGC--C-GGCAT-TTCCTTCT"],
            "GAAACCCTCGTGCTCCGGCATCTTCCTTCT",
        ),
        _AbpoaMsa(
            [
                "GA-AGC-A-CGT-TAC--G-CAAAAC",
                "A-TAGC-G-G-GA-AC-TG-CAAT-C",
                "GATAGC-ATCGTATCC--G-CAA-T-",
                "G-TAGC-A-CGGA-ACTTGTC-AAC-",
                "G-TAGCC--GGGA-AC-TGTCCGAC-",
            ],
            "GATAGCACGGAACTGCAAAC",
        ),
        _AbpoaMsa(
            [
                "GGACG-ACCAAAT-CCA",
                "-GACGA--G-CAAACAA",
                "--AAG-ACG-TAAATTA",
                "G-AT-A-CG-T-AACTA",
                "--AC-AACG-T-AACTA",
                "G-ACG-ACGATAAACTA",
            ],
            "GACGACGTAAACTA",
        ),
        _AbpoaMsa(
            ["-TATC-ACGG--TA-G-A--CAGA-G-", "GGAT-AATGGTAAACAAAATCTGATGA", "GGAT-AGTG--AAA-AAA-TCTGATG-"],
            "GGATAGTGGTAAACAAAATCTGATG",
        ),
        _AbpoaMsa(
            [
                "TGATGATG-AGGCTGAGGA-T--C--A",
                "C---GA-G-AG-C-GAGAATT--C---",
                "T---GCTG-T-G-TGTGAATT-ACC-A",
                "TG---A-GC--G--GAG--TTT-CC-G",
                "T-ATGA-G-AGACTGAGAA-TT-CCAA",
                "T--TGA-G-A-GC-G-GG-TT-A-C-A",
                "T--TGA-GCA--C-CCTAT-TT--C-A",
            ],
            "TGATGAGAGGCTGAGAATTTCCA",
        ),
        _AbpoaMsa(
            [
                "A-CGGCGGGG--A-GTTGAAC--T-G-GGACGGGG-",
                "AACGGCGGGGAGTC--GGC-CG-T-GTTG-C--AG-",
                "AACA-CGCG--GA-GT-GAAC-TT-GCTGCCGTAG-",
                "-ACG-C--C--GGCA-T-AAC----G-CGCCGGGAG",
                "A-CT-CGGG-A--CGTTGAAC--T-AATGC-GCGG-",
                "AACG-C-C---GT-G-TGAGTG-T-GTCGCC-GGGG",
                "AACG-CGCGG--TCG-TGAAC-TT-GT-AC--GT-G",
                "AAAGG--GG-AGTCG-TGAAT--GGCTTG-CGGTG-",
                "AACCGC-GG----CGTTGCA---T-GTTGCCCGGG-",
            ],
            "AACGGCGGGGAGTCGTTGAACTTGTTGCCGGGG",
        ),
    ]
