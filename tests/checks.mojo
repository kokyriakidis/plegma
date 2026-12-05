"""Checks the tests share, each computed from first principles rather than by the code under test."""

from std.testing import assert_true

from plegma.graph import Graph
from plegma.kernel import Scoring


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


def rescored(graph: Graph, query: Span[UInt8, _], nodes: List[Int], s: Scoring) raises -> Int:
    """The score of the global alignment `nodes` gives `query`, from the scoring alone: each aligned letter's match or
    mismatch, each run of inserted letters a gap, and each stretch of the graph skipped (between aligned nodes, and
    from a source and to a sink) a gap along the fewest nodes."""
    var ends = List[Int]()
    var starts = List[Int]()
    for node in range(len(graph)):
        if len(graph.predecessors(node)) == 0:
            starts.append(node)
        if len(graph.successors(node)) == 0:
            ends.append(node)
    var score = 0
    var last = -1
    var last_j = -1
    for j in range(len(query)):
        var node = nodes[j]
        if node < 0:
            continue
        var skipped = Int.MAX
        if last < 0:
            for start in starts:
                var hops = _hops(graph, start)[node]
                if hops >= 0:
                    skipped = min(skipped, hops)
        else:
            skipped = _hops(graph, last)[node] - 1
        assert_true(skipped >= 0 and skipped < Int.MAX, "an aligned node not reached from the one before")
        score -= Int(s.gap(skipped)) + Int(s.gap(j - last_j - 1))
        score += Int(s.match_score) if graph.bases[node] == query[j] else -Int(s.mismatch)
        last = node
        last_j = j
    assert_true(last >= 0, "no letter aligned")
    var trailing = Int.MAX
    var from_last = _hops(graph, last)
    for end in ends:
        if from_last[end] >= 0:
            trailing = min(trailing, from_last[end])
    return score - Int(s.gap(trailing)) - Int(s.gap(len(query) - last_j - 1))
