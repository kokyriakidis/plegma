"""A spanning read of no letter votes for no letter: it is a path from the graph's start straight to its end. Before,
it had no part in the consensus, so a window most reads had nothing in still got the few reads' letters (vg call's
sites of 0 to 2 bases, where a read with a deletion is empty). Each test failed before."""

from std.testing import TestSuite, assert_equal

from plegma.consensus import ConsensusOptions, consensus
from plegma.graph import Graph
from plegma.kernel import BOTH, LEFT
from plegma.topology import Topology


def _reads(text: String) -> List[List[UInt8]]:
    """The reads of a comma-separated list, `*` one of no letter."""
    var reads = List[List[UInt8]]()
    for word in text.split(","):
        var read = List[UInt8]()
        if word != "*":
            for b in word.as_bytes():
                read.append(b)
        reads.append(read^)
    return reads^


def _consensus(text: String, options: ConsensusOptions) raises -> String:
    var made = consensus(_reads(text), options=options)
    assert_equal(len(made), 1)
    return String(unsafe_from_utf8=made[0].copy())


def test_most_paths_of_no_node_give_no_node() raises:
    """Oracle: a count by hand. Rows of gaps alone are paths of no node. Three of them against two paths with nodes:
    no node. Two against two: the nodes. Three against four that start at two nodes (most have nodes, though more
    have none than start at either): the nodes. With `spread` (reads fixed at one end) they say nothing."""
    var rows: List[String] = ["ACGT", "ACGT", "----", "----", "----", "TCGT", "TCGT"]
    var names: List[String] = ["a", "b", "c", "d", "e", "f", "g"]
    var graph = Graph.from_msa(names, rows)
    var order = Topology(graph).order.copy()
    assert_equal(len(graph.heaviest_path(order, [0, 1, 2, 3, 4])), 0)
    assert_equal(len(graph.heaviest_path(order, [0, 1, 2, 3])), 4)
    assert_equal(len(graph.heaviest_path(order, [0, 1, 2, 3, 4, 5, 6])), 4)
    assert_equal(len(graph.heaviest_path(order, [0, 1, 2, 3, 4], 4)), 4)
    assert_equal(len(graph.heaviest_path_spanning(order, [0, 1, 2, 3, 4])), 0)
    assert_equal(len(graph.heaviest_path_spanning(order, [0, 1, 2, 3])), 4)
    assert_equal(len(graph.heaviest_path_spanning(order, [0, 1, 2, 3, 4, 5, 6])), 4)


def test_most_reads_empty_give_no_letter() raises:
    """Oracle: the sequence the reads' summed edit distance is least to, by hand (pgphaseMojo's cases from vg call,
    HG002 ONT chr20). With polishing and without, since the vote is the graph's."""
    for rounds in [50, 0]:
        var options = ConsensusOptions()
        options.polish_rounds = rounds
        options.likely_rounds = 20 if rounds > 0 else 0
        assert_equal(_consensus("*,T,*,*,*,*,*,*,*,*,*,*", options), "")
        assert_equal(_consensus("*,A,*,*,AAAA,*,A,*,A,*,A,*", options), "")
        assert_equal(_consensus("T,*,*,*,*,*,*,*,T,T,T,T", options), "")
        assert_equal(_consensus("TC,*,*,*,*,*,*,*,*,*,*,*", options), "")
        assert_equal(_consensus("ACGTACGTAC,*,*,*,*,*,*", options), "")
        assert_equal(_consensus("*,*,*", options), "")
        # Most reads have letters: they stay, however the reads that have them start.
        assert_equal(_consensus("T,T,T,*", options), "T")
        assert_equal(_consensus("ACGTACGT,ACGTACGT,ACGTACGT,*,*", options), "ACGTACGT")
        assert_equal(_consensus("AC,GC,AC,GC,AC,*,*,*,*,GC,AC,AC", options), "AC")
        assert_equal(
            _consensus("ACGTACGT,CCGTACGT,ACGTACGT,CCGTACGT,ACGTACGT,*,*,*,*,CCGTACGT,ACGTACGT,ACGTACGT", options),
            "ACGTACGT",
        )


def test_an_empty_read_fixed_at_one_end_does_not_vote() raises:
    """Oracle: the consensus without those reads. A read fixed at one end that has no letter says nothing of what
    lies between the anchors; a spanning one says nothing lies there, with one-sided reads beside it too."""
    var reads = _reads("ACGTACGTAC,ACGTACGTAC,*,*,*,*,*")
    var one_sided: List[Int] = [BOTH, BOTH, LEFT, LEFT, LEFT, LEFT, LEFT]
    var made = consensus(reads.copy(), one_sided)
    assert_equal(String(unsafe_from_utf8=made[0].copy()), "ACGTACGTAC")
    var spanning: List[Int] = [BOTH, BOTH, BOTH, BOTH, BOTH, LEFT, LEFT]
    made = consensus(reads.copy(), spanning)
    assert_equal(len(made), 1)
    assert_equal(len(made[0]), 0)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
