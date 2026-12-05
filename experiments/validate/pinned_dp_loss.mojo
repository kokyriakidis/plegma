"""How often, and by how much, `align_pinned` scores under the full unbanded DP and under the unpinned banded kernel
(`-N`) on repetitive loci: `_repeat_case` of tests/test_verify_pins_reference.mojo (tandem units 3-300, near-identical
copies), each read pinned into the graph built so far, its path rescored from the scoring alone (`checks.rescored`).

usage: pinned_dp_loss <rounds> (built with `-I tests`)."""

from std.sys import argv

from checks import rescored
from plegma.graph import Graph
from plegma.kernel import GLOBAL, Scoring, Topology, Workspace, align_to_graph
from plegma.pinned import WindowScratch, align_pinned
from test_verify_pins_reference import _repeat_case


def main() raises:
    var rounds = Int(argv()[1])
    for kind in range(9):
        var reads = 0
        var losing = 0
        var lost = 0
        var worst = 0
        var best_sum = 0
        var band_losing = 0
        var band_lost = 0
        var pin_vs_band = 0
        var pin_vs_band_lost = 0
        var pin_beats_band = 0
        for round in range(rounds):
            var seqs = _repeat_case(kind, UInt64(1000 * round + 31 * (kind + 1)))
            var graph = Graph()
            _ = graph.add("s0", Span(seqs[0]))
            var scratch = WindowScratch()
            var workspace = Workspace()
            var row_of = List[Int]()
            for k in range(1, len(seqs)):
                var topology = Topology(graph)
                row_of.resize(len(graph), -1)
                var found = align_pinned(graph, topology, seqs[k], Scoring(), 10, 0.01, row_of, scratch, workspace)
                var own = rescored(graph, Span(seqs[k]), found.nodes, Scoring())
                var best = align_to_graph(graph, topology, Span(seqs[k]), Scoring(), GLOBAL, -1).score
                var banded_found = align_to_graph(graph, topology, Span(seqs[k]), Scoring(), GLOBAL, 10, 0.01)
                var banded = rescored(graph, Span(seqs[k]), banded_found.nodes, Scoring())
                if banded < best:
                    band_losing += 1
                    band_lost += best - banded
                if own < banded:
                    pin_vs_band += 1
                    pin_vs_band_lost += banded - own
                if own > banded:
                    pin_beats_band += 1
                reads += 1
                best_sum += best
                if own < best:
                    losing += 1
                    lost += best - own
                    worst = max(worst, best - own)
                _ = graph.fuse_nodes(String(t"s{k}"), Span(seqs[k]), found.nodes)
        print(
            t"kind {kind}: {losing}/{reads} reads below the full DP; total loss {lost}, worst {worst}; mean optimum"
            t" {best_sum // reads}; unpinned banded below optimum {band_losing} (loss {band_lost}); pinned below"
            t" unpinned banded {pin_vs_band} (loss {pin_vs_band_lost}), above {pin_beats_band}"
        )
