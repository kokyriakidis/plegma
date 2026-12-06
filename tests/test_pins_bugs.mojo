"""Regression tests for the bugs the stage review found in seeding, pins and pinned alignment (docs/refactor.md):
each failed before its fix."""

from std.testing import TestSuite, assert_true

from karan import Aligner, Costs

from plegma.graph import Graph
from plegma.kernel import BOTH, GLOBAL, LOCAL, Scoring, Workspace
from plegma.pinned import WindowScratch, align_pinned, align_pinned_snapshot
from plegma.pins import pinned_pairing, pinned_pairing_with_index
from plegma.poa import PoaOptions, PoaScratch, poa
from plegma.reference import on_reference
from plegma.seeds import ReferenceIndex
from plegma.topology import Topology


def _rng_seq(seed: UInt64, length: Int) -> List[UInt8]:
    comptime ALPH = "ACGT"
    var s = seed
    var out = List[UInt8](capacity=length)
    for _ in range(length):
        s = s * 6364136223846793005 + 1442695040888963407
        out.append(ALPH.as_bytes()[Int((s >> 33) & 3)])
    return out^


def _mutate(seq: List[UInt8], seed: UInt64, rate_per_mille: Int) -> List[UInt8]:
    comptime ALPH = "ACGT"
    var s = seed
    var out = List[UInt8](capacity=len(seq))
    for i in range(len(seq)):
        s = s * 6364136223846793005 + 1442695040888963407
        var r = Int((s >> 33) % 1000)
        if r < rate_per_mille:
            var kind = Int((s >> 21) % 3)
            if kind == 0:
                out.append(ALPH.as_bytes()[Int((s >> 17) & 3)])
            elif kind == 1:
                continue
            else:
                out.append(seq[i])
                out.append(ALPH.as_bytes()[Int((s >> 17) & 3)])
        else:
            out.append(seq[i])
    return out^


def _reads() -> List[List[UInt8]]:
    """Eight 6,000-letter reads of one sequence (past 5,400 letters, so b + f m = 70 passes `-B`'s 64), 1% error,
    each with 30- and 45-letter deletions and a 40-letter insertion in an indel-heavy stretch."""
    var truth = _rng_seq(4401, 6000)
    var reads = List[List[UInt8]]()
    for k in range(8):
        var read = List[UInt8]()
        for i in range(len(truth)):
            if k % 2 == 1 and ((i >= 2000 and i < 2030) or (i >= 3500 and i < 3545)):
                continue
            read.append(truth[i])
            if k % 3 == 2 and i == 2800:
                read.extend(_rng_seq(UInt64(4500 + k), 40))
        reads.append(_mutate(read, UInt64(4600 + k), 10))
    return reads^


def test_band_max_reaches_the_pinned_windows() raises:
    """`-B` / `PoaOptions.band_max` is "the adaptive band's reach at most, either side", and the pinned windows'
    comment says each window gets "the band the whole sequence would". Without seeds a cap of 8 instead of 64
    narrows the DP (fewer cells) and changes the MSA, as it should; seeded (`-S`, the default) the windows get
    `b + f m` uncapped (`align_pinned` and `align_pinned_snapshot` took no `band_max`): the cap changed neither the
    cells nor the MSA. Now it narrows the seeded windows' band too (fewer cells; on these reads the same MSA, which
    on the review's CLI case of 6,000-letter reads moved)."""
    var reads = _reads()
    var names = List[String]()
    var anchors = List[Int]()
    for k in range(len(reads)):
        names.append(String(t"s{k}"))
        anchors.append(BOTH)
    var graph = Graph()
    _ = graph.add("s0", Span(reads[0]))
    var cells = List[Int]()
    var msas = List[List[String]]()
    for seeded in [False, True]:
        for cap in [8, 64]:
            var options = PoaOptions()
            options.seeded = seeded
            options.band_max = cap
            var scratch = PoaScratch()
            cells.append(scratch.align(graph, reads[1], options, GLOBAL).cells)
            var seqs = reads.copy()
            msas.append(poa(names, seqs, anchors, options, Graph()).graph.msa())
    print(t"cells: unseeded -B 8 {cells[0]}, -B 64 {cells[1]}; seeded -B 8 {cells[2]}, -B 64 {cells[3]}")
    # The control: unseeded, the cap narrows the band.
    assert_true(cells[0] < cells[1] and msas[0] != msas[1], "control: -B changes nothing unseeded")
    assert_true(cells[2] < cells[3], "seeded: -B 8 computes as many cells as -B 64")


def test_pinned_and_reference_argument_checks() raises:
    var seq = _rng_seq(12, 40)
    var graph = Graph()
    _ = graph.add("s0", Span(seq))
    var topo = Topology(graph)
    var row_of = List[Int](length=len(graph), fill=-1)
    var ws = Workspace()
    var scratch = WindowScratch()

    var bad_mode_pinned = False
    try:
        _ = align_pinned(graph, topo, seq, Scoring(), 10, 0.01, row_of, scratch, ws, mode=LOCAL)
    except:
        bad_mode_pinned = True
    assert_true(bad_mode_pinned, "align_pinned should reject LOCAL mode")

    var marks = List[UInt8]()
    var touched = List[Int]()
    var stack = List[Int]()
    var keys = List[Int]()
    var empty_hp = List[Int]()
    var empty_letters = List[UInt8]()
    var empty_idx = ReferenceIndex()
    var bad_mode_snap = False
    try:
        _ = align_pinned_snapshot(
            graph,
            topo,
            empty_hp,
            empty_letters,
            empty_idx,
            seq,
            Scoring(),
            10,
            0.01,
            row_of,
            marks,
            touched,
            stack,
            keys,
            ws,
            mode=LOCAL,
        )
    except:
        bad_mode_snap = True
    assert_true(bad_mode_snap, "align_pinned_snapshot should reject LOCAL mode")

    var aligner = Aligner(warm=False)
    var costs = Costs.affine(4, 4, 2)
    var empty = List[UInt8]()
    var bad_threads_pairing = False
    try:
        _ = pinned_pairing(aligner, seq, seq, empty, empty, costs, threads=0)
    except:
        bad_threads_pairing = True
    assert_true(bad_threads_pairing, "pinned_pairing should reject threads < 1")

    var idx = ReferenceIndex(seq)
    var bad_threads_indexed = False
    try:
        _ = pinned_pairing_with_index(aligner, idx, seq, seq, empty, empty, costs, threads=0)
    except:
        bad_threads_indexed = True
    assert_true(bad_threads_indexed, "pinned_pairing_with_index should reject threads < 1")

    var extra = _rng_seq(99, 10)
    var bad_idx_len = False
    try:
        _ = pinned_pairing_with_index(aligner, idx, seq, seq, extra, empty, costs, threads=1)
    except:
        bad_idx_len = True
    assert_true(bad_idx_len, "pinned_pairing_with_index should reject mismatched ref_index length")

    var empty_seqs = List[List[UInt8]]()
    var bad_ref_threads = False
    try:
        _ = on_reference(empty_seqs, costs, threads=0)
    except:
        bad_ref_threads = True
    assert_true(bad_ref_threads, "on_reference should reject threads < 1 even on empty input")

    var one_flank = List[List[UInt8]]()
    one_flank.append(extra.copy())
    var bad_ref_flanks = False
    try:
        _ = on_reference(empty_seqs, costs, threads=1, flanks=one_flank)
    except:
        bad_ref_flanks = True
    assert_true(bad_ref_flanks, "on_reference should reject len(flanks) == 1 even on empty input")


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
