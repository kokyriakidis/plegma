"""Building the POA from reads (`poa.mojo`, `anchored.mojo`, `join.mojo`, `consensus.mojo`), checked against oracles
written from first principles: reads simulated from a known truth, brute-force reimplementations, and the definitions
the docstrings give. Polishing is a black box here: most checks read the unpolished consensus."""

from std.collections import Set
from std.math import nan
from std.random import random_ui64, seed
from std.testing import TestSuite, assert_equal, assert_raises, assert_true

from karan import Aligner, distance

from plegma.alphabet import reverse_complement
from plegma.anchored import _STRAY, ends_checked, read_reach, trim_consensus
from plegma.consensus import ConsensusOptions, consensus, polished
from plegma.graph import Graph
from plegma.homopolymer import HomopolymerModel
from plegma.join import join_sides, repeat_period
from plegma.kernel import BOTH, INSIDE, LEFT, RIGHT, Scoring
from plegma.placement import _place_one, alignment_costs
from plegma.poa import INPUT_ORDER, Poa, PoaOptions, PoaScratch, poa, poa_with_scratch

# Read-set shapes: how many reads span the truth, and how the one-sided reads are cut.
comptime SPAN = 0
"""Eight reads spanning the truth."""
comptime MIXED = 1
"""Three spanning, six left, six right."""
comptime JOINED = 2
"""None spanning; eight left reads ending past 60%, eight right reads starting before 40%: the sides overlap."""
comptime APART = 3
"""None spanning; left reads end before 35%, right reads start after 65%: the sides cannot be joined."""
comptime LEFT_ONLY = 4
comptime RIGHT_ONLY = 5
comptime FEW = 6
"""Two spanning reads and two left ones: fewer than `min_cover` and than the batch warmup."""
comptime SHAPES = 7


def _random(length: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=length)
    var letters = "ACGT".as_bytes()
    for _ in range(length):
        out.append(letters[Int(random_ui64(0, 3))])
    return out^


def _mutated(seq: List[UInt8], rate: Float64) -> List[UInt8]:
    """`seq` with substitutions, deletions and insertions, each at a third of `rate`."""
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


def _tandem(unit_length: Int, copies: Int, divergence: Float64, flank: Int) -> List[UInt8]:
    """A random flank, `copies` of a random unit (each letter of each copy substituted at `divergence`), a flank."""
    var unit = _random(unit_length)
    var out = _random(flank)
    var letters = "ACGT".as_bytes()
    for _ in range(copies):
        for c in unit:
            if Float64(random_ui64(0, 999_999)) / 1e6 < divergence:
                out.append(letters[Int(random_ui64(0, 3))])
            else:
                out.append(c)
    out.extend(_random(flank))
    return out^


def _between(length: Int, lo_pct: Int, hi_pct: Int) -> Int:
    return Int(random_ui64(UInt64(length * lo_pct // 100), UInt64(length * hi_pct // 100)))


@fieldwise_init
struct _ReadSet(Copyable, Movable):
    var truth: List[UInt8]
    var seqs: List[List[UInt8]]
    var anchors: List[Int]


def _read_set(truth: List[UInt8], shape: Int, rate: Float64) -> _ReadSet:
    """Reads of `truth` in `shape`, each mutated at `rate`."""
    var n_both = 0
    var n_left = 0
    var n_right = 0
    var left_lo = 30
    var left_hi = 95
    var right_lo = 5
    var right_hi = 70
    match shape:
        case == SPAN:
            n_both = 8
        case == MIXED:
            n_both = 3
            n_left = 6
            n_right = 6
        case == JOINED:
            n_left = 8
            n_right = 8
            left_lo = 60
            right_hi = 40
        case == APART:
            n_left = 8
            n_right = 8
            left_lo = 20
            left_hi = 35
            right_lo = 65
            right_hi = 80
        case == LEFT_ONLY:
            n_left = 8
        case == RIGHT_ONLY:
            n_right = 8
        case _:
            n_both = 2
            n_left = 2
    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    var n = len(truth)
    for k in range(n_both + n_left + n_right):
        var anchor = BOTH if k < n_both else (LEFT if k < n_both + n_left else RIGHT)
        var start = 0
        var end = n
        if anchor == LEFT:
            end = _between(n, left_lo, left_hi)
        elif anchor == RIGHT:
            start = _between(n, right_lo, right_hi)
        seqs.append(_mutated(_slice(truth, start, end), rate))
        anchors.append(anchor)
    return _ReadSet(truth.copy(), seqs^, anchors^)


def _names(count: Int) -> List[String]:
    var out = List[String]()
    for k in range(count):
        out.append(String(t"r{k}"))
    return out^


def _is_walk(graph: Graph, letters: List[UInt8]) -> Bool:
    """Whether some walk along the graph's edges spells `letters` (a set-of-nodes automaton, letter by letter)."""
    if len(letters) == 0:
        return True
    var n = len(graph)
    var live = List[Bool](length=n, fill=False)
    var any = False
    for node in range(n):
        live[node] = graph.bases[node] == letters[0]
        any = any or live[node]
    for i in range(1, len(letters)):
        if not any:
            return False
        var next = List[Bool](length=n, fill=False)
        any = False
        for node in range(n):
            if not live[node]:
                continue
            var e = Int(graph.first_out[node])
            while e >= 0:
                var to = Int(graph.edge_to[e])
                if graph.bases[to] == letters[i]:
                    next[to] = True
                    any = True
                e = Int(graph.next_out[e])
        live = next^
    return any


def _check_rows(made: Poa, originals: List[List[UInt8]], seqs: List[List[UInt8]], label: String) raises:
    """Each read's path spells it (reverse-complemented when `reversed` says so), every step of the path is an edge,
    no path visits a column twice, and its MSA row without gaps is the read."""
    var rows = made.graph.msa()
    var start = len(made.shown) - len(originals)
    for k in range(len(originals)):
        var flipped = k in made.reversed
        var want = reverse_complement(originals[k]) if flipped else originals[k].copy()
        assert_true(seqs[k] == want, String(t"{label}: read {k}'s letters changed"))
        var p = made.shown[start + k]
        ref path = made.graph.paths[p]
        assert_equal(len(path), len(want), String(t"{label}: read {k}'s path length"))
        var columns = Set[Int]()
        for j in range(len(path)):
            assert_equal(made.graph.bases[Int(path[j])], want[j], String(t"{label}: read {k} letter {j}"))
            if j > 0:
                assert_true(made.graph.edge(Int(path[j - 1]), Int(path[j])) >= 0, String(t"{label}: read {k} step {j}"))
            columns.add(Int(made.graph.columns[Int(path[j])]))
        assert_equal(len(columns), len(path), String(t"{label}: read {k} visits a column twice"))
        var spelled = List[UInt8]()
        for c in rows[p].as_bytes():
            if c != UInt8(ord("-")):
                spelled.append(c)
        assert_true(spelled == want, String(t"{label}: read {k}'s MSA row"))


def _unpolished(made: Poa, seqs: List[List[UInt8]], anchors: List[Int]) raises -> List[List[UInt8]]:
    """The consensus `polished` reads out of `made` with polishing off."""
    var options = ConsensusOptions()
    options.polish_rounds = 0
    options.likely_rounds = 0
    return polished(made, seqs, anchors, List[Int](), options, HomopolymerModel())


@fieldwise_init
struct _Outcome(Movable):
    var rows: List[String]
    var parts: List[List[UInt8]]
    var foreign: List[Int]
    var reversed: List[Int]
    var anchors: List[Int]


def _outcome(reads: _ReadSet, options: PoaOptions, label: String) raises -> _Outcome:
    """`poa` of `reads` under `options`, with every row and every consensus part checked (`_check_rows`, `_is_walk`
    over the final graph; of two unjoined parts the right one comes from a graph of its own, so only the left)."""
    var names = _names(len(reads.seqs))
    var seqs = reads.seqs.copy()
    var made = poa(names, seqs, reads.anchors, options, Graph())
    _check_rows(made, reads.seqs, seqs, label)
    var parts = _unpolished(made, seqs, reads.anchors)
    assert_true(len(parts) >= 1, String(t"{label}: no consensus"))
    assert_true(_is_walk(made.graph, parts[0]), String(t"{label}: the consensus is not a walk of the graph"))
    return _Outcome(made.graph.msa(), parts^, made.foreign.copy(), made.reversed.copy(), made.anchors.copy())


def _assert_same(a: _Outcome, b: _Outcome, label: String) raises:
    assert_true(a.rows == b.rows, String(t"{label}: MSA differs"))
    assert_true(a.parts == b.parts, String(t"{label}: consensus differs"))
    assert_true(a.foreign == b.foreign, String(t"{label}: foreign differs"))
    assert_true(a.reversed == b.reversed, String(t"{label}: reversed differs"))
    assert_true(a.anchors == b.anchors, String(t"{label}: anchors differ"))


def _truth(kind: Int) -> List[UInt8]:
    """A random 1.5 kb truth (0) or a tandem array, 20 copies of a 30-letter unit at 3% divergence between 300-letter
    flanks (1)."""
    return _random(1500) if kind == 0 else _tandem(30, 20, 0.03, 300)


def test_rows_spell_reads_and_the_consensus_is_a_walk_for_every_shape() raises:
    """Oracle: the definitions. Each read's path spells the read, steps along edges and visits a column once; its MSA
    row without gaps is the read; the unpolished consensus is a walk of the graph. Every shape, random and tandem
    truths, pinned and not, strict and snapshot batches."""
    seed(11)
    for kind in range(2):
        for shape in range(SHAPES):
            var reads = _read_set(_truth(kind), shape, 0.05)
            for seeded in [True, False]:
                for batch in [1, 8]:
                    var options = PoaOptions()
                    options.seeded = seeded
                    options.batch_size = batch
                    _ = _outcome(reads, options, String(t"kind {kind} shape {shape} seeded {seeded} batch {batch}"))


def test_unjoined_left_part_is_a_walk_and_the_right_part_recorded() raises:
    """Oracle: `_is_walk` over the final graph. When the two sides stay apart, the right part comes from the right
    side's own graph; the final graph's right reads are rebuilt from the longest one, so the part may or may not be a
    walk there. Checked so a reader knows which: the left part (the graph's backbone) always is."""
    seed(13)
    var walks = 0
    var cases = 0
    for _ in range(6):
        var reads = _read_set(_random(1500), APART, 0.05)
        var names = _names(len(reads.seqs))
        var seqs = reads.seqs.copy()
        var made = poa(names, seqs, reads.anchors, PoaOptions(), Graph())
        var parts = _unpolished(made, seqs, reads.anchors)
        assert_equal(len(parts), 2)
        assert_true(_is_walk(made.graph, parts[0]))
        cases += 1
        if _is_walk(made.graph, parts[1]):
            walks += 1
    print(t"unjoined right parts that are walks of the final graph: {walks} of {cases}")


def test_guide_order_gives_one_consensus_for_any_input_order() raises:
    """Oracle: permutation invariance. Spanning reads (with a duplicated read) in random orders give one unpolished
    consensus and one polished consensus under the guide order, at batch sizes 1 and 8, pinned and not."""
    seed(17)
    for trial in range(6):
        var truth = _truth(trial % 2)
        var reads = List[List[UInt8]]()
        for _ in range(7):
            reads.append(_mutated(truth, 0.08))
        reads.append(reads[2].copy())
        for seeded in [True, False]:
            for batch in [1, 8]:
                var options = ConsensusOptions()
                options.poa.seeded = seeded
                options.poa.batch_size = batch
                var rough = options.copy()
                rough.polish_rounds = 0
                rough.likely_rounds = 0
                var want_rough = consensus(reads.copy(), options=rough)
                var want = consensus(reads.copy(), options=options)
                for _ in range(4):
                    var shuffled = reads.copy()
                    for i in reversed(range(1, len(shuffled))):
                        var j = Int(random_ui64(0, UInt64(i)))
                        var held = shuffled[i].copy()
                        shuffled[i] = shuffled[j].copy()
                        shuffled[j] = held^
                    var label = String(t"trial {trial} seeded {seeded} batch {batch}")
                    assert_true(consensus(shuffled.copy(), options=rough) == want_rough, String(t"{label}: unpolished"))
                    assert_true(consensus(shuffled^, options=options) == want, String(t"{label}: polished"))


def test_thread_count_never_changes_the_result() raises:
    """Oracle: the result at 1 thread. At every batch size (1; 2 and 3, several snapshot batches after the warmup;
    8; 64, more than the reads), the MSA, the unpolished consensus, `foreign`, `reversed` and `anchors` are identical
    at 2, 3, 4 and 8 threads, for every shape (two sides built in parallel by `build_side` when both exist), pinned
    and not."""
    seed(19)
    for kind in range(2):
        for shape in range(SHAPES):
            var reads = _read_set(_truth(kind), shape, 0.05)
            for seeded in [True, False]:
                for batch in [1, 2, 3, 8, 64]:
                    var options = PoaOptions()
                    options.seeded = seeded
                    options.batch_size = batch
                    var label = String(t"kind {kind} shape {shape} seeded {seeded} batch {batch}")
                    var want = _outcome(reads, options, label)
                    for threads in [2, 3, 4, 8]:
                        options.threads = threads
                        _assert_same(_outcome(reads, options, label), want, String(t"{label} threads {threads}"))


def test_large_read_sets_agree_across_threads() raises:
    """Oracle: the result at 1 thread. Forty spanning reads at 8% (long enough for the speculative pin prefetch,
    `_maybe_prefetch`, to run at batch size 1), and 15 + 15 one-sided reads with no spanning one: identical MSA and
    consensus at 4 and 8 threads, strict and in batches of 8."""
    seed(73)
    for kind in range(2):
        var truth = _truth(kind)
        var n = len(truth)
        var spanning = List[List[UInt8]]()
        for _ in range(40):
            spanning.append(_mutated(truth, 0.08))
        var sides = List[List[UInt8]]()
        var anchors = List[Int]()
        for k in range(30):
            var left = k < 15
            var piece = _slice(truth, 0, _between(n, 60, 95)) if left else _slice(truth, _between(n, 5, 40), n)
            sides.append(_mutated(piece, 0.08))
            anchors.append(LEFT if left else RIGHT)
        var sets: List[_ReadSet] = [
            _ReadSet(truth.copy(), spanning^, List[Int](length=40, fill=BOTH)),
            _ReadSet(truth.copy(), sides^, anchors^),
        ]
        for s in range(len(sets)):
            for batch in [1, 8]:
                var options = PoaOptions()
                options.batch_size = batch
                var label = String(t"kind {kind} set {s} batch {batch}")
                var want = _outcome(sets[s], options, label)
                for threads in [4, 8]:
                    options.threads = threads
                    _assert_same(_outcome(sets[s], options, label), want, String(t"{label} threads {threads}"))


def test_strand_check_inside_batches() raises:
    """Oracle: the reads flipped by hand. Ten spanning reads, four of them reverse-complemented: with `strand`, the
    reads `poa` turns are exactly those four (or the other six, when a turned read seeds the graph), the consensus is
    the truth's strand of whichever, and the result does not depend on the thread count, strict or in batches."""
    seed(23)
    for trial in range(4):
        var truth = _random(1200)
        var seqs = List[List[UInt8]]()
        var turned = List[Int]()
        for k in range(10):
            var read = _mutated(truth, 0.04)
            if k % 3 == 1:
                read = reverse_complement(read)
                turned.append(k)
            seqs.append(read^)
        var anchors = List[Int](length=10, fill=BOTH)
        var reads = _ReadSet(truth.copy(), seqs^, anchors^)
        for batch in [1, 4, 8]:
            var options = PoaOptions()
            options.strand = True
            options.batch_size = batch
            var label = String(t"trial {trial} batch {batch}")
            var want = _outcome(reads, options, label)
            var others = List[Int]()
            for k in range(10):
                if k not in turned:
                    others.append(k)
            var forward = want.reversed == turned
            assert_true(forward or want.reversed == others, String(t"{label}: turned {len(want.reversed)} reads"))
            var strand_truth = truth.copy() if forward else reverse_complement(truth)
            var d = distance(String(unsafe_from_utf8=want.parts[0]), String(unsafe_from_utf8=strand_truth))
            assert_true(d <= 15, String(t"{label}: unpolished consensus {d} edits from the truth"))
            for threads in [4, 8]:
                options.threads = threads
                _assert_same(_outcome(reads, options, label), want, String(t"{label} threads {threads}"))


def _failing_reads() -> List[List[UInt8]]:
    """Eight distinct 300-letter reads of one truth (substitutions only) but the sixth, one letter short: under a gap
    open of 3e8, past half the kernel's 32-bit sentinel, no alignment of it reaches the graph's end."""
    var truth = _random(300)
    var out = List[List[UInt8]]()
    for k in range(8):
        var read = truth.copy()
        read[10 + 30 * k] = UInt8(ord("A")) if read[10 + 30 * k] != UInt8(ord("A")) else UInt8(ord("C"))
        if k == 5:
            _ = read.pop(150)
        out.append(read^)
    return out^


def test_a_failing_read_raises_after_its_batch() raises:
    """Oracle: the kernel's contract (`no alignment reaches the graph's end` raises). The failing read is the sixth in
    input order, inside the first snapshot batch after the four-read warmup: `poa` raises at 1, 4 and 8 threads and in
    strict order; the same `PoaScratch` reused afterwards on good reads gives what a fresh one gives."""
    seed(29)
    var bad = _failing_reads()
    var anchors = List[Int](length=len(bad), fill=BOTH)
    var options = PoaOptions()
    options.seeded = False
    options.order = INPUT_ORDER
    options.scoring = Scoring(2, 4, 300_000_000, 1, 0, 0)
    options.check()
    var scratch = PoaScratch()
    var aligner = Aligner(warm=False)
    for batch in [1, 8]:
        for threads in [1, 4, 8]:
            options.batch_size = batch
            options.threads = threads
            var names = _names(len(bad))
            var seqs = bad.copy()
            with assert_raises(contains="no alignment reaches"):
                _ = poa_with_scratch(names, seqs, anchors, options, Graph(), scratch, aligner)
    var good = bad.copy()
    good[5] = good[4].copy()
    good[5][0] = UInt8(ord("G")) if good[5][0] != UInt8(ord("G")) else UInt8(ord("T"))
    var names = _names(len(good))
    var seqs = good.copy()
    var reused = poa_with_scratch(names, seqs, anchors, options, Graph(), scratch, aligner)
    var names2 = _names(len(good))
    var seqs2 = good.copy()
    var fresh = poa(names2, seqs2, anchors, options, Graph())
    assert_true(reused.graph.msa() == fresh.graph.msa())


def test_consensus_checks_its_input() raises:
    """Oracle: `consensus`'s docstring. It raises on anchors or strands not one per read, an anchor or strand outside
    its values, and options `ConsensusOptions.check` rejects."""
    var reads: List[List[UInt8]] = [List[UInt8]("ACGTACGT".as_bytes()), List[UInt8]("ACGTTCGT".as_bytes())]
    with assert_raises():
        _ = consensus(reads.copy(), [BOTH])
    with assert_raises():
        _ = consensus(reads.copy(), [BOTH, 7])
    with assert_raises():
        _ = consensus(reads.copy(), [BOTH, BOTH], [0, 5])
    with assert_raises():
        _ = consensus(reads.copy(), [BOTH, BOTH], [0])
    var options = ConsensusOptions()
    options.polish_rounds = -1
    with assert_raises():
        _ = consensus(reads.copy(), options=options)
    options = ConsensusOptions()
    options.two_lengths_db = nan[DType.float64]()
    with assert_raises():
        _ = consensus(reads.copy(), options=options)
    options = ConsensusOptions()
    options.poa.order = 99
    with assert_raises():
        _ = consensus(reads.copy(), options=options)
    options = ConsensusOptions()
    options.poa.batch_size = 0
    with assert_raises():
        _ = consensus(reads.copy(), options=options)


def test_consensus_drops_inside_reads_before_the_poa() raises:
    """Oracle: `consensus`'s docstring and a read set without them. Short reads anchored INSIDE change nothing:
    the consensus equals that of the same reads with the INSIDE ones removed."""
    seed(31)
    var truth = _random(800)
    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    var kept = List[List[UInt8]]()
    for k in range(8):
        var read: List[UInt8]
        if k % 3 == 2:
            read = _mutated(_slice(truth, 200, 500), 0.05)
            anchors.append(INSIDE)
        else:
            read = _mutated(truth, 0.05)
            anchors.append(BOTH)
            kept.append(read.copy())
        seqs.append(read^)
    assert_true(consensus(seqs^, anchors) == consensus(kept^))


def test_join_sides_recovers_the_truth_or_declines() raises:
    """Oracle: the truth the two sides were cut from. Sides of a random sequence overlapping by 200 letters or more
    (up to past `JOIN_ENDS`) join to the truth; overlapping by fewer, apart, or unrelated, `join_sides` declines
    (empty)."""
    seed(37)
    var aligner = Aligner(warm=False)
    var reach: List[Int] = [5000, 5000, 5000, 5000, 5000]
    for overlap in [200, 201, 250, 600, 1500, 2500, 3000]:
        var truth = _random(4000)
        var cut = 3500
        var left = _slice(truth, 0, cut)
        var right = _slice(truth, cut - overlap, len(truth))
        for threads in [1, 4]:
            assert_true(join_sides(aligner, left, right, reach, reach, threads) == truth, String(t"overlap {overlap}"))
    for overlap in [0, 50, 150, 199]:
        var truth = _random(3000)
        var left = _slice(truth, 0, 1500)
        var right = _slice(truth, 1500 - overlap, len(truth))
        assert_equal(len(join_sides(aligner, left, right, reach, reach)), 0, String(t"overlap {overlap}"))
    var truth = _random(3000)
    var left = _slice(truth, 0, 1200)
    var right = _slice(truth, 1500, len(truth))
    assert_equal(len(join_sides(aligner, left, right, reach, reach)), 0, "apart")
    assert_equal(len(join_sides(aligner, _random(1500), _random(1500), reach, reach)), 0, "unrelated")
    var empty = List[UInt8]()
    assert_equal(len(join_sides(aligner, left, empty, reach, reach)), 0, "empty right")
    assert_equal(len(join_sides(aligner, empty, right, reach, reach)), 0, "empty left")


def test_join_sides_declines_inside_identical_tandem_copies() raises:
    """Oracle: identical copies hide the copy number. Left ends and right starts inside an array of identical units
    (2 to 150 letters), the overlap all inside it: no letter tells how many copies lie between, so the join must
    decline."""
    seed(41)
    var aligner = Aligner(warm=False)
    var reach: List[Int] = [5000, 5000, 5000, 5000, 5000]
    for unit in [2, 3, 7, 12, 30, 61, 150]:
        var copies = max(8, 1500 // unit)
        var truth = _tandem(unit, copies, 0.0, 400)
        var array_end = 400 + unit * copies
        var left = _slice(truth, 0, array_end - 3 * unit - 1)
        var right = _slice(truth, 400 + 2 * unit + 3, len(truth))
        var joined = join_sides(aligner, left, right, reach, reach)
        assert_equal(len(joined), 0, String(t"unit {unit}: joined {len(joined)} letters, truth {len(truth)}"))


def test_join_sides_never_joins_at_a_wrong_copy() raises:
    """Oracle: the truth. Over tandem arrays of units 2 to 200 letters, copies 0 to 5% diverged, cut at random with
    overlaps of 200 to 1800 letters, `join_sides` gives the truth or declines, never another copy number."""
    seed(43)
    var aligner = Aligner(warm=False)
    var reach: List[Int] = [5000, 5000, 5000, 5000, 5000]
    var joined = 0
    var trials = 0
    for unit in [2, 5, 11, 24, 47, 90, 200]:
        for divergence in [0.0, 0.01, 0.05]:
            for _ in range(4):
                var copies = max(6, 1600 // unit)
                var truth = _tandem(unit, copies, divergence, 300)
                var n = len(truth)
                var left_end = Int(random_ui64(UInt64(n // 2), UInt64(n - 150)))
                var overlap = Int(random_ui64(200, UInt64(min(1800, left_end - 50))))
                var left = _slice(truth, 0, left_end)
                var right = _slice(truth, left_end - overlap, n)
                var got = join_sides(aligner, left, right, reach, reach, 4)
                trials += 1
                if len(got) > 0:
                    joined += 1
                    assert_true(
                        got == truth,
                        String(t"unit {unit} divergence {divergence}: joined {len(got)} letters, truth {n}"),
                    )
    print(t"tandem joins: {joined} of {trials} joined, all to the truth")


def test_read_reach_of_exact_reads_is_their_length() raises:
    """Oracle: error-free reads. Prefixes (from the left) and suffixes (from the right) of one sequence, fused along
    its path: each read reaches exactly its own length along it."""
    seed(47)
    var truth = _random(500)
    for from_left in [True, False]:
        var graph = Graph()
        _ = graph.add("truth", Span(truth))
        var consensus_path = List[Int]()
        for node in graph.paths[0]:
            consensus_path.append(Int(node))
        var paths = List[Int]()
        var lengths = List[Int]()
        for _ in range(12):
            var length = Int(random_ui64(1, 500))
            var start = 0 if from_left else 500 - length
            var aligned = List[Int]()
            for i in range(start, start + length):
                aligned.append(consensus_path[i])
            paths.append(graph.fuse_nodes("r", Span(truth)[start : start + length], aligned))
            lengths.append(length)
        assert_true(read_reach(graph, consensus_path, paths, from_left) == lengths)


def test_read_reach_matches_brute_force_on_noisy_graphs() raises:
    """Oracle: a brute-force reach. For each read, the furthest consensus position (from the anchored end) whose node
    shares a column with any of the read's nodes, over every pair of nodes; on POA graphs of noisy one-sided reads."""
    seed(53)
    for from_left in [True, False]:
        for _ in range(3):
            var reads = _read_set(_random(900), LEFT_ONLY if from_left else RIGHT_ONLY, 0.08)
            var names = _names(len(reads.seqs))
            var seqs = reads.seqs.copy()
            var made = poa(names, seqs, reads.anchors, PoaOptions(), Graph())
            var backbone = List[Int]()
            for node in made.graph.paths[0]:
                backbone.append(Int(node))
            var paths = List[Int]()
            for p in range(1, len(made.graph.paths)):
                paths.append(p)
            var got = read_reach(made.graph, backbone, paths, from_left)
            for i in range(len(paths)):
                var want = 0
                for k in range(len(backbone)):
                    for node in made.graph.paths[paths[i]]:
                        if made.graph.columns[Int(node)] == made.graph.columns[backbone[k]]:
                            want = max(want, k + 1 if from_left else len(backbone) - k)
                assert_equal(got[i], want, String(t"path {paths[i]}"))


def test_trim_consensus_matches_brute_force() raises:
    """Oracle: the definition, brute force. The kept length is the longest L (at most the consensus's) that at least
    min(least, reads) reads reach; kept from the anchored end; nothing cut when least <= 0 or no reads."""
    seed(59)
    for _ in range(400):
        var length = Int(random_ui64(0, 40))
        var consensus = _random(length)
        var reach = List[Int]()
        for _ in range(Int(random_ui64(0, 9))):
            reach.append(Int(random_ui64(0, 50)))
        var least = Int(random_ui64(0, 7)) - 1
        for from_left in [True, False]:
            var want = consensus.copy()
            if least > 0 and len(reach) > 0:
                var need = min(least, len(reach))
                var kept = 0
                for cut in range(length + 1):
                    var reaching = 0
                    for r in reach:
                        if r >= cut:
                            reaching += 1
                    if reaching >= need:
                        kept = cut
                want = _slice(consensus, 0, kept) if from_left else _slice(consensus, length - kept, length)
            var got = consensus.copy()
            trim_consensus(got, reach, least, from_left)
            assert_true(got == want, String(t"length {length} least {least} from_left {from_left}"))


def test_repeat_period_within_its_tolerance_and_zero_on_random() raises:
    """Oracle: perfect tandem arrays of known unit p (2 to 300) and random sequences. On an array the returned period
    r has p within its tolerance window, |r - p| <= max(1, r // 20); on random sequence (no 8-mer recurring at one
    distance 30% of the time) it is 0. (That it is exactly p is open: docs/refactor.md.)."""
    seed(61)
    for p in [2, 3, 4, 5, 9, 16, 27, 40, 63, 100, 160, 250, 300]:
        var unit = _random(p)
        var array = List[UInt8]()
        while len(array) < max(6 * p, 300):
            array.extend(unit.copy())
        var r = repeat_period(array, 0, len(array))
        assert_true(r > 0 and abs(r - p) <= max(1, r // 20), String(t"unit {p}: period {r}"))
    for length in [16, 100, 400, 2000]:
        var rand = _random(length)
        assert_equal(repeat_period(rand, 0, length), 0, String(t"random {length}"))


def test_ends_checked_follows_the_ends_that_agree() raises:
    """Oracle: reads built with known end agreement. A spanning read whose first 100 letters are another
    sequence's is a RIGHT read; whose last 100 are, a LEFT read; both, a stray; neither, BOTH. One-sided reads keep
    their anchors. The same at 4 threads."""
    seed(67)
    var truth = _random(1500)
    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    for _ in range(6):
        seqs.append(_mutated(_slice(truth, 0, 900), 0.02))
        anchors.append(LEFT)
        seqs.append(_mutated(_slice(truth, 600, 1500), 0.02))
        anchors.append(RIGHT)
    var first = len(seqs)
    for k in range(4):
        var read = _mutated(truth, 0.02)
        if k == 1 or k == 3:
            var head = _random(150)
            for i in range(150):
                read[i] = head[i]
        if k == 2 or k == 3:
            var tail = _random(150)
            for i in range(150):
                read[len(read) - 150 + i] = tail[i]
        seqs.append(read^)
        anchors.append(BOTH)
    for threads in [1, 4]:
        var aligner = Aligner(warm=False)
        var got = ends_checked(aligner, seqs, anchors, threads)
        for k in range(first):
            assert_equal(got[k], anchors[k])
        assert_equal(got[first], BOTH)
        assert_equal(got[first + 1], RIGHT)
        assert_equal(got[first + 2], LEFT)
        assert_equal(got[first + 3], _STRAY)


def test_build_side_threads_agree_and_finish() raises:
    """Oracle: the result at 1 thread. Two sides and no spanning read, at 2, 3, 5, 8 and 16 threads (the 2-worker
    spread of `build_side`, each side's own nested spread inside), strict and in batches: identical MSA and consensus,
    and every call returns (`run.sh` would hang otherwise)."""
    seed(71)
    for shape in [JOINED, APART]:
        for kind in range(2):
            var reads = _read_set(_truth(kind), shape, 0.06)
            for batch in [1, 8]:
                var options = PoaOptions()
                options.batch_size = batch
                var label = String(t"shape {shape} kind {kind} batch {batch}")
                var want = _outcome(reads, options, label)
                for threads in [2, 3, 5, 8, 16]:
                    options.threads = threads
                    _assert_same(_outcome(reads, options, label), want, String(t"{label} threads {threads}"))


def _cigar_cost(cigar: String, consensus: Span[UInt8, _], query: Span[UInt8, _], s: Scoring) raises -> Int:
    """A CIGAR's cost from the scoring alone, doubled as `alignment_costs` states it: 2 (mismatch + match) a
    mismatch, a run of k gap letters the cheaper of 2 open + k (2 extend + match) over its two pieces; every `=`
    checked to match and every `X` to differ."""
    var cost = 0
    var i = 0
    var j = 0
    var count = 0
    var per = Int(s.match_score)
    for ch in cigar.as_bytes():
        if ch >= 48 and ch <= 57:
            count = count * 10 + Int(ch - 48)
            continue
        var k = count if count > 0 else 1
        count = 0
        if ch == UInt8(ord("=")) or ch == UInt8(ord("X")):
            for _ in range(k):
                assert_equal(consensus[i] == query[j], ch == UInt8(ord("=")))
                if ch == UInt8(ord("X")):
                    cost += 2 * (Int(s.mismatch) + per)
                i += 1
                j += 1
        else:
            var gap = 2 * Int(s.open1) + k * (2 * Int(s.extend1) + per)
            if s.convex():
                gap = min(gap, 2 * Int(s.open2) + k * (2 * Int(s.extend2) + per))
            cost += gap
            if ch == UInt8(ord("I")):
                j += k
            else:
                assert_equal(ch, UInt8(ord("D")))
                i += k
    assert_equal(i, len(consensus))
    assert_equal(j, len(query))
    return cost


def test_placement_cost_cigar_and_margin() raises:
    """Oracle: the CIGAR replayed under the scoring's doubled costs (`_cigar_cost`), and brute force over the clusters.
    A read placed in a given cluster or the cheapest has a CIGAR spelling its read span against its consensus span,
    a cost equal to the CIGAR's own, and (no cluster given) the cluster and margin a scan over every cluster gives.
    Spanning reads (whole spans) and inside reads, under the default (two-piece) and an affine scoring."""
    seed(79)
    var aligner = Aligner(warm=False)
    for scoring in [Scoring(), Scoring(2, 4, 4, 2, 0, 0)]:
        var costs = alignment_costs(scoring)
        var base = _random(400)
        var made = List[List[UInt8]]()
        for _ in range(3):
            made.append(_mutated(base, 0.06))
        for trial in range(12):
            var anchor = BOTH if trial % 2 == 0 else INSIDE
            var source = made[trial % 3].copy()
            var read = _mutated(source.copy() if anchor == BOTH else _slice(source, 100, 300), 0.04)
            var each = List[Int]()
            for c in range(len(made)):
                var p = _place_one(aligner, made, read, c, anchor, costs)
                assert_equal(p.cluster, c)
                assert_equal(p.margin, 0)
                if anchor == BOTH:
                    assert_equal(p.consensus_start, 0)
                    assert_equal(p.consensus_end, len(made[c]))
                    assert_equal(p.read_start, 0)
                    assert_equal(p.read_end, len(read))
                var spelled = _cigar_cost(
                    p.cigar,
                    Span(made[c])[p.consensus_start : p.consensus_end],
                    Span(read)[p.read_start : p.read_end],
                    scoring,
                )
                assert_equal(p.cost, spelled)
                each.append(p.cost)
            var free = _place_one(aligner, made, read, -1, anchor, costs)
            var best = 0
            for c in range(1, len(each)):
                if each[c] < each[best]:
                    best = c
            var second = Int.max
            for c in range(len(each)):
                if c != best:
                    second = min(second, each[c])
            assert_equal(free.cluster, best)
            assert_equal(free.cost, each[best])
            assert_equal(free.margin, second - each[best])


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
