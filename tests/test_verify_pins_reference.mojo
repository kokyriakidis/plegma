"""Stage oracles for seeding, chaining, pins, pinned alignment and the reference MSA (`plegma/seeds.mojo`,
`chain.mojo`, `pins.mojo`, `pinned.mojo`, `reference.mojo`). Each test checks a stage against something the code
under test did not compute: minimap2 2.31's own chains and pins (a fixture written by
`experiments/validate/pins_parity.py`), karan's exact optimum (itself checked against a two-piece DP written here),
the kernel's full unbanded DP, or a property that follows from the definitions."""

from std.testing import TestSuite, assert_equal, assert_true

from karan import Aligner, Costs, Mode
from karan.common import spread

from checks import rescored
from plegma.chain import primary_chain
from plegma.graph import Graph
from plegma.kernel import BOTH, GLOBAL, LEFT, RIGHT, Scoring, Topology, Workspace, align_to_graph
from plegma.pinned import WindowScratch, align_pinned, compute_pin_anchors
from plegma.pins import pinned_pairing, pinned_pairing_with_index, pins, pins_in_context
from plegma.poa import PoaOptions, poa
from plegma.reference import on_reference
from plegma.seeds import POSITION_BITS, TANDEM, ReferenceIndex, Seed, _key, _seed_of

comptime GAP = UInt8(ord("-"))


def _asm5() raises -> Costs:
    return Costs.two_piece(40, 78, 7, 162, 3)


def _rng_seq(seed: UInt64, length: Int) -> List[UInt8]:
    comptime ALPH = "ACGT"
    var s = seed
    var out = List[UInt8](capacity=length)
    for _ in range(length):
        s = s * 6364136223846793005 + 1442695040888963407
        out.append(ALPH.as_bytes()[Int((s >> 33) & 3)])
    return out^


def _mutate(seq: List[UInt8], seed: UInt64, rate_per_mille: Int) -> List[UInt8]:
    """`seq` with substitutions, deletions and insertions, each `rate_per_mille` / 3000 of its letters."""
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


def _slice(s: List[UInt8], a: Int, b: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=b - a)
    for i in range(a, b):
        out.append(s[i])
    return out^


def _cat(a: List[UInt8], b: List[UInt8], c: List[UInt8]) -> List[UInt8]:
    var out = a.copy()
    out.extend(b.copy())
    out.extend(c.copy())
    return out^


def _array(unit: List[UInt8], copies: Int, seed: UInt64, rate_per_mille: Int) -> List[UInt8]:
    """`copies` copies of `unit`, each mutated on its own."""
    var out = List[UInt8]()
    for k in range(copies):
        out.extend(_mutate(unit, seed + UInt64(k), rate_per_mille))
    return out^


def _gap(k: Int, costs: Costs) -> Int:
    """A gap of `k` letters at two-piece `costs`: min(opening + k extension, opening2 + k extension2)."""
    return min(costs.opening + k * costs.extension, costs.opening2 + k * costs.extension2)


def _gap(k: Int) -> Int:
    """asm5's gap of `k` letters as a cost: min(78 + 7k, 162 + 3k)."""
    return min(78 + 7 * k, 162 + 3 * k)


def _rows_cost(ref_row: List[UInt8], row: List[UInt8], costs: Costs) -> Int:
    """The cost at two-piece `costs` of the pairwise alignment two MSA rows induce (columns gapped in both
    dropped): `mismatch` a mismatch, each run of letters facing gaps one gap."""
    var total = 0
    var run = 0
    var run_kind = 0
    for c in range(len(ref_row)):
        var a = ref_row[c] != GAP
        var b = row[c] != GAP
        if not a and not b:
            continue
        var kind = 0 if a and b else (1 if a else 2)
        if kind != run_kind and run > 0:
            total += _gap(run, costs)
            run = 0
        run_kind = kind
        if kind == 0:
            if ref_row[c] != row[c]:
                total += costs.mismatch
        else:
            run += 1
    if run > 0:
        total += _gap(run, costs)
    return total


def _pairing_cost(pairing: List[Int], reference: List[UInt8], query: List[UInt8]) -> Int:
    """The cost at asm5's costs of the global alignment `pairing` gives `query` against `reference` (each query
    letter's reference letter, -1 inserted)."""
    var total = 0
    var inserted = 0
    var next_ref = 0
    for j in range(len(pairing)):
        var p = pairing[j]
        if p < 0:
            inserted += 1
            continue
        if inserted > 0:
            total += _gap(inserted)
            inserted = 0
        if p > next_ref:
            total += _gap(p - next_ref)
        if reference[p] != query[j]:
            total += 40
        next_ref = p + 1
    if inserted > 0:
        total += _gap(inserted)
    if len(reference) > next_ref:
        total += _gap(len(reference) - next_ref)
    return total


def _dp_cost(a: List[UInt8], b: List[UInt8]) -> Int:
    """The least global alignment cost of `a` against `b` at asm5's costs, by a two-piece Gotoh DP over every cell:
    H the best ending anywhere, E1/E2 ending in a gap in `a` (letters of `b` alone) per piece, F1/F2 in `b`."""
    comptime INF = 1 << 40
    var n = len(a)
    var m = len(b)
    var w = m + 1
    var h = List[Int](length=(n + 1) * w, fill=INF)
    var e1 = List[Int](length=(n + 1) * w, fill=INF)
    var e2 = List[Int](length=(n + 1) * w, fill=INF)
    var f1 = List[Int](length=(n + 1) * w, fill=INF)
    var f2 = List[Int](length=(n + 1) * w, fill=INF)
    h[0] = 0
    for i in range(n + 1):
        for j in range(m + 1):
            var at = i * w + j
            if j > 0:
                e1[at] = min(h[at - 1] + 78 + 7, e1[at - 1] + 7)
                e2[at] = min(h[at - 1] + 162 + 3, e2[at - 1] + 3)
            if i > 0:
                f1[at] = min(h[at - w] + 78 + 7, f1[at - w] + 7)
                f2[at] = min(h[at - w] + 162 + 3, f2[at - w] + 3)
            var best = h[at]
            if i > 0 and j > 0:
                best = min(best, h[at - w - 1] + (0 if a[i - 1] == b[j - 1] else 40))
            best = min(best, min(min(e1[at], e2[at]), min(f1[at], f2[at])))
            h[at] = best
    return h[n * w + m]


def _optimum(mut aligner: Aligner, reference: List[UInt8], query: List[UInt8], costs: Costs) raises -> Int:
    return aligner.align(Span(reference), Span(query), costs, Mode.GLOBAL, max_memory=2 << 30).cost


def _ungapped(row: List[UInt8]) -> List[UInt8]:
    var out = List[UInt8]()
    for x in row:
        if x != GAP:
            out.append(x)
    return out^


def _pairs(text: String) raises -> Tuple[List[Int], List[Int]]:
    """`a,b;a,b;...` as its two columns."""
    var first = List[Int]()
    var second = List[Int]()
    for item in text.split(";"):
        if item.byte_length() == 0:
            continue
        var xy = item.split(",")
        first.append(Int(xy[0]))
        second.append(Int(xy[1]))
    return (first^, second^)


def test_chain_pins_and_pinned_cost_equal_minimap2_2_31() raises:
    """Oracle: minimap2 2.31 itself (`-cx asm5 -z200000,10000 -r2k`, dipcall's), built with a print of its gap-fill
    points in mm_align1 (`experiments/validate/pins_parity.py`, which wrote the fixture): over flank + pair +
    flank, two cases each of random pairs, scattered indels, short and long tandem arrays with copy-number changes,
    segmental duplications, minimizers occurring past 50 times, 2.5-15 kb deletions and 2.5-11 kb insertions,
    inversions and query-side duplications. `primary_chain` is minimap2's best chain (CN 0), `pins` its gap-fill
    points, and `pinned_pairing`'s alignment costs what minimap2's CIGAR costs at asm5's costs."""
    var aligner = Aligner(warm=False)
    var cases = 0
    with open("tests/data/pins_reference/minimap2_2.31.tsv", "r") as f:
        for line in f.read().split("\n"):
            if line.byte_length() == 0:
                continue
            var parts = line.split("\t")
            var name = String(parts[0])
            var left = List[UInt8](parts[1].as_bytes())
            var reference = List[UInt8](parts[2].as_bytes())
            var right = List[UInt8](parts[3].as_bytes())
            var query = List[UInt8](parts[4].as_bytes())
            var chain = _pairs(String(parts[5]))
            var mm_pins = _pairs(String(parts[6]))
            var mm_cost = Int(parts[7])
            var whole_ref = _cat(left, reference, right)
            var whole_query = _cat(left, query, right)
            var mine = primary_chain(whole_ref, whole_query)
            assert_equal(len(mine), len(chain[0]), String(t"{name}: chain length"))
            for i in range(len(mine)):
                assert_equal(mine[i].x, chain[0][i], String(t"{name}: chain anchor {i}"))
                assert_equal(mine[i].q, chain[1][i], String(t"{name}: chain anchor {i}"))
            var found = pins(whole_ref, whole_query)
            assert_equal(found.r, mm_pins[0], String(t"{name}: pins (reference)"))
            assert_equal(found.q, mm_pins[1], String(t"{name}: pins (query)"))
            var pairing = pinned_pairing(aligner, reference, query, left, right, _asm5())
            assert_equal(_pairing_cost(pairing, reference, query), mm_cost, String(t"{name}: CIGAR cost"))
            var index = ReferenceIndex(whole_ref)
            assert_true(
                pinned_pairing_with_index(aligner, index, reference, query, left, right, _asm5(), threads=8) == pairing
            )
            cases += 1
    assert_equal(cases, 20)


def test_karan_optimum_equals_a_two_piece_dp() raises:
    """Oracle: a two-piece Gotoh DP over every cell, written here (`_dp_cost`). karan, the oracle of the tests
    below, gives the same least cost at asm5's costs on random, mutated and tandem pairs."""
    var aligner = Aligner(warm=False)
    for case_id in range(24):
        var a = _rng_seq(UInt64(500 + case_id), 60 + 9 * case_id)
        var b: List[UInt8]
        if case_id % 3 == 0:
            b = _mutate(a, UInt64(600 + case_id), 60)
        elif case_id % 3 == 1:
            var unit = _rng_seq(UInt64(700 + case_id), 3 + case_id % 7)
            a = _cat(_rng_seq(UInt64(1), 40), _array(unit, 20, UInt64(case_id), 0), _rng_seq(UInt64(2), 40))
            b = _cat(_rng_seq(UInt64(1), 40), _array(unit, 11 + case_id % 13, UInt64(case_id), 30), _rng_seq(2, 40))
        else:
            b = _rng_seq(UInt64(800 + case_id), 40 + 11 * case_id)
        assert_equal(_optimum(aligner, a, b, _asm5()), _dp_cost(a, b), String(t"case {case_id}"))


def _reference_family(seed: UInt64) -> List[List[UInt8]]:
    """A reference and sequences against it: point changes, short and 60-300 letter deletions, insertions differing
    at one place (so the insertion slot is sub-aligned), and copy-number changes in a 31-letter tandem array."""
    var unit = _rng_seq(seed + 1, 31)
    var left = _rng_seq(seed + 2, 700)
    var right = _rng_seq(seed + 3, 700)
    var reference = _cat(left, _array(unit, 12, seed + 4, 0), right)
    var seqs = List[List[UInt8]]()
    seqs.append(reference.copy())
    for k in range(4):
        seqs.append(_mutate(reference, seed + 10 + UInt64(k), 9))
    for k in range(4):
        var at = 200 + 37 * k
        seqs.append(_cat(_slice(reference, 0, at), List[UInt8](), _slice(reference, at + 60 + 80 * k, len(reference))))
    for k in range(5):
        var inserted = _rng_seq(seed + 20 + UInt64(k % 3), 12 + 9 * k)
        seqs.append(_cat(_slice(reference, 0, 1000), inserted, _slice(reference, 1000, len(reference))))
    for copies in [5, 9, 15, 19]:
        seqs.append(_cat(left, _array(unit, copies, seed + UInt64(copies), 10), right))
    return seqs^


def test_on_reference_exact_pairs_cost_the_optimum() raises:
    """Oracle: karan's exact optimum at asm5's costs (checked above against a DP of its own). Without flanks and
    without a fallback every sequence's alignment to the reference, as its MSA row and the reference's induce it,
    costs exactly the optimum (the columns, insertion slots and their sub-alignments change no pair); every row
    spells its sequence; 1, 4 and 8 threads give the same rows."""
    var aligner = Aligner(warm=False)
    for family in range(3):
        var seqs = _reference_family(UInt64(1000 * (family + 1)))
        var rows = on_reference(seqs, _asm5())
        for threads in [4, 8]:
            assert_true(on_reference(seqs, _asm5(), threads=threads) == rows, String(t"{threads} threads"))
        for k in range(len(seqs)):
            assert_true(_ungapped(rows[k]) == seqs[k])
            assert_equal(len(rows[k]), len(rows[0]))
            var opt = _optimum(aligner, seqs[0], seqs[k], _asm5())
            assert_equal(_rows_cost(rows[0], rows[k], _asm5()), opt, String(t"family {family} sequence {k}"))


def test_on_reference_fallback_pairs_cost_the_fallback_optimum() raises:
    """Oracle: karan's exact optimum at each cost set. Reads of one sequence at 12% error trigger the fallback:
    each pair then costs the optimum at pgrealign's costs (24, 16, 12, 96, 5) or, if it was not replaced, at
    asm5's; at least one is the fallback's and no longer asm5's optimum. 1, 4 and 8 threads agree."""
    var fallback = Costs.two_piece(24, 16, 12, 96, 5)
    var truth = _rng_seq(4242, 600)
    var seqs = List[List[UInt8]]()
    for k in range(7):
        seqs.append(_mutate(truth, UInt64(4300 + k), 360))
    var rows = on_reference(seqs, _asm5(), fallback=fallback)
    for threads in [4, 8]:
        assert_true(on_reference(seqs, _asm5(), threads=threads, fallback=fallback) == rows)
    var aligner = Aligner(warm=False)
    var refallen = 0
    for k in range(1, len(seqs)):
        assert_true(_ungapped(rows[k]) == seqs[k])
        var at_asm5 = _rows_cost(rows[0], rows[k], _asm5()) == _optimum(aligner, seqs[0], seqs[k], _asm5())
        var at_fallback = _rows_cost(rows[0], rows[k], fallback) == _optimum(aligner, seqs[0], seqs[k], fallback)
        assert_true(at_asm5 or at_fallback, String(t"sequence {k}: neither cost set's optimum"))
        if at_fallback and not at_asm5:
            refallen += 1
    assert_true(refallen > 0)


def test_on_reference_pinned_pairs_cost_at_least_the_optimum() raises:
    """Oracle: karan's exact optimum of each sequence against the reference alone. Pinned with flanks, a pair
    costs no less than the optimum (pins only take alignments away); it equals the optimum on simple variants
    (how often, and the loss elsewhere, printed); every row spells its sequence; 1, 4 and 8 threads agree."""
    var aligner = Aligner(warm=False)
    var flanks = List[List[UInt8]]()
    flanks.append(_rng_seq(77, 1500))
    flanks.append(_rng_seq(78, 1500))
    var pairs = 0
    var losing = 0
    var worst = 0
    var lost = 0
    for family in range(4):
        var seqs = _reference_family(UInt64(5000 * (family + 1)))
        if family == 3:
            # Near-identical copies: a 900-letter duplication of 0.5% divergence, deleted or added in a copy.
            var a = _rng_seq(91, 900)
            var x = _rng_seq(92, 500)
            var a2 = _mutate(a, 93, 15)
            seqs = List[List[UInt8]]()
            seqs.append(_cat(a, x, a2))
            seqs.append(_cat(a, List[UInt8](), a2))
            seqs.append(_cat(a, a2, _cat(x, a2, a2)))
            seqs.append(_cat(a, x, _cat(a2, x, a2)))
            seqs.append(_cat(_mutate(a, 94, 6), x, a))
        var rows = on_reference(seqs, _asm5(), flanks=flanks)
        for threads in [4, 8]:
            assert_true(on_reference(seqs, _asm5(), threads=threads, flanks=flanks) == rows)
        for k in range(1, len(seqs)):
            assert_true(_ungapped(rows[k]) == seqs[k])
            var got = _rows_cost(rows[0], rows[k], _asm5())
            var opt = _optimum(aligner, seqs[0], seqs[k], _asm5())
            assert_true(got >= opt, String(t"family {family} sequence {k}: {got} under the optimum {opt}"))
            pairs += 1
            if got > opt:
                losing += 1
                lost += got - opt
                worst = max(worst, got - opt)
    print(t"pinned on_reference: {losing} of {pairs} pairs over the optimum, {lost} in all, at most {worst}")


def _repeat_case(kind: Int, seed: UInt64) -> List[List[UInt8]]:
    """Sequences of one repetitive locus, the first the graph's start: `kind` 0-7 a tandem array of unit length
    3, 7, 15, 19, 25, 40, 100 or 300 between unique flanks with copy-number changes; 8 near-identical copies."""
    var left = _rng_seq(seed + 1, 300)
    var right = _rng_seq(seed + 2, 300)
    var seqs = List[List[UInt8]]()
    if kind < 8:
        var unit_len = [3, 7, 15, 19, 25, 40, 100, 300][kind]
        var unit = _rng_seq(seed + 3, unit_len)
        var copies = max(4, 1000 // unit_len)
        for k in range(4):
            var c = copies + [0, -1, 2, -3][k] * max(1, copies // 10)
            seqs.append(_mutate(_cat(left, _array(unit, c, seed + 4, 3), right), seed + 10 + UInt64(k), 15))
    else:
        var a = _rng_seq(seed + 5, 700)
        var x = _rng_seq(seed + 6, 250)
        var a2 = _mutate(a, seed + 7, 9)
        for k in range(4):
            var body = _cat(a, x, a2) if k % 2 == 0 else _cat(a, a2, List[UInt8]())
            if k == 3:
                body = _cat(a, x, _cat(a2, x, a2))
            seqs.append(_mutate(_cat(left, body, right), seed + 20 + UInt64(k), 15))
    return seqs^


def test_align_pinned_against_the_full_dp_on_repeats() raises:
    """Oracle: the kernel's full unbanded DP (`align_to_graph`, band -1) and `checks.rescored` (the path's score from
    the scoring alone). On tandem arrays (units 3-300 letters, copy-number changes) and near-identical copies, each
    read pinned into the graph so far: its reported score is at most its own path's, which is at most the optimum;
    1, 4 and 8 threads give the same alignment. How often and by how much pinning loses is printed per family."""
    for kind in range(9):
        var seqs = _repeat_case(kind, UInt64(31 * (kind + 1)))
        var graph = Graph()
        _ = graph.add("s0", Span(seqs[0]))
        var scratch = WindowScratch()
        var workspace = Workspace()
        var row_of = List[Int]()
        var losing = 0
        var worst = 0
        var lost = 0
        var under = 0
        for k in range(1, len(seqs)):
            var topology = Topology(graph)
            row_of.resize(len(graph), -1)
            var found = align_pinned(graph, topology, seqs[k], Scoring(), 10, 0.01, row_of, scratch, workspace)
            for threads in [4, 8]:
                var again = align_pinned(
                    graph, topology, seqs[k], Scoring(), 10, 0.01, row_of, scratch, workspace, threads=threads
                )
                assert_equal(again.score, found.score)
                assert_true(again.nodes == found.nodes)
            var own = rescored(graph, Span(seqs[k]), found.nodes, Scoring())
            var best = align_to_graph(graph, topology, Span(seqs[k]), Scoring(), GLOBAL, -1).score
            assert_true(found.score <= own, String(t"kind {kind} read {k}: reported {found.score} over {own}"))
            assert_true(own <= best, String(t"kind {kind} read {k}: path {own} over the optimum {best}"))
            under += own - found.score
            if own < best:
                losing += 1
                lost += best - own
                worst = max(worst, best - own)
            _ = graph.fuse_nodes(String(t"s{k}"), Span(seqs[k]), found.nodes)
        print(
            t"repeat kind {kind}: {losing} of {len(seqs) - 1} reads under the full DP, {lost} in all, at most"
            t" {worst}; reported under own path by {under}"
        )


def test_pins_strictly_increase_and_context_crop_is_a_shift() raises:
    """Oracle: the definitions. A chain's anchors advance on both sequences (minimap2's chaining takes a predecessor
    only of lower reference and query end), so the pins, its anchors less half a k-mer, strictly increase on both;
    `pins_in_context` is then `pins` of the concatenations shifted by the left flank and cut to the pair, so the
    `>=` in its crop (where its docstring says past) never meets an equal pin."""
    var left = _rng_seq(61, 1500)
    var right = _rng_seq(62, 1500)
    for case_id in range(16):
        var reference: List[UInt8]
        var query: List[UInt8]
        if case_id % 4 == 0:
            reference = _rng_seq(UInt64(6300 + case_id), 3000)
            query = _mutate(reference, UInt64(6400 + case_id), 30)
        else:
            var unit = _rng_seq(UInt64(6500 + case_id), [5, 19, 60, 200][case_id % 4])
            reference = _array(unit, 2400 // len(unit), UInt64(case_id), 5)
            query = _array(unit, 2400 // len(unit) - 1 - case_id % 3, UInt64(case_id + 7), 5)
        var chain = primary_chain(_cat(left, reference, right), _cat(left, query, right))
        for i in range(1, len(chain)):
            assert_true(chain[i].x > chain[i - 1].x and chain[i].q > chain[i - 1].q)
        var whole = pins(_cat(left, reference, right), _cat(left, query, right))
        var r = List[Int]()
        var q = List[Int]()
        for m in range(len(whole.r)):
            if m > 0:
                assert_true(whole.r[m] > whole.r[m - 1] and whole.q[m] > whole.q[m - 1])
            var rr = whole.r[m] - len(left)
            var qq = whole.q[m] - len(left)
            if 0 < rr < len(reference) and 0 < qq < len(query):
                r.append(rr)
                q.append(qq)
        var cropped = pins_in_context(reference, query, left, right)
        assert_equal(cropped.r, r)
        assert_equal(cropped.q, q)


def test_seed_positions_at_the_2_25_boundary() raises:
    """Oracle: the definitions. The sort key holds a query end of 2^25 - 1 letters, a reference end of 2^30 - 1, a
    span of 255 and the tandem flag, and gives them back; past them the pins stop: a reference of 2^25 - 1
    letters is pinned to a query copied from its last letters at the copy's offset, one of 2^25 letters is not
    pinned at all (no seed's position wraps into a wrong pin), and no pin anchor is computed there either."""
    var top = (1 << POSITION_BITS) - 1
    for seed in [Seed(x=(1 << 30) - 1, q=top, span=255, flags=TANDEM), Seed(x=0, q=0, span=19, flags=0)]:
        var back = _seed_of(_key(seed))
        assert_equal(back.x, seed.x)
        assert_equal(back.q, seed.q)
        assert_equal(back.span, seed.span)
        assert_equal(back.flags, seed.flags)
    var reference = _rng_seq(2525, top)
    var query = _mutate(_slice(reference, top - 3000, top), 2526, 6)
    var found = pins(reference, query)
    assert_true(len(found.r) > 3)
    for m in range(len(found.r)):
        var off = found.r[m] - found.q[m] - (top - 3000)
        assert_true(off >= -10 and off <= 10, String(t"pin {found.r[m]},{found.q[m]} off its copy by {off}"))
    reference.append(UInt8(ord("A")))
    assert_equal(len(pins(reference, query).r), 0)
    var index = ReferenceIndex(query)
    assert_equal(len(compute_pin_anchors(query, index, reference).anchor_r), 0)


def _one_sided(threads: Int, seed: UInt64) raises -> List[List[UInt8]]:
    """The two consensus sides of left- and right-anchored reads, no read spanning (`poa`'s `build_side`)."""
    var truth = _rng_seq(seed, 6000)
    var names = List[String]()
    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    for k in range(8):
        names.append(String(t"l{k}"))
        seqs.append(_mutate(_slice(truth, 0, 3400 + 40 * k), seed * 100 + UInt64(k), 20))
        anchors.append(LEFT)
        names.append(String(t"r{k}"))
        seqs.append(_mutate(_slice(truth, 2600 - 40 * k, 6000), seed * 100 + 50 + UInt64(k), 20))
        anchors.append(RIGHT)
    var options = PoaOptions()
    options.threads = threads
    return poa(names, seqs, anchors, options, Graph()).consensus.copy()


def test_threads_1_4_8_give_the_same_pinned_results() raises:
    """Oracle: the 1-thread result. Every place these stages take threads gives the same result on 4 and 8:
    `pinned_pairing`'s windows, `poa`'s pinned reads (speculative pin prefetch) and mini-batches, and the two
    sides of a one-directional assembly built at once (`build_side`'s spread around `align_pinned`'s)."""
    var left = _rng_seq(81, 1500)
    var right = _rng_seq(82, 1500)
    var reference = _rng_seq(83, 6000)
    var query = _mutate(reference, 84, 30)
    var aligner = Aligner(warm=False)
    var one = pinned_pairing(aligner, reference, query, left, right, _asm5())
    for threads in [4, 8]:
        assert_true(pinned_pairing(aligner, reference, query, left, right, _asm5(), threads=threads) == one)
    var truth = _rng_seq(85, 2500)
    var names = List[String]()
    var reads = List[List[UInt8]]()
    var anchors = List[Int]()
    for k in range(14):
        names.append(String(t"s{k}"))
        reads.append(_mutate(truth, UInt64(860 + k), 30))
        anchors.append(BOTH)
    for batch in [1, 6]:
        var options = PoaOptions()
        options.batch_size = batch
        var base = poa(names, reads, anchors, options, Graph()).graph.msa()
        for threads in [4, 8]:
            options.threads = threads
            assert_true(poa(names, reads, anchors, options, Graph()).graph.msa() == base, String(t"batch {batch}"))
    for seed in [7, 8]:
        var base = _one_sided(1, UInt64(seed))
        assert_true(len(base) > 0)
        for threads in [4, 8]:
            assert_true(_one_sided(threads, UInt64(seed)) == base, String(t"one-sided, {threads} threads"))


def test_nested_spread_finishes_and_matches() raises:
    """Oracle: the serial result. `reference.mojo` keeps its pinned pairs to one thread each to avoid nested
    `spread` "oversubscription/deadlock", while `poa`'s `build_side` nests `align_pinned`'s spread in its own: ten
    workers each running `align_pinned` and a pinned `on_reference` on ten threads finish, with the serial
    results."""
    var truth = _rng_seq(901, 5000)
    var graph = Graph()
    _ = graph.add("s0", Span(truth))
    var topology = Topology(graph)
    var queries = List[List[UInt8]]()
    for k in range(10):
        queries.append(_mutate(truth, UInt64(910 + k), 30))
    var serial = List[Int]()
    for k in range(10):
        var row_of = List[Int](length=len(graph), fill=-1)
        var scratch = WindowScratch()
        var ws = Workspace()
        serial.append(align_pinned(graph, topology, queries[k], Scoring(), 10, 0.01, row_of, scratch, ws).score)
    var seqs = List[List[UInt8]]()
    seqs.append(truth.copy())
    for q in queries:
        seqs.append(q.copy())
    var flanks = List[List[UInt8]]()
    flanks.append(_rng_seq(95, 1000))
    flanks.append(_rng_seq(96, 1000))
    var costs = _asm5()
    var msa = on_reference(seqs, costs, flanks=flanks)
    var nested = List[Int](length=10, fill=0)
    var nested_p = nested.unsafe_ptr()
    var msas = List[List[List[UInt8]]](length=10, fill=List[List[UInt8]]())
    var msas_p = msas.unsafe_ptr()

    def outer(
        k: Int,
    ) {imm graph, imm topology, imm queries, imm nested_p, imm seqs, imm flanks, imm costs, imm msas_p}:
        var row_of = List[Int](length=len(graph), fill=-1)
        var scratch = WindowScratch()
        var ws = Workspace()
        try:
            nested_p[unsafe_offset=k] = align_pinned(
                graph, topology, queries[k], Scoring(), 10, 0.01, row_of, scratch, ws, threads=10
            ).score
            msas_p[unsafe_offset=k] = on_reference(seqs, costs, threads=10, flanks=flanks)
        except:
            nested_p[unsafe_offset=k] = Int.MIN

    for _ in range(5):
        spread(outer, 10, 10)
        assert_true(nested == serial)
        for k in range(10):
            assert_true(msas[k] == msa)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
