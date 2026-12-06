"""Seeding, chaining, pins, pinned alignment, the reference MSA and joins: the blocks no other check ran (the
coverage report of e7a04f3), each reached by an input and its result checked against something the code under test
did not compute: minimap2 2.31 itself (`experiments/validate/cover_pins_cases.py` wrote the fixture), a plain
recomputation written here, karan's optimum, or an invariant of the output."""

from std.ffi import external_call
from std.os import setenv
from std.testing import TestSuite, assert_equal, assert_false, assert_true

from karan import Aligner, Costs, Mode

from checks import rescored
from plegma.anchored import ends_checked, find_foreign
from plegma.chain import BW, _Present, primary_chain, rmq_chains
from plegma.graph import Graph
from plegma.join import join_sides
from plegma.kernel import BOTH, GLOBAL, LEFT, RIGHT, SINK, SOURCE, Scoring, Topology, Workspace, align_to_graph
from plegma.pinned import (
    WindowScratch,
    align_pinned,
    align_pinned_snapshot,
    compute_pin_anchors,
    prefetch_pin_anchors,
    window_nodes,
)
from plegma.pins import pinned_pairing, pinned_pairing_with_index, pins, pins_in_context, pins_with_index
from plegma.reference import on_reference
from plegma.seeds import K, POSITION_BITS, W, ReferenceIndex, Seed, collect_anchors, sketch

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


def _ungapped(row: List[UInt8]) -> List[UInt8]:
    var out = List[UInt8]()
    for x in row:
        if x != GAP:
            out.append(x)
    return out^


def _text(s: StringSpan) -> List[UInt8]:
    return List[UInt8](s.as_bytes())


def _cat(a: List[UInt8], b: List[UInt8], c: List[UInt8]) -> List[UInt8]:
    var out = a.copy()
    out.extend(b.copy())
    out.extend(c.copy())
    return out^


def _times(unit: List[UInt8], copies: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=len(unit) * copies)
    for _ in range(copies):
        out.extend(unit.copy())
    return out^


def _gap(k: Int) -> Int:
    """asm5's gap of `k` letters as a cost: min(78 + 7k, 162 + 3k)."""
    return min(78 + 7 * k, 162 + 3 * k)


def _pairing_cost(pairing: List[Int], reference: List[UInt8], query: List[UInt8]) raises -> Int:
    """The cost at asm5's costs of the global alignment `pairing` gives `query` against `reference` (each query
    letter's reference letter, -1 inserted); the pairing must go forward."""
    var total = 0
    var inserted = 0
    var next_ref = 0
    for j in range(len(pairing)):
        var p = pairing[j]
        if p < 0:
            inserted += 1
            continue
        assert_true(p >= next_ref and p < len(reference), "a pairing going back or past the reference")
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


def _numbers(text: StringSpan, per_item: Int) raises -> List[List[Int]]:
    """`a,b[,c];a,b[,c];...` as its items."""
    var out = List[List[Int]]()
    var one = List[Int]()
    var n = 0
    for ch in text.as_bytes():
        if ch >= 48 and ch <= 57:
            n = n * 10 + Int(ch - 48)
            continue
        one.append(n)
        n = 0
        if ch == UInt8(ord(";")):
            assert_equal(len(one), per_item)
            out.append(one.copy())
            one.clear()
    if text.byte_length() > 0:
        one.append(n)
        assert_equal(len(one), per_item)
        out.append(one^)
    return out^


def test_seeds_chain_and_pins_equal_minimap2_on_first_window_ties_and_frequent_minimizers() raises:
    """Reaches seeds.mojo:306 (_seed_select: a reference minimizer past max_max_occ 4095), pins.mojo:126
    (_filter_bad_seeds: two cancelling indels 6 kb apart) and 157 (_filter_bad_seeds_alt: a 3 kb deletion and
    insertion 2.5 kb apart), each beside the same gaps near enough to be one stretch; and checks what other tests
    run without minimap2 beside them: seeds.mojo:97, 100 (sketch: the first window's tied minimizers, at a
    homopolymer, a dinucleotide and a period-7 start, and again after an N), 283-305 (_seed_select: reference
    minimizers past the cap of 500, in streaks that keep one, several or none, at the query's ends, alone, with two
    counts) and 341 (collect_anchors: a filtered seed). Oracle: minimap2 2.31's own forward seeds (as a set), its
    chain 0, its pins where it has one forward primary alignment, and that alignment's cost where it is end to
    end."""
    var aligner = Aligner(warm=False)
    var cases = 0
    var with_pins = 0
    var with_cost = 0
    with open("tests/data/pins_reference/cover_minimap2_2.31.tsv", "r") as f:
        for line in f.read().split("\n"):
            if line.byte_length() == 0:
                continue
            var parts = line.split("\t")
            var name = String(parts[0])
            var reference = _text(parts[1])
            var query = _text(parts[2])
            var theirs = List[Int]()
            for s in _numbers(parts[3], 3):
                theirs.append((s[0] << 40) | (s[1] << 8) | s[2])
            var mine = List[Int]()
            for a in collect_anchors(reference, query):
                mine.append((a.x << 40) | (a.q << 8) | a.span)
            sort(mine)
            sort(theirs)
            assert_equal(len(mine), len(theirs), String(t"{name}: seeds"))
            assert_true(mine == theirs, String(t"{name}: the seeds differ from minimap2's"))
            if parts[4] != ".":
                var chain = _numbers(parts[4], 2)
                var found = primary_chain(reference, query)
                assert_equal(len(found), len(chain), String(t"{name}: chain length"))
                for i in range(len(found)):
                    assert_equal(found[i].x, chain[i][0], String(t"{name}: chain anchor {i}"))
                    assert_equal(found[i].q, chain[i][1], String(t"{name}: chain anchor {i}"))
            if parts[5] != ".":
                var mm_pins = _numbers(parts[5], 2)
                var found = pins(reference, query)
                assert_equal(len(found.r), len(mm_pins), String(t"{name}: pins"))
                for m in range(len(mm_pins)):
                    assert_equal(found.r[m], mm_pins[m][0], String(t"{name}: pin {m}"))
                    assert_equal(found.q[m], mm_pins[m][1], String(t"{name}: pin {m}"))
                with_pins += 1
            if parts[6] != "-1":
                var pairing = pinned_pairing(aligner, reference, query, List[UInt8](), List[UInt8](), _asm5())
                assert_equal(_pairing_cost(pairing, reference, query), Int(parts[6]), String(t"{name}: CIGAR cost"))
                with_cost += 1
            cases += 1
    assert_equal(cases, 17)
    assert_equal(with_pins, 10)
    assert_equal(with_cost, 8)


def _hash(key: UInt64) -> UInt64:
    """minimap2's hash64 over 2K bits, written out from its source (sketch.c)."""
    var mask = (UInt64(1) << UInt64(2 * K)) - 1
    var k = (~key + (key << 21)) & mask
    k = k ^ (k >> 24)
    k = ((k + (k << 3)) + (k << 8)) & mask
    k = k ^ (k >> 14)
    k = ((k + (k << 2)) + (k << 4)) & mask
    k = k ^ (k >> 28)
    return (k + (k << 31)) & mask


def _code(letter: UInt8) -> Int:
    comptime ALPH = "ACGT"
    for c in range(4):
        if letter == ALPH.as_bytes()[c] or letter == ALPH.as_bytes()[c] + 32:
            return c
    return 4


def _check_sketch(s: List[UInt8], name: StringSpan) raises -> Int:
    """`sketch(s)` against every K-mer's hash computed letter by letter: each minimizer given is its K-mer's hash,
    end and strand; is the least of some W consecutive K-mers holding it (K-mers with a letter not ACGT apart);
    none is given twice; and every W consecutive K-mers have their least given, but those within W letters before a
    letter not ACGT: mm_sketch holds a window's least until a lesser K-mer or the window's end, and drops the one
    it holds at such a letter (minimap2's own seeds in `least_before_n` of the fixture lack it too). Returns how
    many were given."""
    comptime NONE = UInt64.MAX
    var hashes = List[UInt64](length=len(s), fill=NONE)
    var strand = List[Int](length=len(s), fill=0)
    for end in range(K - 1, len(s)):
        var fwd = UInt64(0)
        var rev = UInt64(0)
        var valid = True
        for i in range(end - K + 1, end + 1):
            var c = _code(s[i])
            if c > 3:
                valid = False
                break
            fwd = (fwd << 2) | UInt64(c)
            rev = (rev >> 2) | (UInt64(3 - c) << UInt64(2 * (K - 1)))
        if valid and fwd != rev:
            hashes[end] = _hash(min(fwd, rev))
            strand[end] = 0 if fwd < rev else 1
    var got = sketch(s)
    var given = List[Bool](length=len(s), fill=False)
    for m in range(len(got.x)):
        var end = Int(got.y[m] >> 1)
        assert_true(end < len(s) and hashes[end] != NONE, String(t"{name}: minimizer {m} at no K-mer"))
        assert_equal(got.x[m], (hashes[end] << 8) | UInt64(K), String(t"{name}: minimizer {m}'s hash and span"))
        assert_equal(Int(got.y[m] & 1), strand[end], String(t"{name}: minimizer {m}'s strand"))
        assert_false(given[end], String(t"{name}: the K-mer ending at {end} given twice"))
        given[end] = True
        var least_of_one = False
        for first in range(max(0, end - W + 1), end + 1):
            var least = True
            for p in range(first, min(len(s), first + W)):
                if hashes[p] < hashes[end]:
                    least = False
            if least:
                least_of_one = True
        assert_true(least_of_one, String(t"{name}: the K-mer ending at {end} is the least of no window"))
    for last in range(len(s)):
        var least = NONE
        for p in range(last - W + 1, last + 1):
            if p < 0 or hashes[p] == NONE:
                least = NONE
                break
            least = min(least, hashes[p])
        for p in range(last + 1, min(len(s), last + W + 1)):
            if _code(s[p]) > 3:
                least = NONE
        if least == NONE:
            continue
        var has = False
        for p in range(last - W + 1, last + 1):
            if given[p] and hashes[p] == least:
                has = True
        assert_true(has, String(t"{name}: the window ending at {last} has no minimizer"))
    return len(got.x)


def test_sketch_gives_window_minima_at_tied_first_windows() raises:
    """Checks seeds.mojo:97 and 100 (the first full window's ties pushed, from both halves of the ring buffer) with
    starts whose K-mers all share one hash (a homopolymer), two (a dinucleotide) and seven, the same after an N, and
    at buffer offsets that put the ties on either side. Oracle: `_check_sketch`, every K-mer hashed letter by
    letter. seeds.mojo:84 (a K-mer equal to its reverse complement) cannot run: K is odd, so the middle letter
    would have to be its own complement; the scan below finds none either."""
    var body = _rng_seq(11, 400)
    var total = 0
    for lead in range(0, 24):
        # `lead` random letters first move the tied window around the ring buffer.
        var start = _rng_seq(UInt64(100 + lead), lead)
        total += _check_sketch(_cat(start, _times(_text("A"), 60), body), "homopolymer")
        total += _check_sketch(_cat(start, _times(_text("AC"), 40), body), "dinucleotide")
        total += _check_sketch(_cat(start, _times(_text("ACGGTCA"), 12), body), "period 7")
        total += _check_sketch(_cat(_cat(start, body, _text("NN")), _times(_text("T"), 50), body), "after N")
    assert_true(total > 24 * 4 * 40)
    # Shorter than one window, than one K-mer, and empty: the last least K-mer alone, or nothing.
    assert_equal(_check_sketch(_times(_text("C"), W + K - 2), "short"), 1)
    assert_equal(_check_sketch(_times(_text("C"), K - 1), "under K"), 0)
    assert_equal(_check_sketch(List[UInt8](), "empty"), 0)
    # No K-mer is its own reverse complement (seeds.mojo:84 is dead): palindromes of every even length around K.
    var palindrome = _text("ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT")
    _ = _check_sketch(palindrome, "palindrome")


def test_present_tree_answers_as_a_plain_list_of_flags() raises:
    """Reaches chain.mojo:115 (_Present.set of a leaf to the state it has: rmq_chains never does it, each anchor
    entering and leaving the inner window once) and 123 (at_or_after past the last leaf). Oracle: a list of flags
    scanned; a leaf set present twice and then absent must be gone."""
    var s = UInt64(7)
    for n in [1, 2, 3, 8, 13, 64, 100]:
        var tree = _Present(n)
        var flags = List[Bool](length=tree.size, fill=False)
        for _ in range(300):
            s = s * 6364136223846793005 + 1442695040888963407
            var leaf = Int((s >> 33) % UInt64(n))
            var present = (s >> 20) & 1 == 1
            tree.set(leaf, present)
            flags[leaf] = present
            for probe in range(tree.size + 3):
                var after = -1
                for m in range(probe, tree.size):
                    if flags[m]:
                        after = m
                        break
                assert_equal(tree.at_or_after(probe), after, String(t"{n} leaves: at or after {probe}"))
            for probe in range(-2, tree.size):
                var before = -1
                for m in range(probe, -1, -1):
                    if flags[m]:
                        before = m
                        break
                assert_equal(tree.at_or_before(probe), before, String(t"{n} leaves: at or before {probe}"))


def _run(count: Int) -> List[Seed]:
    """`count` seeds a seed's length apart on one diagonal."""
    var a = List[Seed]()
    for k in range(count):
        a.append(Seed(1000 + K * k, 1000 + K * k, K, 0))
    return a^


def _assert_chain(chains: List[List[Seed]], expected: List[Seed], name: StringSpan) raises:
    assert_equal(len(chains), 1, String(t"{name}: chains"))
    assert_equal(len(chains[0]), len(expected), String(t"{name}: chain length"))
    for i in range(len(expected)):
        assert_equal(chains[0][i].x, expected[i].x, String(t"{name}: anchor {i}"))
        assert_equal(chains[0][i].q, expected[i].q, String(t"{name}: anchor {i}"))


def test_rmq_chains_keeps_a_diagonal_run_whatever_stands_about_it() raises:
    """Reaches chain.mojo:123 through rmq_chains (a power of two of anchors, the first by reference having the
    greatest query end: the last leaf enters an empty inner window) and 379 (mg_chain_backtrack leaving a chain
    whose score has fallen the band below its best: ten anchors after the run, each 9 kb on in the reference and
    7 kb in the query, out of reach of all but the one before, each link losing some 290). Oracle: by hand. The
    run's links cost nothing and earn a seed each; an anchor before the run in the reference and after it in the
    query precedes and follows nothing; every link among the ten loses, so no chain holds one."""
    for count in range(3, 34):
        var a = List[Seed]()
        a.append(Seed(50, 9000, K, 0))
        var run = _run(count)
        a.extend(run.copy())
        _assert_chain(rmq_chains(a, BW), run, String(t"a run of {count} after a stray anchor"))
    var run = _run(160)
    var a = run.copy()
    for k in range(1, 11):
        a.append(Seed(run[159].x + 9000 * k, run[159].q + 7000 * k, K, 0))
    _assert_chain(rmq_chains(a, BW), run, "a run before ten losing links")


def _check_rows(rows: List[List[UInt8]], seqs: List[List[UInt8]], name: StringSpan) raises:
    """An MSA's invariants: a row a sequence, all as wide, each spelling its sequence, no column all gaps."""
    assert_equal(len(rows), len(seqs), String(t"{name}: rows"))
    for k in range(len(rows)):
        assert_equal(len(rows[k]), len(rows[0]), String(t"{name}: row {k}'s width"))
        assert_true(_ungapped(rows[k]) == seqs[k], String(t"{name}: row {k} does not spell its sequence"))
    for c in range(len(rows[0])):
        var letters = 0
        for k in range(len(rows)):
            if rows[k][c] != GAP:
                letters += 1
        assert_true(letters > 0, String(t"{name}: column {c} is all gaps"))


def test_on_reference_of_nothing_and_of_empty_sequences() raises:
    """Reaches reference.mojo:67 (no sequences), pins.mojo:385 (a pinned window with no query letter: an empty
    sequence) and 387-388 (one with no reference letter: an empty reference, every letter inserted). Oracle: the
    MSA's invariants (`_check_rows`), the pairing by definition (nothing pairs with nothing), and a reference row
    of gaps alone when the reference is empty. A sequence shorter than a seed is pinned nowhere and still costs
    karan's optimum against the reference."""
    assert_equal(len(on_reference(List[List[UInt8]](), _asm5())), 0)
    var left = _rng_seq(31, 200)
    var right = _rng_seq(32, 300)
    var flanks: List[List[UInt8]] = [left.copy(), right.copy()]
    var reference = _rng_seq(33, 700)
    var empty = List[UInt8]()
    var aligner = Aligner(warm=False)
    assert_equal(len(pinned_pairing(aligner, reference, empty, left, right, _asm5())), 0)
    var inserted = pinned_pairing(aligner, empty, reference, left, right, _asm5())
    assert_equal(len(inserted), len(reference))
    for p in inserted:
        assert_equal(p, -1)
    var short = _text("ACGTTGCA")
    var of_short = pinned_pairing(aligner, reference, short, left, right, _asm5())
    assert_equal(
        _pairing_cost(of_short, reference, short),
        aligner.align(Span(reference), Span(short), _asm5(), Mode.GLOBAL).cost,
    )
    for threads in [1, 4]:
        for pinned in [False, True]:
            var name = String(t"{threads} threads, pinned {pinned}")
            var seqs: List[List[UInt8]] = [reference.copy(), empty.copy(), short.copy(), _mutate(reference, 34, 30)]
            var rows = on_reference(seqs, _asm5(), threads, flanks=flanks) if pinned else on_reference(
                seqs, _asm5(), threads
            )
            _check_rows(rows, seqs, name)
            for x in rows[1]:
                assert_equal(x, GAP)
            var onto_nothing: List[List[UInt8]] = [empty.copy(), reference.copy(), short.copy(), empty.copy()]
            rows = on_reference(onto_nothing, _asm5(), threads, flanks=flanks) if pinned else on_reference(
                onto_nothing, _asm5(), threads
            )
            _check_rows(rows, onto_nothing, name)
            for x in rows[0]:
                assert_equal(x, GAP)
            var alone: List[List[UInt8]] = [empty.copy()]
            assert_equal(len(on_reference(alone, _asm5(), threads)[0]), 0)


def _refusal(seqs: List[List[UInt8]], threads: Int, flanks: List[List[UInt8]] = List[List[UInt8]]()) -> String:
    """What `on_reference` raises for `seqs`, empty when it raises nothing."""
    try:
        _ = on_reference(seqs, _asm5(), threads, flanks=flanks)
    except e:
        return String(e)
    return String("")


def test_a_sequence_the_aligner_refuses_raises_from_every_worker() raises:
    """Reaches the workers' `except` arms and the serial second attempts after them: reference.mojo:200, 206-212
    (pair_exact), 165, 171-177 (pair_pinned, several sequences over threads) and pins.mojo:356, 361 (run_windows,
    one sequence's windows over threads). Input: a 0xFF byte in one sequence, which karan refuses in every engine
    (its wavefronts' end marker). Oracle: the contract that a pair that cannot be aligned is an error, never a row
    of gaps: the call raises karan's message, the same on one thread and on four."""
    var left = _rng_seq(41, 300)
    var right = _rng_seq(42, 300)
    var flanks: List[List[UInt8]] = [left.copy(), right.copy()]
    var reference = _rng_seq(43, 3000)
    var bad = _mutate(reference, 44, 10)
    bad[len(bad) // 2] = 0xFF
    var three: List[List[UInt8]] = [reference.copy(), _mutate(reference, 45, 10), bad.copy()]
    var two: List[List[UInt8]] = [reference.copy(), bad.copy()]
    for threads in [1, 4]:
        assert_true("0xFE or 0xFF" in _refusal(three, threads), String(t"exact, {threads} threads"))
        assert_true("0xFE or 0xFF" in _refusal(three, threads, flanks), String(t"pinned, {threads} threads"))
        assert_true("0xFE or 0xFF" in _refusal(two, threads, flanks), String(t"one pinned, {threads} threads"))
    # The same sequences without the byte align (the refusal is the byte's).
    three[2][len(bad) // 2] = UInt8(ord("A"))
    assert_equal(_refusal(three, 4, flanks), "")


def test_past_the_pins_reach_raises_or_pins_nothing() raises:
    """Reaches reference.mojo:123 (on_reference refusing a pinned pair past 2^25 letters with the flanks, before
    indexing), pins.mojo:430 (pinned_pairing_with_index's own refusal) and 217 (pins_with_index: no pins past
    2^25 letters, of the query or of the indexed reference). Oracle: the limit as documented (POSITION_BITS: the
    seeds' positions fit 25 bits): the message names the letters counted, one letter under the limit the pins are
    there and lie on the copy's diagonal, at the limit there are none."""
    var limit = 1 << POSITION_BITS
    var reference = _rng_seq(51, 2000)
    var query = _mutate(reference, 52, 6)
    var long_flank = List[UInt8](length=limit - 2100, fill=UInt8(ord("N")))
    var short_flank = _rng_seq(53, 100)
    var longest = len(long_flank) + max(len(reference), len(query)) + len(short_flank)
    assert_true(longest >= limit)
    var expected = String(t"pinned alignment: {longest} letters with the flanks, past the 2^25 pins reach")
    var seqs: List[List[UInt8]] = [reference.copy(), query.copy()]
    var flanks: List[List[UInt8]] = [long_flank.copy(), short_flank.copy()]
    assert_equal(_refusal(seqs, 1, flanks), expected)
    var aligner = Aligner(warm=False)
    var raised = String("")
    try:
        _ = pinned_pairing_with_index(aligner, ReferenceIndex(), reference, query, long_flank, short_flank, _asm5())
    except e:
        raised = String(e)
    assert_equal(raised, expected)
    # A query of the reference then letters that seed nothing, to 2^25 - 1 letters and to 2^25.
    var index = ReferenceIndex(reference)
    var padded = reference.copy()
    padded.resize(limit - 1, UInt8(ord("N")))
    var found = pins_with_index(index, padded)
    assert_true(len(found.r) > 3)
    for m in range(len(found.r)):
        assert_equal(found.r[m], found.q[m])
    padded.append(UInt8(ord("N")))
    assert_equal(len(pins_with_index(index, padded).r), 0)
    # The same with the long sequence indexed.
    var long_index = ReferenceIndex(padded)
    assert_equal(long_index.length, limit)
    assert_equal(len(pins_with_index(long_index, reference).r), 0)
    _ = padded.pop()
    var under = ReferenceIndex(padded)
    found = pins_with_index(under, reference)
    assert_true(len(found.r) > 3)
    for m in range(len(found.r)):
        assert_equal(found.r[m], found.q[m])


comptime TRACE_FILE = "/tmp/plegma_test_cover_pins_reference.trace"


def _stderr_to_file() raises -> Int32:
    """Sends stderr to `TRACE_FILE`; returns the descriptor to give `_stderr_back`."""
    var saved = external_call["dup", Int32](Int32(2))
    with open(TRACE_FILE, "w") as f:
        _ = external_call["dup2", Int32](Int32(f._get_raw_fd()._value), Int32(2))
    return saved


def _stderr_back(saved: Int32) raises -> String:
    """stderr restored; what was written meanwhile."""
    _ = external_call["dup2", Int32](saved, Int32(2))
    _ = external_call["close", Int32](saved)
    with open(TRACE_FILE, "r") as f:
        return f.read()


def _long_inserted(reference_row: List[UInt8], row: List[UInt8]) -> Int:
    """The letters of `row` in runs of 50 or more facing no reference letter, from the two MSA rows."""
    var total = 0
    var run = 0
    for c in range(len(row) + 1):
        if c < len(row) and row[c] == GAP:
            continue
        if c < len(row) and reference_row[c] == GAP:
            run += 1
            continue
        if run >= 50:
            total += run
        run = 0
    return total


def test_trace_tells_what_on_reference_did_and_changes_no_row() raises:
    """Reaches the traced branches: reference.mojo:74 (the call's line), 234 (no fallback, with its counts), 243
    (fallback, with its counts), pins.mojo:179 (the chain's line) and 283-285 (the pins). Oracle: the facts the
    lines state, recomputed here: the counts from the input, the letters inserted in long runs from the rows of
    the untraced call without a fallback, the chain's length and the pins from `primary_chain` and
    `pins_in_context` called directly; and the rows of each call are the untraced call's."""
    var fallback = Costs.two_piece(24, 16, 12, 96, 5)
    var left = _rng_seq(61, 300)
    var right = _rng_seq(62, 300)
    var reference = _cat(left, _rng_seq(63, 200), right)
    # Two sequences each with a stretch of its own for the reference's: both replace it, the fallback applies.
    var most: List[List[UInt8]] = [
        reference.copy(),
        _cat(left, _rng_seq(64, 200), right),
        _cat(left, _rng_seq(65, 200), right),
    ]
    # One such among four: the fallback does not apply.
    var few: List[List[UInt8]] = [
        reference.copy(),
        _cat(left, _rng_seq(64, 200), right),
        _mutate(reference, 66, 10),
        _mutate(reference, 67, 10),
        _mutate(reference, 68, 10),
    ]
    var flank_a = _rng_seq(69, 200)
    var flank_b = _rng_seq(70, 300)
    var flanks: List[List[UInt8]] = [flank_a.copy(), flank_b.copy()]
    var long_reference = _rng_seq(71, 2500)
    var pair: List[List[UInt8]] = [long_reference.copy(), _mutate(long_reference, 72, 20)]
    var plain_most = on_reference(most, _asm5(), 2)
    var fallen_most = on_reference(most, _asm5(), 2, fallback=fallback)
    var plain_few = on_reference(few, _asm5(), 1, fallback=fallback)
    var plain_pair = on_reference(pair, _asm5(), 1, flanks=flanks)

    _ = setenv("PLEGMA_TRACE", "reference,pins")
    var saved = _stderr_to_file()
    var traced_most = on_reference(most, _asm5(), 2, fallback=fallback)
    var traced_few = on_reference(few, _asm5(), 1, fallback=fallback)
    var traced_pair = on_reference(pair, _asm5(), 1, flanks=flanks)
    var said = _stderr_back(saved)
    _ = setenv("PLEGMA_TRACE", "")

    assert_true(traced_most == fallen_most)
    assert_true(traced_few == plain_few)
    assert_true(traced_pair == plain_pair)
    assert_true(fallen_most != plain_most)
    assert_true("plegma[reference] 3 sequences (3 distinct), reference 800 letters; exact, 2 threads\n" in said)
    var inserted = _long_inserted(plain_most[0], plain_most[1]) + _long_inserted(plain_most[0], plain_most[2])
    var letters = len(most[1]) + len(most[2])
    assert_true(inserted >= 300)
    assert_true(
        String(
            t"plegma[reference] fallback costs for 2 of 2 (stretches replaced, {inserted} of {letters} letters"
            t" inserted)\n"
        )
        in said,
        said,
    )
    assert_true("plegma[reference] 5 sequences (5 distinct), reference 800 letters; exact, 1 threads\n" in said)
    letters = len(few[1]) + len(few[2]) + len(few[3]) + len(few[4])
    inserted = _long_inserted(plain_few[0], plain_few[1])
    for k in range(2, 5):
        assert_equal(_long_inserted(plain_few[0], plain_few[k]), 0)
    assert_true(
        String(t"plegma[reference] no fallback: 1 of 4 replace a stretch, inserting {inserted} of {letters} letters\n")
        in said,
        said,
    )
    assert_true(
        "plegma[reference] 2 sequences (2 distinct), reference 2500 letters; pinned between flanks of 200 and 300"
        " letters, 1 threads\n"
        in said
    )
    var whole_reference = _cat(flank_a, pair[0], flank_b)
    var whole_query = _cat(flank_a, pair[1], flank_b)
    var chain = primary_chain(whole_reference, whole_query)
    assert_true(
        String(t"plegma[pins] chain of {len(chain)} seeds, {len(whole_reference)} x {len(whole_query)} letters\n")
        in said,
        said,
    )
    var found = pins_in_context(pair[0], pair[1], flank_a, flank_b)
    var line = String(t"plegma[pins] {len(found.r)} pins (reference,query):")
    for m in range(len(found.r)):
        line.write(" ", found.r[m], ",", found.q[m])
    line.write("\n")
    assert_true(len(found.r) > 3)
    assert_true(line in said, said)


def _slice(s: List[UInt8], a: Int, b: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=b - a)
    for i in range(a, b):
        out.append(s[i])
    return out^


def _adjacent(k: Int) -> Tuple[List[UInt8], Int]:
    """A sequence ending in a short-period run (the period returned) whose pins against itself with one unit of
    the run cut lie on adjacent letters: found by search over random prefixes and units, the run's two flanking
    19-mers being the last two minimizers of both and each unique."""
    if k == 0:
        return (
            _text(
                "ATTTCTGGGACTAATGACGCATTTTTTACGCGCCATACGCGATACCCCCTTAGTTGCCCAGTCTAATCTTATCTTTTGGACCCCGTAGTAAAGACA"
                "TGATAACAATTAGTAGCCCCGCGGTTCCGCCGTATTCTTCCTAAGACCCCATCTAGTGCGTATTTGGTGCCTTGAACATAGACTACACTGCCTTGA"
                "CATTACTTATCGGCCAAGAGTAAGTTCGTCGTCGTCGTCGTCGTCGC"
            ),
            3,
        )
    if k == 1:
        return (
            _text(
                "GGCGGGGGCACGTCTTCCCTTCTATACAGCTGATCGAAGGATTTTCTTGCAAATTCAATGGGACCTCTTGCAGTGCCCTAGGGTGGACTATTTCCC"
                "ACTTGGGACCATTTAAATTTTGCCAACACGATTCCAGTGTAAGTGTGGATTTAACTGAAGGATTGACAATGCTACATGTGGGCGCAGAAGACGCGT"
                "AACAATACCGCCAAACGTACTGTGACCAAGCAAGCAAGCAAGCAAGCAG"
            ),
            4,
        )
    return (
        _text(
            "GGTAAGCCATTTAGTTCTGTGAATTGTGTGAACGTGTGGGACCCAGGGGCTAGAGCCATGATCGTAGATAGGCTGACCGCTTAAACTATTACCCAC"
            "CCGTTTGAAACAACGTTTTGCATTCAAGCCGGCTTCTTATTTTTTAAGCTAGCCCCTTTAATTATCGGTATTCCCCGCCTTCTGCTCCTCAAGCAT"
            "GGGGAGCGTGTCGGCATAGCCTAGCACACACACACACACACACAA"
        ),
        2,
    )


def _pinned_both_ways(graph: Graph, query: List[UInt8], expected: Int, name: StringSpan) raises -> List[Int]:
    """`query` pinned to `graph` by `align_pinned` and by `align_pinned_snapshot`: both score `expected`, which is
    also their path's score from the scoring alone and the full DP's optimum; the nodes are returned."""
    var topology = Topology(graph)
    var row_of = List[Int](length=len(graph), fill=-1)
    var scratch = WindowScratch()
    var workspace = Workspace()
    var found = align_pinned(graph, topology, query, Scoring(), 10, 0.01, row_of, scratch, workspace)
    assert_equal(found.score, expected, String(t"{name}: align_pinned's score"))
    assert_equal(rescored(graph, Span(query), found.nodes, Scoring()), expected, String(t"{name}: its path's score"))
    assert_equal(
        align_to_graph(graph, topology, Span(query), Scoring(), GLOBAL, -1).score, expected, String(t"{name}: optimum")
    )
    var path = graph.heaviest_path(topology.order)
    var letters = List[UInt8]()
    for node in path:
        letters.append(graph.bases[node])
    var index = ReferenceIndex(letters)
    var marks = List[UInt8]()
    var touched = List[Int]()
    var stack = List[Int]()
    var keys = List[Int]()
    var snapshot = align_pinned_snapshot(
        graph,
        topology,
        path,
        letters,
        index,
        query,
        Scoring(),
        10,
        0.01,
        row_of,
        marks,
        touched,
        stack,
        keys,
        workspace,
    )
    assert_equal(snapshot.score, expected, String(t"{name}: align_pinned_snapshot's score"))
    assert_true(snapshot.nodes == found.nodes, String(t"{name}: the snapshot's nodes differ"))
    return found.nodes.copy()


def test_pins_on_adjacent_letters_score_the_gap_between_them_once() raises:
    """Reaches pinned.mojo:553, 556 and 403, 406 (two pins on adjacent query letters with path nodes between them:
    the skipped nodes' gap charged, unless an edge joins the two nodes) and 344 (two pins on adjacent path nodes
    with query letters between them: a window with no node, its letters inserted), and 526 (align_pinned's trace
    line). Inputs: `_adjacent`. Oracle: by construction the two sequences differ by one unit of the run, so the
    optimum is every letter of the shorter matched and one gap of the unit (2 a match, a gap of d 4 + 2d); the
    reported score must be that, as must `checks.rescored` of the nodes returned and the full DP; where the graph
    already holds the shorter sequence's own path, every letter matched and no gap."""
    for k in range(3):
        var given = _adjacent(k)
        ref longer = given[0]
        var d = given[1]
        var shorter = _slice(longer, 0, len(longer) - 1 - d)
        shorter.append(longer[len(longer) - 1])
        var gap = 4 + 2 * d
        assert_equal(gap, Int(Scoring().gap(d)))
        var expected = 2 * len(shorter) - gap
        # The pins are where this test needs them (else the seeding changed, and the blocks are not reached).
        var onto_longer = compute_pin_anchors(longer, ReferenceIndex(longer), shorter)
        var n = len(onto_longer.anchor_r)
        assert_true(n >= 2)
        assert_equal(onto_longer.anchor_q[n - 1], onto_longer.anchor_q[n - 2] + 1)
        assert_equal(onto_longer.anchor_r[n - 1], onto_longer.anchor_r[n - 2] + 1 + d)
        var onto_shorter = compute_pin_anchors(shorter, ReferenceIndex(shorter), longer)
        n = len(onto_shorter.anchor_r)
        assert_true(n >= 2)
        assert_equal(onto_shorter.anchor_r[n - 1], onto_shorter.anchor_r[n - 2] + 1)
        assert_equal(onto_shorter.anchor_q[n - 1], onto_shorter.anchor_q[n - 2] + 1 + d)

        # The shorter onto the longer: a deletion of the unit between two pinned letters.
        var graph = Graph()
        _ = graph.add("longer", Span(longer))
        var nodes = _pinned_both_ways(graph, shorter, expected, String(t"case {k}, shorter onto longer"))
        for j in range(len(shorter)):
            assert_true(nodes[j] >= 0 and graph.bases[nodes[j]] == shorter[j])
        # The trace's line: the query's and the path's letters, the pins found and kept, the windows.
        _ = setenv("PLEGMA_TRACE", "pins")
        var saved = _stderr_to_file()
        var topology = Topology(graph)
        var row_of = List[Int](length=len(graph), fill=-1)
        var scratch = WindowScratch()
        var workspace = Workspace()
        var traced = align_pinned(graph, topology, shorter, Scoring(), 10, 0.01, row_of, scratch, workspace)
        var said = _stderr_back(saved)
        _ = setenv("PLEGMA_TRACE", "")
        assert_true(traced.nodes == nodes)
        var raw = len(pins(longer, shorter).r)
        var kept = len(onto_longer.anchor_r)
        assert_true(
            String(
                t"plegma[pins] pinned alignment: {len(shorter)} letters to a path of {len(longer)}; {raw} pins,"
                t" {kept} kept (19-mer unique in both, letters agreeing), {kept + 1} windows\n"
            )
            in said,
            said,
        )

        # The same once the graph holds the longer twice and the shorter: the consensus path is still the longer's,
        # an edge joins the two pinned nodes, and the shorter's own path costs no gap.
        _ = graph.fuse_nodes("longer again", Span(longer), _pinned_both_ways(graph, longer, 2 * len(longer), "itself"))
        _ = graph.fuse_nodes("shorter", Span(shorter), nodes)
        assert_equal(len(graph.heaviest_path(Topology(graph).order)), len(longer))
        var again = _pinned_both_ways(graph, shorter, 2 * len(shorter), String(t"case {k}, shorter onto its own path"))
        assert_true(again == nodes)

        # The longer onto the shorter: an insertion of the unit between two adjacent pinned nodes.
        var short_graph = Graph()
        _ = short_graph.add("shorter", Span(shorter))
        nodes = _pinned_both_ways(short_graph, longer, expected, String(t"case {k}, longer onto shorter"))
        var inserted = 0
        for j in range(len(longer)):
            if nodes[j] < 0:
                inserted += 1
            else:
                assert_true(short_graph.bases[nodes[j]] == longer[j])
        assert_equal(inserted, d)


def test_window_nodes_are_those_between_the_two_ends() raises:
    """Reaches pinned.mojo:172 (window_nodes, the exported wrapper no caller in the library uses). Oracle: plain
    reachability over the successors: the nodes a walk from `left` reaches and that reach `right` (from SOURCE and
    to SINK: every node), in topological order; the scratch is reused from call to call."""
    var truth = _rng_seq(81, 150)
    var graph = Graph()
    _ = graph.add("s0", Span(truth))
    for k in range(1, 6):
        var read = _mutate(truth, UInt64(81 + k), 90)
        var nodes = align_to_graph(graph, Topology(graph), Span(read), Scoring(), GLOBAL, -1).nodes.copy()
        _ = graph.fuse_nodes(String(t"s{k}"), Span(read), nodes)
    var topology = Topology(graph)
    var count = len(graph)
    assert_true(count > len(truth) + 10)
    var reach = List[List[Bool]]()
    for start in range(count):
        var seen = List[Bool](length=count, fill=False)
        var queue: List[Int] = [start]
        while len(queue) > 0:
            var node = queue.pop()
            for next in graph.successors(node):
                if not seen[next]:
                    seen[next] = True
                    queue.append(next)
        reach.append(seen^)
    var scratch = WindowScratch()
    var windows = 0
    var some = 0
    for left in range(-1, count, 7):
        for right in range(-1, count, 5):
            var from_node = left if left >= 0 else SOURCE
            var to_node = right if right >= 0 else SINK
            var expected = List[Int]()
            for node in topology.order:
                if (left < 0 or reach[left][node]) and (right < 0 or reach[node][right]):
                    expected.append(node)
            var got = window_nodes(graph, topology.rank, topology.order, from_node, to_node, scratch)
            assert_true(got == expected, String(t"the window from {left} to {right}"))
            windows += 1
            if len(expected) > 0:
                some += 1
    assert_true(windows > 400 and some > 100)


def test_prefetch_pin_anchors_computes_what_align_pinned_would_or_nothing() raises:
    """Reaches pinned.mojo:296 (nothing to prefetch against: no consensus indexed yet, or one read left) and 299
    (one thread). Oracle: nothing is stored then; with threads and reads, each read's stored anchors are
    `compute_pin_anchors` called directly, and `align_pinned` given the read's id returns what it does without."""
    var truth = _rng_seq(91, 1500)
    var seqs = List[List[UInt8]]()
    for k in range(6):
        seqs.append(_mutate(truth, UInt64(92 + k), 30))
    var graph = Graph()
    _ = graph.add("s0", Span(seqs[0]))
    var topology = Topology(graph)
    var row_of = List[Int](length=len(graph), fill=-1)
    var scratch = WindowScratch()
    var workspace = Workspace()
    var reads: List[Int] = [1, 2, 3, 4, 5]
    prefetch_pin_anchors(scratch, seqs, reads, 0, 4)
    assert_equal(len(scratch.precomp_anchors), 0)
    var plain = List[List[Int]]()
    for r in reads:
        plain.append(
            align_pinned(graph, topology, seqs[r], Scoring(), 10, 0.01, row_of, scratch, workspace).nodes.copy()
        )
    assert_true(scratch.has_cached_index)
    prefetch_pin_anchors(scratch, seqs, reads, 0, 1)
    assert_equal(len(scratch.precomp_anchors), 0)
    prefetch_pin_anchors(scratch, seqs, reads, 4, 4)
    assert_equal(len(scratch.precomp_anchors), 0)
    prefetch_pin_anchors(scratch, seqs, reads, 0, 4)
    assert_equal(len(scratch.precomp_anchors), len(seqs))
    assert_false(scratch.precomp_anchors[0].valid)
    var index = ReferenceIndex(seqs[0])
    for k in range(len(reads)):
        var r = reads[k]
        var direct = compute_pin_anchors(seqs[0], index, seqs[r])
        assert_true(scratch.precomp_anchors[r].valid)
        assert_true(len(direct.anchor_r) > 3)
        assert_true(scratch.precomp_anchors[r].anchor_r == direct.anchor_r)
        assert_true(scratch.precomp_anchors[r].anchor_q == direct.anchor_q)
        assert_equal(scratch.precomp_anchors[r].raw_count, direct.raw_count)
        var given = align_pinned(graph, topology, seqs[r], Scoring(), 10, 0.01, row_of, scratch, workspace, read_id=r)
        assert_true(given.nodes == plain[k])


def test_reads_the_aligner_refuses_raise_from_the_end_checks_and_the_foreign_search() raises:
    """Reaches anchored.mojo:120 (check_worker's `except`), 194 and 199 (span_worker's, and the serial second
    attempt), 243 (ones_worker's). Input: a 0xFF byte (karan refuses it) in a spanning read's first letters, in a
    spanning read, in a one-sided read. Oracle: the call raises karan's message on one thread and on four, and
    without the byte returns what the serial call does."""
    var truth = _rng_seq(701, 600)
    var seqs = List[List[UInt8]]()
    var anchors = List[Int]()
    for _ in range(3):
        seqs.append(truth.copy())
        anchors.append(BOTH)
    for _ in range(2):
        seqs.append(_slice(truth, 0, 300))
        anchors.append(LEFT)
    for _ in range(2):
        seqs.append(_slice(truth, 300, 600))
        anchors.append(RIGHT)
    var spanning: List[Int] = [0, 1, 2]
    var left: List[Int] = [3, 4]
    var right: List[Int] = [5, 6]
    var aligner = Aligner(warm=False)
    assert_true(ends_checked(aligner, seqs, anchors, threads=4) == ends_checked(aligner, seqs, anchors, threads=1))
    assert_equal(len(find_foreign(aligner, truth, seqs, spanning, left, right, threads=4)), 0)
    for threads in [1, 4]:
        for at in [1, 4]:
            var bad = seqs.copy()
            bad[at][10] = 0xFF
            var said = String("")
            if at == 1:
                try:
                    _ = ends_checked(aligner, bad, anchors, threads)
                except e:
                    said = String(e)
                assert_true("0xFE or 0xFF" in said, String(t"ends_checked, {threads} threads"))
            said = String("")
            try:
                _ = find_foreign(aligner, truth, bad, spanning, left, right, threads)
            except e:
                said = String(e)
            assert_true("0xFE or 0xFF" in said, String(t"find_foreign, read {at}, {threads} threads"))


def test_join_sides_between_two_placements_and_past_a_refused_one() raises:
    """Reaches join.mojo:458 (a second placement as good as the best: not joined) and 195, 216 (a candidate whose
    alignment raises is dropped, on threads and without). Oracle: by construction. Left ends and right starts with
    the same 3 kb, which itself starts and ends with the same 300 letters: right overlaps left by 3 kb or by 300
    letters, both without an edit, so where they overlap is not clear and nothing is joined; cut to its last 300
    letters the left has one overlap and joins. And two halves of one sequence join into it though the pin's
    candidate cannot be aligned (a 0xFF byte in right past the overlap), by the overlap of the ends."""
    var aligner = Aligner(warm=False)
    var reach: List[Int] = [5000, 5000, 5000]
    var x = _rng_seq(801, 300)
    var shared = _cat(x, _rng_seq(802, 2400), x)
    var head = _rng_seq(803, 500)
    var tail = _rng_seq(804, 500)
    var left = _cat(head, shared, List[UInt8]())
    var right = _cat(shared, tail, List[UInt8]())
    for threads in [1, 4]:
        assert_equal(len(join_sides(aligner, left, right, reach, reach, threads)), 0)
        assert_true(join_sides(aligner, x, right, reach, reach, threads) == right)
    var truth = _rng_seq(805, 5000)
    truth[4000] = 0xFF
    for threads in [1, 4]:
        var joined = join_sides(aligner, _slice(truth, 0, 1400), _slice(truth, 800, 5000), reach, reach, threads)
        assert_true(joined == truth, String(t"{threads} threads: {len(joined)} letters joined"))


def _refusal_at(
    seqs: List[List[UInt8]],
    costs: Costs,
    threads: Int,
    fallback: Optional[Costs] = None,
    flanks: List[List[UInt8]] = List[List[UInt8]](),
) -> String:
    """What `on_reference` raises for `seqs` at `costs`, empty when it raises nothing."""
    try:
        _ = on_reference(seqs, costs, threads, fallback, flanks)
    except e:
        return String(e)
    return String("")


def test_pairs_past_the_memory_allowed_raise_from_the_fallback_and_from_the_slots() raises:
    """Reaches reference.mojo:274, 280-286 (fallback_worker's `except` and the serial second attempt) and 451
    (run_slot's). Input: karan refuses, before it searches, a pair whose fronts could pass the memory allowed
    (2 GiB); the bound follows the pair's letters and the dearest gap opening, so costs whose second piece opens at
    20,000 refuse any pair of more than some 1,300 letters. As the fallback they refuse 800-letter pairs asm5
    aligned; as the costs of a pinned MSA they refuse two 700-letter insertions against each other in their slot,
    where each against its window of the reference passed. Oracle: the call raises karan's message, on one thread
    and on four, rather than return the first pass's rows or a slot unaligned; the same sequences in pairs under
    the bound (shorter flanks; each insertion alone with the reference) align and keep the MSA's invariants."""
    var dear = Costs.two_piece(40, 78, 7, 20000, 3)
    var left = _rng_seq(901, 300)
    var right = _rng_seq(902, 300)
    var stretches: List[List[UInt8]] = [_rng_seq(903, 200), _rng_seq(904, 200), _rng_seq(905, 200)]
    var long_pairs = List[List[UInt8]]()
    var short_pairs = List[List[UInt8]]()
    for stretch in stretches:
        long_pairs.append(_cat(left, stretch, right))
        short_pairs.append(_cat(_slice(left, 200, 300), stretch, _slice(right, 0, 100)))
    for threads in [1, 4]:
        assert_equal(_refusal_at(long_pairs, _asm5(), threads), "")
        assert_true("bytes of fronts" in _refusal_at(long_pairs, _asm5(), threads, dear), "the fallback's refusal")
        var rows = on_reference(short_pairs, _asm5(), threads, dear)
        _check_rows(rows, short_pairs, "the fallback under the bound")
        assert_true(rows != on_reference(short_pairs, _asm5(), threads))

    var flanks: List[List[UInt8]] = [_rng_seq(911, 2500), _rng_seq(912, 2500)]
    var a = _rng_seq(913, 300)
    var b = _rng_seq(914, 300)
    # No insertion below can shift: the letter before each differs from its last.
    a[299] = UInt8(ord("A"))
    b[149] = UInt8(ord("A"))
    b[150] = UInt8(ord("C"))
    var size = 700
    var first = _rng_seq(915, size)
    var second = _rng_seq(916, size)
    first[size - 1] = UInt8(ord("C"))
    second[size - 1] = UInt8(ord("G"))
    var reference = _cat(a, b, List[UInt8]())
    var one = _cat(_cat(a, first, _slice(b, 0, 150)), _text("GG"), _slice(b, 150, 300))
    var other = _cat(_cat(a, second, _slice(b, 0, 150)), _text("TTT"), _slice(b, 150, 300))
    var with_one: List[List[UInt8]] = [reference.copy(), one.copy()]
    var with_other: List[List[UInt8]] = [reference.copy(), other.copy()]
    var all: List[List[UInt8]] = [reference.copy(), one.copy(), other.copy()]
    _check_rows(on_reference(with_one, dear, 1, flanks=flanks), with_one, "one insertion")
    _check_rows(on_reference(with_other, dear, 1, flanks=flanks), with_other, "the other insertion")
    for threads in [1, 4]:
        assert_true("bytes of fronts" in _refusal_at(all, dear, threads, flanks=flanks), "the slot's refusal")


def test_align_pinned_past_the_pins_reach_is_the_whole_dp() raises:
    """Reaches pinned.mojo:504 (no pins for a query of 2^25 letters: one window, the whole graph). Input: a graph
    of one node and 2^25 of its letter, unbanded. Oracle: by hand: one letter on the node (2) and the others one
    insertion (24 + their count), which only the first or the last letter allows."""
    var n = 1 << POSITION_BITS
    var query = List[UInt8](length=n, fill=UInt8(ord("A")))
    var graph = Graph()
    _ = graph.add("s0", Span(_text("A")))
    var topology = Topology(graph)
    var row_of = List[Int](length=len(graph), fill=-1)
    var scratch = WindowScratch()
    var workspace = Workspace()
    var found = align_pinned(graph, topology, query, Scoring(), -1, 0.0, row_of, scratch, workspace)
    assert_equal(found.score, 2 - (24 + n - 1))
    assert_equal(len(found.nodes), n)
    var aligned = 0
    for j in range(n):
        if found.nodes[j] >= 0:
            aligned += 1
            assert_true(j == 0 or j == n - 1)
    assert_equal(aligned, 1)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
