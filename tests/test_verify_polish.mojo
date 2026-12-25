"""Consensus polishing checked against oracles written apart from it: karan's unit-cost distance and a plain
dynamic programme for the edit-distance stage, an unbanded forward algorithm for the pair HMM, run-length encoding
and a brute-force search over a model parsed here for the homopolymer stage, and brute force for the helpers."""

from std.math import exp, log, log10
from std.random import random_ui64, seed
from std.testing import TestSuite, assert_equal, assert_false, assert_true

from karan import Aligner, distance
from sporos.fasta import read_file

from plegma.bands import (
    MAX_PERIOD,
    REPEAT_DISTANCE,
    REPEAT_K,
    SEGMENT,
    SLOTS,
    PolishScratch,
    RepeatMask,
    _Bands,
    _Paths,
    _Realigned,
    _periods,
    _segments,
)
from plegma.homopolymer import FLANK_UNKNOWN, STRAND_UNKNOWN, HomopolymerModel
from plegma.kernel import BOTH, LEFT, RIGHT
from plegma.likelihood import _HmmRates, _score_likely_read, _sites
from plegma.polish import _score_edit_read, polish, polish_with_scratch
from plegma.run_lengths import _groups

comptime MODEL = "tests/data/regions/hifi_homopolymer_model.csv.gz"
comptime LETTERS = "ACGT"


# ---------------------------------------------------------------------------------------------------------------------
# Inputs


def _random(length: Int) -> List[UInt8]:
    var out = List[UInt8](capacity=length)
    for _ in range(length):
        out.append(LETTERS.as_bytes()[Int(random_ui64(0, 3))])
    return out^


def _mutated(seq: List[UInt8], rate: Float64) -> List[UInt8]:
    """`seq` with substitutions, deletions and insertions, each at `rate` / 3 per letter."""
    var out = List[UInt8]()
    for c in seq:
        var r = Float64(random_ui64(0, 999_999)) / 1e6
        if r < rate / 3:
            out.append(LETTERS.as_bytes()[Int(random_ui64(0, 3))])
        elif r < 2 * rate / 3:
            continue
        elif r < rate:
            out.append(c)
            out.append(LETTERS.as_bytes()[Int(random_ui64(0, 3))])
        else:
            out.append(c)
    return out^


def _in_runs(length: Int) -> List[UInt8]:
    """Random letters in runs of 1..8 of one letter."""
    var out = List[UInt8]()
    var last = 4
    while len(out) < length:
        var c = Int(random_ui64(0, 3))
        if c == last:
            continue
        last = c
        for _ in range(Int(random_ui64(1, 8))):
            out.append(LETTERS.as_bytes()[c])
    return out^


def _run_noise(seq: List[UInt8], rate: Float64) -> List[UInt8]:
    """Each run of `seq` one letter shorter or longer at `rate` each (never under one letter), letters substituted
    at `rate` / 5."""
    var out = List[UInt8]()
    var i = 0
    while i < len(seq):
        var e = i + 1
        while e < len(seq) and seq[e] == seq[i]:
            e += 1
        var n = e - i
        var r = Float64(random_ui64(0, 999_999)) / 1e6
        if r < rate and n > 1:
            n -= 1
        elif r < 2 * rate:
            n += 1
        for _ in range(n):
            if Float64(random_ui64(0, 999_999)) / 1e6 < rate / 5:
                out.append(LETTERS.as_bytes()[Int(random_ui64(0, 3))])
            else:
                out.append(seq[i])
        i = e
    return out^


def _text(seq: List[UInt8]) -> String:
    return String(unsafe_from_utf8=seq.copy())


def _joined(a: List[UInt8], b: List[UInt8], c: List[UInt8]) -> List[UInt8]:
    var out = a.copy()
    out.extend(b.copy())
    out.extend(c.copy())
    return out^


def _cut(seq: List[UInt8], start: Int, end: Int) -> List[UInt8]:
    var out = List[UInt8]()
    for i in range(start, end):
        out.append(seq[i])
    return out^


# ---------------------------------------------------------------------------------------------------------------------
# Oracles


def _table(a: List[UInt8], b: List[UInt8]) -> List[Int]:
    """Unit-cost edit distances of every prefix of `a` against every prefix of `b`, row i column j."""
    var n = len(a)
    var m = len(b)
    var d = List[Int](length=(n + 1) * (m + 1), fill=0)
    for i in range(n + 1):
        d[i * (m + 1)] = i
    for j in range(m + 1):
        d[j] = j
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            var diagonal = d[(i - 1) * (m + 1) + j - 1] + (0 if a[i - 1] == b[j - 1] else 1)
            d[i * (m + 1) + j] = min(diagonal, d[(i - 1) * (m + 1) + j] + 1, d[i * (m + 1) + j - 1] + 1)
    return d^


def _cost(consensus: List[UInt8], query: List[UInt8], anchor: Int) raises -> Int:
    """A read's unit-cost distance to `consensus` as it is anchored: whole (`BOTH`, karan's distance), or from the
    consensus's start (`LEFT`) or to its end (`RIGHT`), the far end free on either side (the consensus past the
    read's end, or the read past the consensus's)."""
    if anchor == BOTH:
        return distance(_text(consensus), _text(query))
    var c = consensus.copy()
    var r = query.copy()
    if anchor == RIGHT:
        c.reverse()
        r.reverse()
    var d = _table(c, r)
    var n = len(c)
    var m = len(r)
    var best = Int.max
    for i in range(n + 1):
        best = min(best, d[i * (m + 1) + m])
    for j in range(m + 1):
        best = min(best, d[n * (m + 1) + j])
    return best


def _summed(consensus: List[UInt8], reads: List[List[UInt8]], members: List[Int], anchors: List[Int]) raises -> Int:
    var total = 0
    for r in members:
        total += _cost(consensus, reads[r], anchors[r] if len(anchors) > 0 else BOTH)
    return total


def _log_likelihood(template: List[UInt8], query: List[UInt8], pd: Float64, pi: Float64, ps: Float64) -> Float64:
    """log P(read | template) under the pair HMM, unbanded: before each template letter and after the last, k
    inserted letters (each uniform) with probability pi^k (1 - pi); each template letter deleted with probability pd,
    else read as itself with probability 1 - ps, as each other letter with ps / 3; the read starts at the template's
    start and ends at its end."""
    var n = len(query)
    var f = List[Float64](length=n + 1, fill=0.0)
    f[0] = 1.0
    var log_scale = 0.0
    var g = List[Float64](length=n + 1, fill=0.0)
    for i in range(len(template) + 1):
        var h = 0.0
        for j in range(n + 1):
            h = f[j] + (pi / 4.0) * h
            g[j] = (1.0 - pi) * h
        if i == len(template):
            break
        var most = 0.0
        for j in range(n + 1):
            var v = g[j] * pd
            if j > 0:
                v += g[j - 1] * (1.0 - pd) * ((1.0 - ps) if query[j - 1] == template[i] else ps / 3.0)
            f[j] = v
            most = max(most, v)
        for j in range(n + 1):
            f[j] /= most
        log_scale += log(most)
    return log(g[n]) + log_scale


def _summed_likelihood(
    template: List[UInt8], reads: List[List[UInt8]], members: List[Int], pd: Float64, pi: Float64, ps: Float64
) -> Float64:
    var total = 0.0
    for r in members:
        total += _log_likelihood(template, reads[r], pd, pi, ps)
    return total


def _runs_of(seq: List[UInt8]) -> List[UInt8]:
    """`seq` run-length compressed: one letter a run."""
    var out = List[UInt8]()
    for i in range(len(seq)):
        if i == 0 or seq[i] != seq[i - 1]:
            out.append(seq[i])
    return out^


# ---------------------------------------------------------------------------------------------------------------------
# Every edit the stages score, with the gain they give it


@fieldwise_init
struct _Edit(Copyable, Movable):
    var start: Int
    var end: Int
    var text: List[UInt8]
    var gain: Float64


def _apply(consensus: List[UInt8], edit: _Edit) -> List[UInt8]:
    var out = _cut(consensus, 0, edit.start)
    out.extend(edit.text.copy())
    out.extend(_cut(consensus, edit.end, len(consensus)))
    return out^


def _slot_edit(consensus: List[UInt8], i: Int, slot: Int, gain: Float64) -> _Edit:
    """Slot 0..3 inserts A, C, G or T before letter i; 4 deletes it; 5..8 substitute A, C, G or T for it."""
    var text = List[UInt8]()
    if slot < 4:
        text.append(LETTERS.as_bytes()[slot])
        return _Edit(i, i, text^, gain)
    if slot > 4:
        text.append(LETTERS.as_bytes()[slot - 5])
    return _Edit(i, i + 1, text^, gain)


def _block_edit(consensus: List[UInt8], i: Int, p: Int, copy: Bool, gain: Float64) -> _Edit:
    """The unit of p letters before boundary i copied there, or deleted."""
    if copy:
        return _Edit(i, i, _cut(consensus, i - p, i), gain)
    return _Edit(i - p, i, List[UInt8](), gain)


def _blocks(
    consensus: List[UInt8],
    s: Int,
    top: Int,
    site: List[Bool],
    mut block_at: List[Int],
    mut block_period: List[Int],
    mut block_copy: List[Bool],
):
    """The unit edits `polish` scores in segment s ..< top, in its order."""
    var periods = List[Int]()
    for i in range(s, top):
        if site[i]:
            _periods(consensus, i, s, periods)
            for p in periods:
                for copy in range(2):
                    block_at.append(i)
                    block_period.append(p)
                    block_copy.append(copy == 1)


def _edit_gains(
    consensus: List[UInt8],
    reads: List[List[UInt8]],
    members: List[Int],
    anchors: List[Int],
    every_site: Bool,
    mut total: Int,
) raises -> List[_Edit]:
    """Every edit the edit-distance stage scores on `consensus` (at every boundary when `every_site`, else at its
    sites), with its summed gain, as `polish` sets the scoring up; `total` the reads' summed distance it starts from."""
    var unique = List[Int]()
    var weight = List[Int]()
    var same_as = List[Int]()
    _groups(reads, members, anchors, unique, weight, same_as)
    var realigned = _Realigned(same_as^)
    var paths = _Paths()
    var aligner = Aligner(warm=False)
    paths.fill(aligner, realigned, consensus, reads, unique, anchors, weight)
    total = paths.total
    var length = len(consensus)
    var site = List[Bool]()
    _sites(paths, 2, 0.5, site)
    if every_site:
        site = List[Bool](length=length + 1, fill=True)
    var mask = RepeatMask(Span(consensus), REPEAT_K, REPEAT_DISTANCE)
    var bounds = _segments(consensus, paths.discord, mask)
    var bands = _Bands()
    var forward = List[Int32]()
    var backward = List[Int32]()
    var copied = List[Int32]()
    var ahead = List[Int32]()
    var out = List[_Edit]()
    for g in range(len(bounds) - 1):
        var s = bounds[g]
        var e = bounds[g + 1]
        var top = e + 1 if e == length else e
        var gains = List[Int32](length=(top - s) * SLOTS, fill=0)
        var block_at = List[Int]()
        var block_period = List[Int]()
        var block_copy = List[Bool]()
        _blocks(consensus, s, top, site, block_at, block_period, block_copy)
        var block_gain = List[Int32](length=len(block_at), fill=0)
        var seq_codes = List[UInt8]()
        for k in range(len(unique)):
            _score_edit_read(
                paths,
                reads,
                unique,
                weight,
                consensus,
                s,
                e,
                top,
                length,
                site,
                block_at,
                block_period,
                block_copy,
                k,
                bands,
                forward,
                backward,
                copied,
                ahead,
                seq_codes,
                gains,
                block_gain,
            )
        for i in range(s, top):
            if not site[i]:
                continue
            for slot in range(SLOTS):
                if slot < 4 or i < length:
                    out.append(_slot_edit(consensus, i, slot, Float64(gains[(i - s) * SLOTS + slot])))
        for b in range(len(block_at)):
            out.append(_block_edit(consensus, block_at[b], block_period[b], block_copy[b], Float64(block_gain[b])))
    return out^


def _likely_gains(
    consensus: List[UInt8], reads: List[List[UInt8]], members: List[Int], pd: Float64, pi: Float64, ps: Float64
) raises -> List[_Edit]:
    """Every edit the likelihood stage scores on `consensus`, at every boundary, with its summed log-likelihood
    gain under the given rates, read by read as `_likely` scores them (every read spanning the consensus)."""
    var anchors = List[Int]()
    var same_as = List[Int]()
    for r in range(len(reads)):
        same_as.append(r)
    var realigned = _Realigned(same_as^)
    var paths = _Paths()
    var aligner = Aligner(warm=False)
    paths.fill(aligner, realigned, consensus, reads, members, anchors)
    var length = len(consensus)
    var site = List[Bool](length=length + 1, fill=True)
    var mask = RepeatMask(Span(consensus), REPEAT_K, REPEAT_DISTANCE)
    var bounds = _segments(consensus, paths.discord, mask)
    var rates = _HmmRates(pd, pi / 4.0, 1.0 - pi, 1.0 - pd, 1.0 - ps, ps / 3.0)
    var bands = _Bands()
    var forward = List[Float64]()
    var slotted = List[Float64]()
    var backward = List[Float64]()
    var forward_scale = List[Float64]()
    var backward_scale = List[Float64]()
    var copied = List[Float64]()
    var ahead = List[Float64]()
    var out = List[_Edit]()
    for g in range(len(bounds) - 1):
        var s = bounds[g]
        var e = bounds[g + 1]
        var top = e + 1 if e == length else e
        var gains = List[Float64](length=(top - s) * SLOTS, fill=0.0)
        var block_at = List[Int]()
        var block_period = List[Int]()
        var block_copy = List[Bool]()
        _blocks(consensus, s, top, site, block_at, block_period, block_copy)
        var block_gain = List[Float64](length=len(block_at), fill=0.0)
        var seq_codes = List[UInt8]()
        for k in range(len(members)):
            _score_likely_read(
                paths,
                reads,
                members,
                consensus,
                s,
                e,
                top,
                length,
                site,
                block_at,
                block_period,
                block_copy,
                rates,
                k,
                bands,
                forward,
                slotted,
                backward,
                forward_scale,
                backward_scale,
                copied,
                ahead,
                seq_codes,
                gains,
                block_gain,
            )
        for i in range(s, top):
            for slot in range(SLOTS):
                if slot < 4 or i < length:
                    out.append(_slot_edit(consensus, i, slot, gains[(i - s) * SLOTS + slot]))
        for b in range(len(block_at)):
            out.append(_block_edit(consensus, block_at[b], block_period[b], block_copy[b], block_gain[b]))
    return out^


# ---------------------------------------------------------------------------------------------------------------------
# The oracles themselves


def test_oracle_distance_agrees_with_karan_and_the_free_ends() raises:
    """Oracle check: the plain DP's whole distance equals karan's, and a read anchored at one end costs nothing for
    consensus letters past it, nor for its own letters past the consensus."""
    seed(101)
    for _ in range(200):
        var a = _random(Int(random_ui64(0, 40)))
        var b = _mutated(a, 0.3)
        var d = _table(a, b)
        assert_equal(d[len(d) - 1], distance(_text(a), _text(b)))
    var consensus = List[UInt8]("ACGTACGTTGCA".as_bytes())
    assert_equal(_cost(consensus, List[UInt8]("ACGTAC".as_bytes()), LEFT), 0)
    assert_equal(_cost(consensus, List[UInt8]("TTGCA".as_bytes()), RIGHT), 0)
    assert_equal(_cost(consensus, List[UInt8]("ACGTACGTTGCAGGG".as_bytes()), LEFT), 0)
    assert_equal(_cost(consensus, List[UInt8]("GGGACGTACGTTGCA".as_bytes()), RIGHT), 0)
    assert_equal(_cost(consensus, List[UInt8]("ACGAAC".as_bytes()), LEFT), 1)
    assert_equal(_cost(consensus, List[UInt8]("TTGAA".as_bytes()), RIGHT), 1)


def test_oracle_likelihood_is_a_distribution() raises:
    """Oracle check: under the pair HMM the probabilities of every read up to 5 letters long sum to at most 1, and to
    within 1e-4 of it for a 2-letter template at pi = 0.05 (a read of 6 letters or more needs 4 insertions or more in
    its 3 slots: probability 1 - 0.95^3 (1 + 0.15 + 0.015 + 0.00125) = 9e-5)."""
    var template = List[UInt8]("AC".as_bytes())
    var pd = 0.1
    var pi = 0.05
    var ps = 0.15
    var total = 0.0
    var reads = List[List[UInt8]]()
    reads.append(List[UInt8]())
    for _ in range(6):
        for seq in reads:
            total += exp(_log_likelihood(template, seq, pd, pi, ps))
        var longer = List[List[UInt8]]()
        for seq in reads:
            for c in LETTERS.as_bytes():
                var r = seq.copy()
                r.append(c)
                longer.append(r^)
        reads = longer^
    assert_true(total <= 1.0 + 1e-12)
    assert_true(total > 1.0 - 1e-4)


# ---------------------------------------------------------------------------------------------------------------------
# Edit-distance stage


def test_edit_gains_equal_the_true_distance_change() raises:
    """Oracle: karan's unit-cost distance. On consensus sequences short enough to be one segment, and reads short
    enough (24 letters at most) for their bands to cover their whole matrices, every one-letter and whole-unit edit's
    gain equals the reads' summed distance before it less after it, duplicates weighed by their count."""
    seed(202)
    var checked = 0
    for _ in range(60):
        var truth = _random(Int(random_ui64(6, 20)))
        if random_ui64(0, 2) == 0:
            truth = (
                List[UInt8]("ACAC".as_bytes()) + _random(Int(random_ui64(2, 8))) + List[UInt8]("TGATGATGA".as_bytes())
            )
        var consensus = _mutated(truth, 0.15)
        var reads = List[List[UInt8]]()
        var members = List[Int]()
        var want = Int(random_ui64(1, 8))
        while len(reads) < want:
            var read = _mutated(truth, 0.15) if random_ui64(0, 3) > 0 else consensus.copy()
            if len(read) > 24:
                continue
            reads.append(read.copy())
            members.append(len(reads) - 1)
            if random_ui64(0, 3) == 0:
                reads.append(read^)
                members.append(len(reads) - 1)
        if len(consensus) == 0 or len(consensus) > 24:
            continue
        var anchors = List[Int]()
        var total = 0
        var edits = _edit_gains(consensus, reads, members, anchors, True, total)
        var before = _summed(consensus, reads, members, anchors)
        assert_equal(total, before)
        for edit in edits:
            var after = _summed(_apply(consensus, edit), reads, members, anchors)
            assert_equal(Int(edit.gain), before - after, String(t"{_text(consensus)} edit at {edit.start}..{edit.end}"))
            checked += 1
    assert_true(checked > 3000)


def test_edit_gains_never_overstate() raises:
    """Oracle: karan's distance and the plain DP (reads anchored at one end). Past one segment and outside the bands
    a gain is a lower bound: each segment's reads stay pinned where their alignment crosses its ends, and no path
    leaves a band, so the true summed distance after an edit is at most the one before less the gain. Every edit at
    a site, reads `BOTH`, `LEFT` and `RIGHT`, a tandem array among them."""
    seed(303)
    var checked = 0
    var positive = 0
    for trial in range(12):
        var truth = _random(Int(random_ui64(120, 260)))
        if trial % 3 == 0:
            var array = List[UInt8]()
            for _ in range(15):
                array.extend(List[UInt8]("TGGTGA".as_bytes()))
            truth = _joined(_cut(truth, 0, 80), array, _cut(truth, 80, len(truth)))
        var consensus = _mutated(truth, 0.05)
        var reads = List[List[UInt8]]()
        var anchors = List[Int]()
        var members = List[Int]()
        for k in range(10):
            var read = _mutated(truth, 0.08)
            var anchor = BOTH
            if k % 4 == 1:
                anchor = LEFT
                read = _cut(read, 0, Int(random_ui64(UInt64(len(read) // 3), UInt64(len(read)))))
            elif k % 4 == 2:
                anchor = RIGHT
                read = _cut(read, Int(random_ui64(0, UInt64(2 * len(read) // 3))), len(read))
            reads.append(read^)
            anchors.append(anchor)
            members.append(k)
        var total = 0
        var edits = _edit_gains(consensus, reads, members, anchors, False, total)
        var before = _summed(consensus, reads, members, anchors)
        assert_equal(total, before)
        for edit in edits:
            # Every edit `polish` could take (a positive gain), and one in five of the rest.
            if edit.gain <= 0 and random_ui64(0, 4) > 0:
                continue
            var after = _summed(_apply(consensus, edit), reads, members, anchors)
            assert_true(Int(edit.gain) <= before - after, String(t"trial {trial}: edit at {edit.start}..{edit.end}"))
            checked += 1
            positive += Int(edit.gain > 0)
    assert_true(checked > 200 and positive > 10, String(t"{checked} checked, {positive} positive"))


def test_edit_stage_never_raises_the_summed_distance() raises:
    """Oracle: karan's distance and the plain DP. The edit-distance stage alone (no likelihood rounds, no model; its
    tie-lengthening included) never leaves the reads' summed distance above the starting consensus's, with reads
    anchored at both ends, at one, and duplicated. Error rates stay under `OUTLIER`, so every read takes part."""
    seed(404)
    for trial in range(25):
        var truth = _random(Int(random_ui64(30, 500)))
        var start = _mutated(truth, 0.08)
        var reads = List[List[UInt8]]()
        var anchors = List[Int]()
        var members = List[Int]()
        for k in range(Int(random_ui64(2, 12))):
            var read = _mutated(truth, 0.06)
            var anchor = BOTH
            if trial % 2 == 1 and k % 3 == 1:
                anchor = LEFT
                read = _cut(read, 0, len(read) * 2 // 3)
            elif trial % 2 == 1 and k % 3 == 2:
                anchor = RIGHT
                read = _cut(read, len(read) // 3, len(read))
            reads.append(read.copy())
            anchors.append(anchor)
            members.append(len(reads) - 1)
            if k % 4 == 0:
                reads.append(read^)
                anchors.append(anchor)
                members.append(len(reads) - 1)
        var polished = polish(start, reads, members, 30, likely_rounds=0, anchors=anchors)
        var before = _summed(start, reads, members, anchors)
        var after = _summed(polished, reads, members, anchors)
        assert_true(after <= before, String(t"trial {trial}: {before} -> {after}"))


def test_a_tied_run_is_taken_longer_at_no_cost() raises:
    """Oracle: karan's distance. Two reads put a run at 5 letters, two at 6, so both lengths cost the reads the same
    summed distance: the edit stage takes neither edit, and `_lengthen_ties` writes the run 6 long, the summed
    distance unchanged."""
    seed(505)
    var left = _random(60)
    var right = _random(60)
    var five = left.copy()
    five.extend(List[UInt8]("CAAAAAC".as_bytes()))
    five.extend(right.copy())
    var six = left.copy()
    six.extend(List[UInt8]("CAAAAAAC".as_bytes()))
    six.extend(right.copy())
    var reads: List[List[UInt8]] = [five.copy(), five.copy(), six.copy(), six.copy()]
    var members: List[Int] = [0, 1, 2, 3]
    var anchors = List[Int]()
    var polished = polish(five, reads, members, 5, likely_rounds=0)
    assert_equal(_text(polished), _text(six))
    assert_equal(_summed(polished, reads, members, anchors), _summed(five, reads, members, anchors))


# ---------------------------------------------------------------------------------------------------------------------
# Pair-HMM stage


def test_likelihood_gains_equal_the_forward_oracle() raises:
    """Oracle: an unbanded forward algorithm for the pair HMM (`_log_likelihood`). On one segment whose reads' bands
    cover their whole matrices, every edit's gain equals the reads' summed log-likelihood after it less before it,
    to 1e-9 a nat."""
    seed(606)
    var checked = 0
    for trial in range(40):
        var truth = _random(Int(random_ui64(4, 18)))
        if trial % 4 == 0:
            truth = (
                List[UInt8]("GTGT".as_bytes()) + _random(Int(random_ui64(2, 8))) + List[UInt8]("AAGAAGAAG".as_bytes())
            )
        var consensus = _mutated(truth, 0.2)
        var reads = List[List[UInt8]]()
        var members = List[Int]()
        var want = Int(random_ui64(1, 6))
        while len(reads) < want:
            var read = _mutated(truth, 0.2)
            if len(read) > 24:
                continue
            reads.append(read^)
            members.append(len(reads) - 1)
        if len(consensus) == 0 or len(consensus) > 24:
            continue
        var pd = 0.001 + Float64(random_ui64(0, 1000)) / 4000.0
        var pi = 0.001 + Float64(random_ui64(0, 1000)) / 4000.0
        var ps = 0.001 + Float64(random_ui64(0, 1000)) / 4000.0
        var edits = _likely_gains(consensus, reads, members, pd, pi, ps)
        var before = _summed_likelihood(consensus, reads, members, pd, pi, ps)
        for edit in edits:
            var after = _summed_likelihood(_apply(consensus, edit), reads, members, pd, pi, ps)
            var want = after - before
            assert_true(
                abs(edit.gain - want) <= 1e-9 * max(1.0, abs(want)),
                String(t"trial {trial} {_text(consensus)} edit {edit.start}..{edit.end}: {edit.gain} vs {want}"),
            )
            checked += 1
    assert_true(checked > 2000)


def _rates(
    consensus: List[UInt8],
    reads: List[List[UInt8]],
    members: List[Int],
    mut pd: Float64,
    mut pi: Float64,
    mut ps: Float64,
) raises:
    """The rates `_likely` estimates from the reads' alignments to `consensus` (its documented formulas)."""
    var same_as = List[Int]()
    for r in range(len(reads)):
        same_as.append(r)
    var realigned = _Realigned(same_as^)
    var paths = _Paths()
    var aligner = Aligner(warm=False)
    paths.fill(aligner, realigned, consensus, reads, members, List[Int]())
    var letters = Float64(max(1, paths.spanned))
    pd = min(0.3, max(1e-4, Float64(paths.deleted) / letters))
    ps = min(0.3, max(1e-4, Float64(paths.substituted) / Float64(max(1, paths.matched + paths.substituted))))
    var per_slot = Float64(paths.inserted) / Float64(max(1, paths.spanned + len(members)))
    pi = min(0.3, max(1e-4, per_slot / (1.0 + per_slot)))


def test_one_likelihood_round_never_lowers_the_likelihood() raises:
    """Oracle: the unbanded forward algorithm. One likelihood round (no edit rounds) never leaves the reads' summed
    log-likelihood, under the rates that round estimates from the starting consensus, below the starting
    consensus's."""
    seed(707)
    var moved = 0
    for trial in range(30):
        var truth = _random(Int(random_ui64(100, 600)))
        if trial % 3 == 0:
            var array = List[UInt8]()
            for _ in range(12):
                array.extend(List[UInt8]("TGGTGA".as_bytes()))
            truth = _joined(_cut(truth, 0, 50), array, _cut(truth, 50, len(truth)))
        var start = _mutated(truth, 0.03)
        var reads = List[List[UInt8]]()
        var members = List[Int]()
        for k in range(Int(random_ui64(3, 12))):
            reads.append(_mutated(truth, 0.06))
            members.append(k)
        var pd = 0.0
        var pi = 0.0
        var ps = 0.0
        _rates(start, reads, members, pd, pi, ps)
        var polished = polish(start, reads, members, 0, likely_rounds=1)
        var before = _summed_likelihood(start, reads, members, pd, pi, ps)
        var after = _summed_likelihood(polished, reads, members, pd, pi, ps)
        assert_true(after >= before - 1e-9, String(t"trial {trial}: {before} -> {after}"))
        moved += Int(polished != start)
    assert_true(moved > 10)


# ---------------------------------------------------------------------------------------------------------------------
# Homopolymer stage


def _model() raises -> HomopolymerModel:
    return HomopolymerModel.parse(String(StringSpan(unsafe_from_utf8=Span(read_file(MODEL)))), MODEL)


def test_runs_change_only_run_lengths() raises:
    """Oracle: run-length encoding. The homopolymer stage alone (no edit or likelihood rounds) under the HiFi model
    leaves the consensus's run-length-compressed letters as they are, on reads with run-length errors, of either
    strand or unknown, with an N among the letters."""
    seed(808)
    var model = _model()
    var changed = 0
    for trial in range(20):
        var truth = _in_runs(Int(random_ui64(50, 800)))
        if trial % 5 == 0:
            truth[len(truth) // 2] = UInt8(ord("N"))
        var start = _run_noise(truth, 0.1)
        var reads = List[List[UInt8]]()
        var members = List[Int]()
        var strands = List[Int]()
        for k in range(Int(random_ui64(3, 15))):
            reads.append(_run_noise(truth, 0.05))
            members.append(k)
            strands.append(Int(random_ui64(0, 2)))
        var polished = polish(start, reads, members, 0, likely_rounds=0, homopolymers=model, strands=strands)
        assert_equal(_text(_runs_of(polished)), _text(_runs_of(start)), String(t"trial {trial}"))
        changed += Int(polished != start)
    assert_true(changed > 5)


struct _CsvModel(Movable):
    """The HiFi model's csv parsed here, apart from `HomopolymerModel`: each line's dB by its key, with Mojo's
    `atof` (which agrees with Python's float() on every value of the file)."""

    var db: Dict[Int, Float64]
    var rows: Dict[Int, Bool]
    var prior: List[Float64]
    var max_m: Int

    def __init__(out self, text: String) raises:
        self.db = Dict[Int, Float64]()
        self.rows = Dict[Int, Bool]()
        self.prior = List[Float64](length=1001, fill=0.0)
        self.max_m = 0
        var star_n = List[Bool](length=1001, fill=False)
        var first = True
        for line in text.split("\n"):
            if first:
                first = False
                continue
            if line.byte_length() == 0:
                continue
            var f = line.split(",")
            var base = _letter(f[0])
            var strand = Int(String(f[1]))
            var left = _letter(f[2])
            var right = _letter(f[3])
            var n = Int(String(f[4]))
            var m = Int(String(f[5]))
            self.max_m = max(self.max_m, m)
            self.db[Self.key(base, strand, left, right, n) * 1024 + m] = atof(String(f[8]))
            self.rows[Self.key(base, strand, left, right, n)] = True
            if left == 4 and right == 4:
                self.prior[n] += Float64(Int(String(f[6])))
                if strand == 0:
                    star_n[n] = True
        var prev = -1.0
        var total = 0.0
        for n in range(1001):
            if star_n[n]:
                self.prior[n] += 1.0
                if prev >= 0.0 and self.prior[n] > prev:
                    self.prior[n] = prev
                else:
                    prev = self.prior[n]
            total += self.prior[n]
        for n in range(1001):
            self.prior[n] = 10.0 * log10(self.prior[n] / total) if self.prior[n] > 0 else -Float64.max

    @staticmethod
    def key(base: Int, strand: Int, left: Int, right: Int, n: Int) -> Int:
        return (((base * 2 + strand) * 5 + left) * 5 + right) * 1024 + n

    def row(self, base: Int, strand: Int, left: Int, right: Int, n: Int) -> Int:
        """The flanks' row, else the any-flanks row; -1 when neither."""
        if Self.key(base, strand, left, right, n) in self.rows:
            return Self.key(base, strand, left, right, n)
        if Self.key(base, strand, 4, 4, n) in self.rows:
            return Self.key(base, strand, 4, 4, n)
        return -1

    def most_likely(
        self, base: Int, left: Int, right: Int, lengths: List[Int], strands: List[Int], mut margin: Float64
    ) raises -> Int:
        """argmax over n of log P(n) + sum log P(m | n), the shorter on ties; `margin` to the runner-up."""
        var best = -1
        var best_value = -Float64.max
        var second = -Float64.max
        var obs = List[Int](capacity=len(lengths))
        for length in lengths:
            if length >= 0:
                obs.append(length)
        var lo_n = 0
        var hi_n = 1000
        if len(obs) > 0:
            sort(obs)
            var p10 = obs[len(obs) // 10]
            var p90 = obs[len(obs) - 1 - len(obs) // 10]
            var pad = max(2, min(4, p90 // 8))
            var cand_lo = max(0, p10 - pad)
            var cand_hi = min(1000, p90 + pad)
            var any_in_window = False
            for n in range(cand_lo, cand_hi + 1):
                if (
                    self.prior[n] != -Float64.max
                    and self.row(base, 0, left, right, n) >= 0
                    and self.row(base, 1, left, right, n) >= 0
                ):
                    any_in_window = True
                    break
            if any_in_window:
                lo_n = cand_lo
                hi_n = cand_hi
        for n in range(lo_n, hi_n + 1):
            if self.prior[n] == -Float64.max:
                continue
            var r0 = self.row(base, 0, left, right, n)
            var r1 = self.row(base, 1, left, right, n)
            if r0 < 0 or r1 < 0:
                continue
            var value = self.prior[n]
            for k in range(len(lengths)):
                var m = min(max(lengths[k], 0), self.max_m)
                var a = self.db[r0 * 1024 + m]
                var b = self.db[r1 * 1024 + m]
                if strands[k] == 0:
                    value += a
                elif strands[k] == 1:
                    value += b
                else:
                    value += 10.0 * log10(0.5 * (10.0 ** (a / 10.0) + 10.0 ** (b / 10.0)))
            if value > best_value:
                second = best_value
                best_value = value
                best = n
            elif value > second:
                second = value
        margin = best_value - second
        return best


def _letter(s: StringSpan) -> Int:
    if s == "A":
        return 0
    if s == "C":
        return 1
    if s == "G":
        return 2
    if s == "T":
        return 3
    return 4


def test_most_likely_matches_a_brute_force_over_the_csv() raises:
    """Oracle: the csv parsed here (`_CsvModel`, Mojo's correctly rounded `atof`), its prior and flank fallback
    written from the model's documentation, and a brute-force argmax over n. Random runs, bases, flanks and strands
    (0, 1, unknown); no length three times or more, so the valley rule (which needs a count of 3) stays out; cases
    whose best two n lie within 1e-6 dB skipped."""
    var text = String(StringSpan(unsafe_from_utf8=Span(read_file(MODEL))))
    var model = HomopolymerModel.parse(text, MODEL)
    var csv = _CsvModel(text)
    seed(909)
    var compared = 0
    for _ in range(3000):
        var base = Int(random_ui64(0, 3))
        var left = Int(random_ui64(0, 4))
        var right = Int(random_ui64(0, 4))
        var n = Int(random_ui64(2, 40))
        var lengths = List[Int]()
        var strands = List[Int]()
        var seen = Dict[Int, Int]()
        for _ in range(Int(random_ui64(1, 12))):
            var m = max(0, n + Int(random_ui64(0, 6)) - 3)
            if seen.get(m, 0) >= 2:
                continue
            seen[m] = seen.get(m, 0) + 1
            lengths.append(m)
            strands.append(Int(random_ui64(0, 2)))
        var margin = 0.0
        var want = csv.most_likely(base, left, right, lengths, strands, margin)
        if margin < 1e-6:
            continue
        assert_equal(model.most_likely(base, left, right, lengths, strands), want)
        compared += 1
    assert_true(compared > 2500)


# ---------------------------------------------------------------------------------------------------------------------
# Segments, sites, periods


def test_periods_mask_and_sites_match_brute_force() raises:
    """Oracle: brute force from each helper's definition. `_periods`: the two shortest p in 2..max_PERIOD whose p
    letters before boundary i (inside the segment) and p after differ at no more than p // 6 places. `RepeatMask`:
    a k-mer start masked when the same k-mer of ACGT starts elsewhere within `distance`. `_segments`: boundaries
    from 0 to the end, each segment at least SEGMENT letters, no boundary within REPEAT_K of a masked k-mer.
    `_sites`: the discord within two letters at least `support` and `share` of the reads covering it."""
    seed(1010)
    for trial in range(30):
        var seq = _random(Int(random_ui64(50, 900)))
        var unit = _random(Int(random_ui64(2, 30)))
        var at = Int(random_ui64(0, UInt64(len(seq))))
        var array = List[UInt8]()
        for _ in range(Int(random_ui64(2, 10))):
            array.extend(_mutated(unit, 0.05))
        seq = _joined(_cut(seq, 0, at), array, _cut(seq, at, len(seq)))
        if trial % 4 == 0:
            seq[len(seq) // 3] = UInt8(ord("N"))
        var periods = List[Int]()
        for i in range(len(seq) + 1):
            var s = max(0, i - Int(random_ui64(0, 80)))
            _periods(seq, i, s, periods)
            var want = List[Int]()
            for p in range(2, MAX_PERIOD + 1):
                if i - p < s or i + p > len(seq) or len(want) == 2:
                    continue
                var differ = 0
                for t in range(p):
                    differ += Int(seq[i - p + t] != seq[i + t])
                if differ <= p // 6:
                    want.append(p)
            assert_equal(len(periods), len(want))
            for q in range(len(want)):
                assert_equal(periods[q], want[q])
        var k = REPEAT_K
        var mask = RepeatMask(Span(seq), k, REPEAT_DISTANCE)
        var marked = List[Bool](length=len(seq), fill=False)
        for x in range(len(seq) - k + 1):
            var clean = True
            for t in range(k):
                clean = clean and (seq[x + t] == 65 or seq[x + t] == 67 or seq[x + t] == 71 or seq[x + t] == 84)
            if not clean:
                continue
            for y in range(max(0, x - REPEAT_DISTANCE), min(len(seq) - k + 1, x + REPEAT_DISTANCE + 1)):
                if y == x:
                    continue
                var same = True
                for t in range(k):
                    same = same and seq[x + t] == seq[y + t]
                if same:
                    marked[x] = True
                    break
        for _ in range(200):
            var a = Int(random_ui64(0, UInt64(len(seq))))
            var b = Int(random_ui64(UInt64(a), UInt64(len(seq))))
            var want = False
            for x in range(a, b - k + 1):
                want = want or marked[x]
            assert_equal(mask.covers(a, b), want)
        var discord = List[Int32]()
        for _ in range(len(seq) + 1):
            discord.append(Int32(random_ui64(0, 5)))
        var bounds = _segments(seq, discord, mask)
        assert_equal(bounds[0], 0)
        assert_equal(bounds[len(bounds) - 1], len(seq))
        for g in range(1, len(bounds)):
            assert_true(bounds[g] - bounds[g - 1] >= min(SEGMENT, len(seq)))
            if g < len(bounds) - 1:
                assert_false(mask.covers(max(0, bounds[g] - k), min(len(seq), bounds[g] + k)))
        var paths = _Paths()
        paths.stride = len(seq) + 1
        paths.discord = discord.copy()
        for _ in range(len(seq) + 1):
            paths.cover.append(Int32(random_ui64(0, 12)))
        var site = List[Bool]()
        _sites(paths, 2, 0.5, site)
        for i in range(len(seq) + 1):
            var near = 0
            for q in range(max(0, i - 2), min(len(seq) + 1, i + 3)):
                near += Int(discord[q])
            var need = max(2, (Int(paths.cover[i]) + 1) // 2)
            assert_equal(site[i], near >= need, String(t"site {i}"))


# ---------------------------------------------------------------------------------------------------------------------
# Threads


def test_polish_is_the_same_at_every_thread_count() raises:
    """Oracle: the single-threaded result. `polish` at 2, 4 and 8 threads equals it letter for letter: many
    segments, one segment a long tandem array dominates (the flattened segment-by-read path), reads anchored at one
    end, duplicates, and the homopolymer model with strands; and `polish_with_scratch` reusing one scratch and aligner
    across all the cases equals fresh calls."""
    var model = _model()
    var aligner = Aligner(warm=False)
    var scratch = PolishScratch()
    for trial in range(8):
        seed(1100 + trial)
        var truth: List[UInt8]
        if trial % 4 == 0:
            var array = List[UInt8]()
            for _ in range(250):
                array.extend(List[UInt8]("TGGTGA".as_bytes()))
            truth = _joined(_random(100), array, _random(100))
        elif trial % 4 == 1:
            truth = _in_runs(2500)
        else:
            truth = _random(Int(random_ui64(200, 3000)))
        var start = _mutated(truth, 0.04)
        var reads = List[List[UInt8]]()
        var members = List[Int]()
        var anchors = List[Int]()
        var strands = List[Int]()
        for k in range(Int(random_ui64(4, 16))):
            var read = _mutated(truth, 0.05) if trial % 4 != 1 else _run_noise(truth, 0.05)
            var anchor = BOTH
            if trial % 2 == 1 and k % 3 == 1:
                anchor = LEFT
                read = _cut(read, 0, len(read) * 3 // 4)
            elif trial % 2 == 1 and k % 3 == 2:
                anchor = RIGHT
                read = _cut(read, len(read) // 4, len(read))
            reads.append(read.copy())
            members.append(len(reads) - 1)
            anchors.append(anchor)
            strands.append(k % 3)
            if k % 5 == 0:
                reads.append(read^)
                members.append(len(reads) - 1)
                anchors.append(anchor)
                strands.append(k % 3)
        var chosen = model.copy() if trial >= 4 else HomopolymerModel()
        var one = polish(
            start,
            reads,
            members,
            20,
            anchors=anchors,
            homopolymers=chosen,
            strands=strands,
            threads=1,
        )
        for threads in [2, 4, 8]:
            var many = polish(
                start,
                reads,
                members,
                20,
                anchors=anchors,
                homopolymers=chosen,
                strands=strands,
                threads=threads,
            )
            assert_equal(_text(many), _text(one), String(t"case {trial}, {threads} threads"))
        var reused = polish_with_scratch(
            aligner,
            scratch,
            start,
            reads,
            members,
            20,
            anchors=anchors,
            homopolymers=chosen,
            strands=strands,
            threads=4,
        )
        assert_equal(_text(reused), _text(one), String(t"case {trial}, reused scratch"))


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
