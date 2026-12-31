"""Polishing's second stage: one-letter and whole-unit edits kept while they raise the reads' likelihood under a pair
HMM (`_likely`), the matrices filled in the same bands as the edit distance's."""

from std.atomic import Atomic
from std.math import log
from std.sys import simd_width_of

from karan import Aligner
from karan.common import spread, thread_count

from .kernel import BOTH

from .alphabet import encode_into
from .bands import (
    _Bands,
    _LikelyWorker,
    _Paths,
    PolishScratch,
    REPEAT_DISTANCE,
    REPEAT_K,
    SLOTS,
    RepeatMask,
    _Realigned,
    _SegmentEdits,
    _active_segments,
    _applied,
    _code,
    _decode_edit,
    _longest_first_indices,
    _mark_dirty,
    _segment_blocks,
    _segments,
    _use_flat_tasks,
)

comptime MAX_COPYING = 0.7
"""Past this share of inserted letters copying a neighbour, the sequences' indels lengthen and shorten runs (as
nanopore reads' do), which the pair HMM's uniform insertions misjudge: on such read sets its edits made the
consensus worse, and `_likely` leaves it as it is. Uniform errors copy a neighbour some 45% of the time."""
comptime MIN_INSERTED = 20
"""The fewest inserted letters `MAX_COPYING`'s share is judged on: on clean reads one insertion copying its
neighbour was all of them, and the stage was left out."""
comptime MIN_LIKELY_LEN = 20
"""Minimum consensus length for pair-HMM rate estimation; shorter windows cannot reliably estimate error/copying rates."""
comptime MAX_COPYING_DEL_LEN = 60
"""Maximum consensus length for the combined inserted+deleted copying-indel guard; short single-locus windows have no
non-repetitive flanks, so deletion-dominated homopolymers stop `_likely` without affecting multi-kb regions."""
comptime RUN_GAIN = 1.0
"""A likelihood edit lengthening a run (a letter inserted beside its like, or a one-letter unit copied) gains at
least this much."""
comptime MIN_GAIN = 0.01
"""A likelihood edit gains at least this much (natural log, summed over the sequences)."""


@inline(.always)
def _log(x: Float64) -> Float64:
    return log(x) if x > 0 else -1e300


def _sites(paths: _Paths, support: Int, share: Float64, mut site: List[Bool]):
    """Per consensus boundary: whether, within two letters, `support` sequences disagree and `share` of those whose
    alignments span it."""
    var stride = paths.stride
    site.resize(stride, False)
    var near = 0
    for i in range(min(2, stride)):
        near += Int(paths.discord[i])
    for i in range(stride):
        if i + 2 < stride:
            near += Int(paths.discord[i + 2])
        if i - 3 >= 0:
            near -= Int(paths.discord[i - 3])
        site[i] = near >= max(support, Int(Float64(paths.cover[i]) * share + 0.999))


def _lengthens_run(consensus: List[UInt8], i: Int, code: Int) -> Bool:
    """Whether inserting the letter of `code` before consensus letter `i` lengthens a run of it."""
    return (i > 0 and _code(consensus[i - 1]) == code) or (i < len(consensus) and _code(consensus[i]) == code)


@fieldwise_init
struct _HmmRates(ImplicitlyCopyable, TrivialRegisterPassable):
    """Pair-HMM transition and emission probabilities for one likelihood round."""

    var pd: Float64
    var stay: Float64
    var leave: Float64
    var kept: Float64
    var right: Float64
    var wrong: Float64


struct _LikelyEdit(Copyable, Movable):
    """One segment's chosen likelihood edit (empty `has_edit=False` when none beats `MIN_GAIN`)."""

    var has_edit: Bool
    var start: Int
    var end: Int
    var text: List[UInt8]

    def __init__(out self):
        self.has_edit = False
        self.start = 0
        self.end = 0
        self.text = List[UInt8]()


def _fill_likely_forward(
    seq: List[UInt8],
    current: List[UInt8],
    s: Int,
    columns: Int,
    first: Int,
    rates: _HmmRates,
    bands: _Bands,
    mut forward: List[Float64],
    mut slotted: List[Float64],
    mut forward_scale: List[Float64],
):
    """Fills pair-HMM forward, slotted, and log-scale arrays across `columns`."""
    var c_last = columns - 1
    var pd = rates.pd
    var stay = rates.stay
    var leave = rates.leave
    var kept = rates.kept
    var right = rates.right
    var wrong = rates.wrong
    for j in range(bands.low[0], bands.high[0] + 1):
        forward[j - bands.low[0]] = 1.0 if j == first else 0.0
    forward_scale[0] = 0.0
    for c in range(columns):
        var lo = bands.low[c]
        var hi = bands.high[c]
        var at = bands.start[c]
        var h = 0.0
        for j in range(lo, hi + 1):
            h = forward[at + j - lo] + stay * h
            slotted[at + j - lo] = leave * h
        if c == c_last:
            break
        var letter = current[s + c]
        var nlo = bands.low[c + 1]
        var nhi = bands.high[c + 1]
        var nat = bands.start[c + 1]
        comptime W = simd_width_of[DType.float64]()
        var fwd_p = forward.unsafe_ptr()
        var sl_p = slotted.unsafe_ptr()
        var seq_p = seq.unsafe_ptr()
        var v_pd = SIMD[DType.float64, W](pd)
        var v_kept = SIMD[DType.float64, W](kept)
        var v_right = SIMD[DType.float64, W](right)
        var v_wrong = SIMD[DType.float64, W](wrong)
        var core_lo = max(nlo, lo + 1)
        var core_hi = min(nhi, hi)
        var most = 0.0
        var most_v = SIMD[DType.float64, W](0.0)
        var j = nlo
        while j <= nhi:
            if j >= core_lo and j + W - 1 <= core_hi:
                var match_v = seq_p.unsafe_load[width=W](j - 1).eq(letter).select(v_right, v_wrong)
                var v = (
                    sl_p.unsafe_load[width=W](at + j - lo) * v_pd
                    + (sl_p.unsafe_load[width=W](at + j - 1 - lo) * v_kept) * match_v
                )
                fwd_p.unsafe_store(nat + j - nlo, v)
                most_v = max(most_v, v)
                j += W
                continue
            var v = sl_p[unsafe_offset=at + j - lo] * pd if j >= lo and j <= hi else 0.0
            if j - 1 >= lo and j - 1 <= hi:
                v += (
                    sl_p[unsafe_offset=at + j - 1 - lo]
                    * kept
                    * (right if seq_p[unsafe_offset=j - 1] == letter else wrong)
                )
            fwd_p[unsafe_offset=nat + j - nlo] = v
            most = max(most, v)
            j += 1
        most = max(most, most_v.reduce_max())
        if most <= 0:
            most = 1e-300
        var inv_most = 1.0 / most
        var v_inv = SIMD[DType.float64, W](inv_most)
        j = nlo
        while j + W - 1 <= nhi:
            fwd_p.unsafe_store(nat + j - nlo, fwd_p.unsafe_load[width=W](nat + j - nlo) * v_inv)
            j += W
        while j <= nhi:
            fwd_p[unsafe_offset=nat + j - nlo] *= inv_most
            j += 1
        forward_scale[c + 1] = forward_scale[c] + log(most)


def _fill_likely_backward(
    seq: List[UInt8],
    current: List[UInt8],
    s: Int,
    e: Int,
    length: Int,
    columns: Int,
    first: Int,
    last: Int,
    rates: _HmmRates,
    bands: _Bands,
    mut backward: List[Float64],
    mut backward_scale: List[Float64],
) -> Float64:
    """Fills pair-HMM backward and log-scale arrays and returns the unscaled start probability."""
    var c_last = columns - 1
    var pd = rates.pd
    var stay = rates.stay
    var leave = rates.leave
    var kept = rates.kept
    var right = rates.right
    var wrong = rates.wrong
    var lo_last = bands.low[c_last]
    var at_last = bands.start[c_last]
    for j in reversed(range(lo_last, bands.high[c_last] + 1)):
        if e == length:
            backward[at_last + j - lo_last] = leave if j == last else stay * backward[at_last + j + 1 - lo_last]
        else:
            backward[at_last + j - lo_last] = 1.0 if j == last else 0.0
    backward_scale[c_last] = 0.0
    for c in reversed(range(c_last)):
        var letter = current[s + c]
        var lo = bands.low[c]
        var hi = bands.high[c]
        var at = bands.start[c]
        var nlo = bands.low[c + 1]
        var nhi = bands.high[c + 1]
        var nat = bands.start[c + 1]
        comptime WB = simd_width_of[DType.float64]()
        var bwd_p = backward.unsafe_ptr()
        var seq_p = seq.unsafe_ptr()
        var v_pd = SIMD[DType.float64, WB](pd)
        var v_kept = SIMD[DType.float64, WB](kept)
        var v_right = SIMD[DType.float64, WB](right)
        var v_wrong = SIMD[DType.float64, WB](wrong)
        var core_lo = max(lo, nlo)
        var core_hi = min(hi, nhi - 1, last - 1)
        # First pass: compute `through[j]` in SIMD into `backward[at + j - lo]`.
        var fj = lo
        while fj <= hi:
            if fj >= core_lo and fj + WB - 1 <= core_hi:
                var match_v = seq_p.unsafe_load[width=WB](fj).eq(letter).select(v_right, v_wrong)
                var tv = (
                    bwd_p.unsafe_load[width=WB](nat + fj - nlo) * v_pd
                    + (bwd_p.unsafe_load[width=WB](nat + fj + 1 - nlo) * v_kept) * match_v
                )
                bwd_p.unsafe_store(at + fj - lo, tv)
                fj += WB
                continue
            var through = pd * bwd_p[unsafe_offset=nat + fj - nlo] if fj >= nlo and fj <= nhi else 0.0
            if fj < last and fj + 1 >= nlo and fj + 1 <= nhi:
                through += (
                    kept
                    * (right if seq_p[unsafe_offset=fj] == letter else wrong)
                    * bwd_p[unsafe_offset=nat + fj + 1 - nlo]
                )
            bwd_p[unsafe_offset=at + fj - lo] = through
            fj += 1
        # Second pass: sequential horizontal `stay` recurrence + max tracking.
        var b = 0.0
        var most = 0.0
        for j in reversed(range(lo, hi + 1)):
            b = leave * bwd_p[unsafe_offset=at + j - lo] + stay * b
            bwd_p[unsafe_offset=at + j - lo] = b
            if b > most:
                most = b
        if most <= 0:
            most = 1e-300
        var inv_bmost = 1.0 / most
        var v_binv = SIMD[DType.float64, WB](inv_bmost)
        var bj = lo
        while bj + WB - 1 <= hi:
            bwd_p.unsafe_store(at + bj - lo, bwd_p.unsafe_load[width=WB](at + bj - lo) * v_binv)
            bj += WB
        while bj <= hi:
            bwd_p[unsafe_offset=at + bj - lo] *= inv_bmost
            bj += 1
        backward_scale[c] = backward_scale[c + 1] + log(most)
    return backward[bands.start[0] + first - bands.low[0]]


def _accumulate_likely_site_gains(
    seq_codes: List[UInt8],
    s: Int,
    e: Int,
    top: Int,
    columns: Int,
    first: Int,
    last: Int,
    site: List[Bool],
    rates: _HmmRates,
    bands: _Bands,
    forward: List[Float64],
    slotted: List[Float64],
    backward: List[Float64],
    forward_scale: List[Float64],
    backward_scale: List[Float64],
    base: Float64,
    mut gains: List[Float64],
):
    """Accumulates single-letter insert, delete, and substitute log-likelihood gains across site columns, keeping
    exact scalar summation order inside the bounds-check-free interior for Float64 bit-exactness."""
    var pd = rates.pd
    var kept = rates.kept
    var right = rates.right
    var wrong = rates.wrong
    var fwd_p = forward.unsafe_ptr()
    var slt_p = slotted.unsafe_ptr()
    var bwd_p = backward.unsafe_ptr()
    var cod_p = seq_codes.unsafe_ptr()
    for c in range(columns):
        var i = s + c
        if i >= top or not site[i]:
            continue
        var lo = bands.low[c]
        var hi = bands.high[c]
        var at = bands.start[c]
        var has_next = i < e
        var lo_next = bands.low[c + 1] if has_next else 0
        var hi_next = bands.high[c + 1] if has_next else -1
        var at_next = bands.start[c + 1] if has_next else 0
        var j_start = max(lo, lo_next) if has_next else lo
        var j_end = min(hi, last)
        if has_next:
            j_end = min(j_end, hi_next)

        var deleted = 0.0
        var skipped = 0.0
        var read = 0.0
        var r0 = 0.0
        var r1 = 0.0
        var r2 = 0.0
        var r3 = 0.0
        var skipped_here = 0.0
        var read_here = 0.0
        var rh0 = 0.0
        var rh1 = 0.0
        var rh2 = 0.0
        var rh3 = 0.0

        var pre_end = min(j_start, hi + 1)
        for j in range(lo, pre_end):
            var off = at + j - lo
            var after = slt_p[unsafe_offset=off]
            var code = Int(cod_p[unsafe_offset=j - first]) if j < last else 4
            skipped_here += after * bwd_p[unsafe_offset=off]
            if j < last and j + 1 <= hi:
                var u = after * bwd_p[unsafe_offset=off + 1]
                read_here += u
                if code == 0:
                    rh0 += u
                elif code == 1:
                    rh1 += u
                elif code == 2:
                    rh2 += u
                elif code == 3:
                    rh3 += u
            if has_next:
                var next = bands.at_float(backward, c + 1, j)
                deleted += fwd_p[unsafe_offset=off] * next
                skipped += after * next
                if j < last:
                    var t = after * bands.at_float(backward, c + 1, j + 1)
                    read += t
                    if code == 0:
                        r0 += t
                    elif code == 1:
                        r1 += t
                    elif code == 2:
                        r2 += t
                    elif code == 3:
                        r3 += t

        var mid_start = max(lo, j_start)
        var mid_end = max(mid_start, j_end)
        for j in range(mid_start, mid_end):
            var off = at + j - lo
            var after = slt_p[unsafe_offset=off]
            var code = Int(cod_p[unsafe_offset=j - first])
            skipped_here += after * bwd_p[unsafe_offset=off]
            var u = after * bwd_p[unsafe_offset=off + 1]
            read_here += u
            if code == 0:
                rh0 += u
            elif code == 1:
                rh1 += u
            elif code == 2:
                rh2 += u
            elif code == 3:
                rh3 += u
            if has_next:
                var noff = at_next + j - lo_next
                var next = bwd_p[unsafe_offset=noff]
                deleted += fwd_p[unsafe_offset=off] * next
                skipped += after * next
                var t = after * bwd_p[unsafe_offset=noff + 1]
                read += t
                if code == 0:
                    r0 += t
                elif code == 1:
                    r1 += t
                elif code == 2:
                    r2 += t
                elif code == 3:
                    r3 += t

        for j in range(mid_end, hi + 1):
            var off = at + j - lo
            var after = slt_p[unsafe_offset=off]
            var code = Int(cod_p[unsafe_offset=j - first]) if j < last else 4
            skipped_here += after * bwd_p[unsafe_offset=off]
            if j < last and j + 1 <= hi:
                var u = after * bwd_p[unsafe_offset=off + 1]
                read_here += u
                if code == 0:
                    rh0 += u
                elif code == 1:
                    rh1 += u
                elif code == 2:
                    rh2 += u
                elif code == 3:
                    rh3 += u
            if has_next:
                var next = bands.at_float(backward, c + 1, j)
                deleted += fwd_p[unsafe_offset=off] * next
                skipped += after * next
                if j < last:
                    var t = after * bands.at_float(backward, c + 1, j + 1)
                    read += t
                    if code == 0:
                        r0 += t
                    elif code == 1:
                        r1 += t
                    elif code == 2:
                        r2 += t
                    elif code == 3:
                        r3 += t

        var row = c * SLOTS
        var here = forward_scale[c] + backward_scale[c] - base
        var rh = [rh0, rh1, rh2, rh3]
        var base_here = pd * skipped_here
        var w_here = wrong * read_here
        var rw = right - wrong
        for x in range(4):
            var p = base_here + kept * (w_here + rw * rh[x])
            gains[row + x] += _log(p) + here
        if has_next:
            var onward = forward_scale[c] + backward_scale[c + 1] - base
            gains[row + 4] += _log(deleted) + onward
            var r_arr = [r0, r1, r2, r3]
            var base_on = pd * skipped
            var w_on = wrong * read
            for x in range(4):
                var p = base_on + kept * (w_on + rw * r_arr[x])
                gains[row + 5 + x] += _log(p) + onward


def _accumulate_likely_block_gains(
    seq: List[UInt8],
    current: List[UInt8],
    s: Int,
    last: Int,
    block_at: List[Int],
    block_period: List[Int],
    block_copy: List[Bool],
    rates: _HmmRates,
    bands: _Bands,
    forward: List[Float64],
    slotted: List[Float64],
    backward: List[Float64],
    forward_scale: List[Float64],
    backward_scale: List[Float64],
    base: Float64,
    mut copied: List[Float64],
    mut ahead: List[Float64],
    mut block_gain: List[Float64],
):
    """Accumulates whole-repeat-unit delete and copy log-likelihood gains into `block_gain`."""
    var pd = rates.pd
    var stay = rates.stay
    var leave = rates.leave
    var kept = rates.kept
    var right = rates.right
    var wrong = rates.wrong
    for b in range(len(block_at)):
        var c = block_at[b] - s
        var p = block_period[b]
        var lo = bands.low[c]
        var hi = bands.high[c]
        var at = bands.start[c]
        var total = 0.0
        var scale: Float64
        if not block_copy[b]:
            for j in range(lo, hi + 1):
                total += bands.at_float(forward, c - p, j) * backward[at + j - lo]
            scale = forward_scale[c - p] + backward_scale[c]
        else:
            var wide = min(last, hi + p)
            copied.resize(wide - lo + 1, 0.0)
            ahead.resize(wide - lo + 1, 0.0)
            for j in range(lo, wide + 1):
                copied[j - lo] = slotted[at + j - lo] if j <= hi else 0.0
            scale = forward_scale[c]
            comptime WL = simd_width_of[DType.float64]()
            var v_pd = SIMD[DType.float64, WL](pd)
            var v_kept = SIMD[DType.float64, WL](kept)
            var v_right = SIMD[DType.float64, WL](right)
            var v_wrong = SIMD[DType.float64, WL](wrong)
            var seq_p = seq.unsafe_ptr()
            var cp = copied.unsafe_ptr()
            var ap = ahead.unsafe_ptr()
            var width_n = wide - lo + 1
            for t in range(p):
                if t > 0:
                    var h = 0.0
                    for idx in range(width_n):
                        h = cp[unsafe_offset=idx] + stay * h
                        cp[unsafe_offset=idx] = leave * h
                var letter = current[s + c - p + t]
                var v0 = cp[unsafe_offset=0] * pd
                ap[unsafe_offset=0] = v0
                var most = v0 if v0 > 0.0 else 0.0
                var most_v = SIMD[DType.float64, WL](0.0)
                var j = lo + 1
                while j + WL - 1 <= wide:
                    var off = j - lo
                    var match_v = seq_p.unsafe_load[width=WL](j - 1).eq(letter).select(v_right, v_wrong)
                    var v = (
                        cp.unsafe_load[width=WL](off) * v_pd + (cp.unsafe_load[width=WL](off - 1) * v_kept) * match_v
                    )
                    ap.unsafe_store(off, v)
                    most_v = max(most_v, v)
                    j += WL
                while j <= wide:
                    var off = j - lo
                    var v = cp[unsafe_offset=off] * pd + cp[unsafe_offset=off - 1] * kept * (
                        right if seq_p[unsafe_offset=j - 1] == letter else wrong
                    )
                    ap[unsafe_offset=off] = v
                    if v > most:
                        most = v
                    j += 1
                var mv = most_v.reduce_max()
                if mv > most:
                    most = mv
                if most <= 0:
                    most = 1e-300
                var inv_most = 1.0 / most
                var v_inv = SIMD[DType.float64, WL](inv_most)
                var idx = 0
                while idx + WL <= width_n:
                    ap.unsafe_store(idx, ap.unsafe_load[width=WL](idx) * v_inv)
                    idx += WL
                while idx < width_n:
                    ap[unsafe_offset=idx] *= inv_most
                    idx += 1
                scale += log(most)
                swap(copied, ahead)
                cp = copied.unsafe_ptr()
                ap = ahead.unsafe_ptr()
            for j in range(lo, hi + 1):
                total += copied[j - lo] * backward[at + j - lo]
            scale += backward_scale[c]
        if total > 0:
            block_gain[b] += log(total) + scale - base
        else:
            block_gain[b] += Float64(p) * log(min(pd, stay * leave))


def _score_likely_read(
    paths: _Paths,
    sequences: List[List[UInt8]],
    members: List[Int],
    current: List[UInt8],
    s: Int,
    e: Int,
    top: Int,
    length: Int,
    site: List[Bool],
    block_at: List[Int],
    block_period: List[Int],
    block_copy: List[Bool],
    rates: _HmmRates,
    k: Int,
    mut bands: _Bands,
    mut forward: List[Float64],
    mut slotted: List[Float64],
    mut backward: List[Float64],
    mut forward_scale: List[Float64],
    mut backward_scale: List[Float64],
    mut copied: List[Float64],
    mut ahead: List[Float64],
    mut seq_codes: List[UInt8],
    mut gains: List[Float64],
    mut block_gain: List[Float64],
):
    """Computes read `k`'s forward/backward pair-HMM DP over segment `s..e` and adds its log-likelihood gains into
    `gains` and `block_gain`."""
    if paths.span_start[k] > s or paths.span_end[k] < e:
        return
    var columns = e - s + 1
    ref seq = sequences[members[k]]
    var kb = k * paths.stride
    var first = Int(paths.enter[kb + s])
    var last = Int(paths.enter[kb + e]) if e < length else Int(paths.leave[kb + length])
    bands.fill(paths, k, s, e, first, last)
    var cells = bands.start[columns]
    forward.resize(unsafe_uninit_length=cells)
    slotted.resize(unsafe_uninit_length=cells)
    backward.resize(unsafe_uninit_length=cells)
    forward_scale.resize(unsafe_uninit_length=columns)
    backward_scale.resize(unsafe_uninit_length=columns)
    _fill_likely_forward(seq, current, s, columns, first, rates, bands, forward, slotted, forward_scale)
    var whole = _fill_likely_backward(
        seq, current, s, e, length, columns, first, last, rates, bands, backward, backward_scale
    )
    if whole <= 0:
        return  # the read's likelihood underflowed (a long stretch of letters before the consensus): no vote
    var base = log(whole) + backward_scale[0]
    var slen = max(0, last - first)
    seq_codes.resize(unsafe_uninit_length=slen)
    if slen > 0:
        encode_into(Span(seq)[first:last], seq_codes.unsafe_ptr())
    _accumulate_likely_site_gains(
        seq_codes,
        s,
        e,
        top,
        columns,
        first,
        last,
        site,
        rates,
        bands,
        forward,
        slotted,
        backward,
        forward_scale,
        backward_scale,
        base,
        gains,
    )
    _accumulate_likely_block_gains(
        seq,
        current,
        s,
        last,
        block_at,
        block_period,
        block_copy,
        rates,
        bands,
        forward,
        slotted,
        backward,
        forward_scale,
        backward_scale,
        base,
        copied,
        ahead,
        block_gain,
    )


def _pick_likely_edit(
    current: List[UInt8],
    s: Int,
    length: Int,
    run_gain: Float64,
    gains: List[Float64],
    block_at: List[Int],
    block_period: List[Int],
    block_copy: List[Bool],
    block_gain: List[Float64],
) -> _LikelyEdit:
    """Chooses the single best likelihood edit in a segment (empty if none exceeds `MIN_GAIN`)."""
    comptime LETTERS = "ACGT"
    var best = MIN_GAIN
    var best_x = -1
    for x in range(len(gains)):
        var slot = x % SLOTS
        if slot >= 4 and s + x // SLOTS >= length:
            continue
        if slot >= 5 and _code(current[s + x // SLOTS]) == slot - 5:
            continue
        if slot < 4 and gains[x] < run_gain and _lengthens_run(current, s + x // SLOTS, slot):
            continue
        if gains[x] > best:
            best = gains[x]
            best_x = x
    for b in range(len(block_gain)):
        if block_gain[b] > best:
            best = block_gain[b]
            best_x = len(gains) + b
    var out = _LikelyEdit()
    if best_x < 0:
        return out^
    out.has_edit = True
    _decode_edit(current, s, len(gains), best_x, block_at, block_period, block_copy, out.start, out.end, out.text)
    return out^


def _zero_likely_active(cols: List[Int], n_blocks: Int, mut gains: List[Float64], mut block_gain: List[Float64]):
    """Zeroes active site rows in `gains` and all entries in `block_gain`."""
    for a_i in range(len(cols)):
        var row = cols[a_i] * SLOTS
        for si in range(SLOTS):
            gains[row + si] = 0.0
    for b in range(n_blocks):
        block_gain[b] = 0.0


def _reduce_likely_member_gains(
    cols: List[Int],
    n_gains: Int,
    bs: Int,
    gs: Int,
    goff: Int,
    boff: Int,
    count: Int,
    member_to_uniq: List[Int],
    per_read_gains: List[Float64],
    per_read_blocks: List[Float64],
    mut gains: List[Float64],
    mut block_gain: List[Float64],
):
    """Sums per-unique-read likelihood gains in exact ascending member order (`0..count-1`)."""
    gains.resize(n_gains, 0.0)
    for x in range(n_gains):
        gains[x] = 0.0
    block_gain.resize(bs, 0.0)
    for b in range(bs):
        block_gain[b] = 0.0
    for k in range(count):
        var u = member_to_uniq[k]
        var gbase = goff + u * gs
        for a_i in range(len(cols)):
            var row = cols[a_i] * SLOTS
            for si in range(SLOTS):
                gains[row + si] += per_read_gains[gbase + a_i * SLOTS + si]
        var bbase = boff + u * bs
        for b in range(bs):
            block_gain[b] += per_read_blocks[bbase + b]


def _likely_edits_by_task(
    mut scratch: PolishScratch,
    sequences: List[List[UInt8]],
    members: List[Int],
    current: List[UInt8],
    bounds: List[Int],
    active: List[Int],
    uniq_k: List[Int],
    member_to_uniq: List[Int],
    rates: _HmmRates,
    threads: Int,
    mut edits: _SegmentEdits,
):
    """The likelihood edits of a round's `active` segments, appended to `edits`: every (segment, distinct read) scored
    as a task of its own across the workers, so a few active segments (a long repeat's among them) still fill every
    thread. Each segment's gains are summed in member order, so the floats are those of one thread."""
    ref paths = scratch.paths
    ref site = scratch.site
    var length = len(current)
    var count = len(members)
    var u_count = len(uniq_k)
    var n_active = len(active)
    var run_gain = RUN_GAIN
    ref gains = scratch.likely_gains
    ref periods = scratch.periods
    ref block_gain = scratch.likely_block_gain
    # Flatten `(active_seg, unique_read)` across all workers so 1..2*threads-1 active segments (including long
    # repeat stragglers) saturate every core. Each segment reduces in exact `0..count-1` member order (bit-exact).
    var total_tasks = n_active * u_count
    var flat_workers = thread_count(threads, total_tasks)
    while len(scratch.likely_workers) < flat_workers:
        scratch.likely_workers.append(_LikelyWorker())
    var seg_s = List[Int](capacity=n_active)
    var seg_e = List[Int](capacity=n_active)
    var seg_top = List[Int](capacity=n_active)
    var seg_cols = List[List[Int]](capacity=n_active)
    var seg_block_at = List[List[Int]](capacity=n_active)
    var seg_block_period = List[List[Int]](capacity=n_active)
    var seg_block_copy = List[List[Bool]](capacity=n_active)
    var seg_gstride = List[Int](capacity=n_active)
    var seg_bstride = List[Int](capacity=n_active)
    var seg_goff = List[Int](capacity=n_active + 1)
    var seg_boff = List[Int](capacity=n_active + 1)
    seg_goff.append(0)
    seg_boff.append(0)
    for idx in range(n_active):
        var g = active[idx]
        var s = bounds[g]
        var e = bounds[g + 1]
        var top = e + 1 if e == length else e
        seg_s.append(s)
        seg_e.append(e)
        seg_top.append(top)
        var cols = List[Int]()
        for c in range(e - s + 1):
            if s + c < top and site[s + c]:
                cols.append(c)
        var bat = List[Int]()
        var bper = List[Int]()
        var bcop = List[Bool]()
        _segment_blocks(current, s, top, site, periods, bat, bper, bcop)
        var gs = len(cols) * SLOTS
        var bs = len(bat)
        seg_gstride.append(gs)
        seg_bstride.append(bs)
        seg_goff.append(seg_goff[idx] + u_count * gs)
        seg_boff.append(seg_boff[idx] + u_count * bs)
        seg_cols.append(cols^)
        seg_block_at.append(bat^)
        seg_block_period.append(bper^)
        seg_block_copy.append(bcop^)
    var seg_order = _longest_first_indices(bounds, active)
    var seg_rank = List[Int](capacity=n_active)
    for pos in range(n_active):
        seg_rank.append(Int(seg_order[pos] & 0xFFFFFFFF))
    var per_read_gains = List[Float64](length=seg_goff[n_active], fill=0.0)
    var per_read_blocks = List[Float64](length=seg_boff[n_active], fill=0.0)
    var pool = scratch.likely_workers.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var prg_p = per_read_gains.unsafe_ptr()
    var prb_p = per_read_blocks.unsafe_ptr()
    var taken = Atomic[Int64](0)

    def score_likely_flat(
        slot: Int,
    ) {
        mut taken,
        imm total_tasks,
        imm u_count,
        imm uniq_k,
        imm seg_rank,
        imm seg_s,
        imm seg_e,
        imm seg_top,
        imm seg_cols,
        imm seg_block_at,
        imm seg_block_period,
        imm seg_block_copy,
        imm seg_gstride,
        imm seg_bstride,
        imm seg_goff,
        imm seg_boff,
        imm paths,
        imm sequences,
        imm members,
        imm current,
        imm length,
        imm site,
        imm rates,
        imm pool,
        imm prg_p,
        imm prb_p,
    }:
        ref w = pool[unsafe_offset=slot]
        while True:
            var task = Int(taken.fetch_add(1))
            if task >= total_tasks:
                return
            var idx = seg_rank[task // u_count]
            var u = task % u_count
            var s = seg_s[idx]
            var e = seg_e[idx]
            var top = seg_top[idx]
            var n_gains = (top - s) * SLOTS
            var bs = seg_bstride[idx]
            w.gains.resize(n_gains, 0.0)
            w.block_gain.resize(bs, 0.0)
            ref cols = seg_cols[idx]
            _zero_likely_active(cols, bs, w.gains, w.block_gain)
            _score_likely_read(
                paths,
                sequences,
                members,
                current,
                s,
                e,
                top,
                length,
                site,
                seg_block_at[idx],
                seg_block_period[idx],
                seg_block_copy[idx],
                rates,
                uniq_k[u],
                w.bands,
                w.forward,
                w.slotted,
                w.backward,
                w.forward_scale,
                w.backward_scale,
                w.copied,
                w.ahead,
                w.seq_codes,
                w.gains,
                w.block_gain,
            )
            var gbase = seg_goff[idx] + u * seg_gstride[idx]
            for a_i in range(len(cols)):
                var row = cols[a_i] * SLOTS
                for si in range(SLOTS):
                    prg_p[unsafe_offset=gbase + a_i * SLOTS + si] = w.gains[row + si]
            var bbase = seg_boff[idx] + u * bs
            for b in range(bs):
                prb_p[unsafe_offset=bbase + b] = w.block_gain[b]

    spread(score_likely_flat, flat_workers, flat_workers)
    for idx in range(n_active):
        var s = seg_s[idx]
        var top = seg_top[idx]
        var n_gains = (top - s) * SLOTS
        var bs = seg_bstride[idx]
        var gs = seg_gstride[idx]
        var goff = seg_goff[idx]
        var boff = seg_boff[idx]
        ref cols = seg_cols[idx]
        _reduce_likely_member_gains(
            cols,
            n_gains,
            bs,
            gs,
            goff,
            boff,
            count,
            member_to_uniq,
            per_read_gains,
            per_read_blocks,
            gains,
            block_gain,
        )
        var chosen = _pick_likely_edit(
            current,
            s,
            length,
            run_gain,
            gains,
            seg_block_at[idx],
            seg_block_period[idx],
            seg_block_copy[idx],
            block_gain,
        )
        if chosen.has_edit:
            edits.add(chosen.start, chosen.end, chosen.text)


def _score_likely_segment_dedup(
    mut w: _LikelyWorker,
    paths: _Paths,
    sequences: List[List[UInt8]],
    members: List[Int],
    current: List[UInt8],
    site: List[Bool],
    rates: _HmmRates,
    s: Int,
    e: Int,
    top: Int,
    length: Int,
    count: Int,
    n_blocks: Int,
    uniq_k: List[Int],
    member_to_uniq: List[Int],
    u_count: Int,
):
    """Scores each distinct read once and accumulates gains in exact ascending member order."""
    w.active_cols.clear()
    for c in range(e - s + 1):
        if s + c < top and site[s + c]:
            w.active_cols.append(c)
    ref active_cols = w.active_cols
    var gstride = len(active_cols) * SLOTS
    w.u_gains.resize(u_count * gstride, 0.0)
    for x in range(u_count * gstride):
        w.u_gains[x] = 0.0
    w.u_blocks.resize(u_count * n_blocks, 0.0)
    for x in range(u_count * n_blocks):
        w.u_blocks[x] = 0.0
    for u in range(u_count):
        _zero_likely_active(active_cols, n_blocks, w.gains, w.block_gain)
        _score_likely_read(
            paths,
            sequences,
            members,
            current,
            s,
            e,
            top,
            length,
            site,
            w.block_at,
            w.block_period,
            w.block_copy,
            rates,
            uniq_k[u],
            w.bands,
            w.forward,
            w.slotted,
            w.backward,
            w.forward_scale,
            w.backward_scale,
            w.copied,
            w.ahead,
            w.seq_codes,
            w.gains,
            w.block_gain,
        )
        var gb = u * gstride
        for a_i in range(len(active_cols)):
            var row = active_cols[a_i] * SLOTS
            for si in range(SLOTS):
                w.u_gains[gb + a_i * SLOTS + si] = w.gains[row + si]
        var bb = u * n_blocks
        for b in range(n_blocks):
            w.u_blocks[bb + b] = w.block_gain[b]
    _zero_likely_active(active_cols, n_blocks, w.gains, w.block_gain)
    for k in range(count):
        var u = member_to_uniq[k]
        var gb = u * gstride
        for a_i in range(len(active_cols)):
            var row = active_cols[a_i] * SLOTS
            for si in range(SLOTS):
                w.gains[row + si] += w.u_gains[gb + a_i * SLOTS + si]
        var bb = u * n_blocks
        for b in range(n_blocks):
            w.block_gain[b] += w.u_blocks[bb + b]


def _score_likely_segment(
    mut w: _LikelyWorker,
    paths: _Paths,
    sequences: List[List[UInt8]],
    members: List[Int],
    current: List[UInt8],
    site: List[Bool],
    rates: _HmmRates,
    run_gain: Float64,
    s: Int,
    e: Int,
    length: Int,
    count: Int,
    uniq_k: List[Int],
    member_to_uniq: List[Int],
    u_count: Int,
) -> _LikelyEdit:
    """Scores every read (deduplicating identical members when present) for segment `s..e` and picks its edit."""
    var top = e + 1 if e == length else e
    var n_gains = (top - s) * SLOTS
    w.gains.resize(n_gains, 0.0)
    for x in range(n_gains):
        w.gains[x] = 0.0
    _segment_blocks(current, s, top, site, w.periods, w.block_at, w.block_period, w.block_copy)
    var n_blocks = len(w.block_at)
    w.block_gain.resize(n_blocks, 0.0)
    for b in range(n_blocks):
        w.block_gain[b] = 0.0
    if u_count < count:
        _score_likely_segment_dedup(
            w,
            paths,
            sequences,
            members,
            current,
            site,
            rates,
            s,
            e,
            top,
            length,
            count,
            n_blocks,
            uniq_k,
            member_to_uniq,
            u_count,
        )
    else:
        for k in range(count):
            _score_likely_read(
                paths,
                sequences,
                members,
                current,
                s,
                e,
                top,
                length,
                site,
                w.block_at,
                w.block_period,
                w.block_copy,
                rates,
                k,
                w.bands,
                w.forward,
                w.slotted,
                w.backward,
                w.forward_scale,
                w.backward_scale,
                w.copied,
                w.ahead,
                w.seq_codes,
                w.gains,
                w.block_gain,
            )
    return _pick_likely_edit(
        current, s, length, run_gain, w.gains, w.block_at, w.block_period, w.block_copy, w.block_gain
    )


def _likely_edits_by_segment(
    mut scratch: PolishScratch,
    sequences: List[List[UInt8]],
    members: List[Int],
    current: List[UInt8],
    bounds: List[Int],
    active: List[Int],
    uniq_k: List[Int],
    member_to_uniq: List[Int],
    rates: _HmmRates,
    threads: Int,
    mut edits: _SegmentEdits,
):
    """The likelihood edits of a round's `active` segments, appended to `edits`: segment by segment, each on one worker
    (one worker: the caller's thread)."""
    ref paths = scratch.paths
    ref site = scratch.site
    var length = len(current)
    var count = len(members)
    var u_count = len(uniq_k)
    var n_active = len(active)
    var run_gain = RUN_GAIN
    var seg_workers = thread_count(threads, n_active)
    while len(scratch.likely_workers) < seg_workers:
        scratch.likely_workers.append(_LikelyWorker())
    var seg_order = _longest_first_indices(bounds, active)
    var seg_edits = List[_LikelyEdit](length=n_active, fill=_LikelyEdit())
    var seg_edits_p = seg_edits.unsafe_ptr()
    var pool = scratch.likely_workers.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var taken = Atomic[Int64](0)

    def score_segments(
        slot: Int,
    ) {
        mut taken,
        imm seg_order,
        imm active,
        imm bounds,
        imm length,
        imm site,
        imm current,
        imm paths,
        imm sequences,
        imm members,
        imm count,
        imm uniq_k,
        imm member_to_uniq,
        imm u_count,
        imm rates,
        imm run_gain,
        imm pool,
        imm seg_edits_p,
    }:
        ref w = pool[unsafe_offset=slot]
        while True:
            var pos = Int(taken.fetch_add(1))
            if pos >= len(seg_order):
                return
            var idx = Int(seg_order[pos] & 0xFFFFFFFF)
            var g = active[idx]
            seg_edits_p[unsafe_offset=idx] = _score_likely_segment(
                w,
                paths,
                sequences,
                members,
                current,
                site,
                rates,
                run_gain,
                bounds[g],
                bounds[g + 1],
                length,
                count,
                uniq_k,
                member_to_uniq,
                u_count,
            )

    spread(score_segments, seg_workers, seg_workers)
    for idx in range(n_active):
        if seg_edits[idx].has_edit:
            edits.add(seg_edits[idx].start, seg_edits[idx].end, seg_edits[idx].text)


def _likely(
    mut aligner: Aligner,
    var current: List[UInt8],
    sequences: List[List[UInt8]],
    members: List[Int],
    rounds: Int,
    support: Int,
    share: Float64,
    anchors: List[Int],
    mut realigned: _Realigned,
    mut scratch: PolishScratch,
    threads: Int = 1,
) raises -> List[UInt8]:
    """The edits of `polish`, scored by the sequences' summed log-likelihood instead of their edit distance."""
    var count = len(members)
    if count == 0 or rounds <= 0 or len(current) < MIN_LIKELY_LEN:
        return current^
    ref paths = scratch.paths
    ref site = scratch.site
    var dirty = List[Bool](length=len(current) + 1, fill=True)
    var all_both = True
    var max_read_len = 0
    for k in range(count):
        var m = members[k]
        if len(anchors) > 0 and anchors[m] != BOTH:
            all_both = False
            break
        var rl = len(sequences[m])
        if rl > max_read_len:
            max_read_len = rl
    var before = List[UInt8]()
    for _ in range(rounds):
        paths.fill(aligner, realigned, current, sequences, members, anchors, threads=threads)
        if paths.inserted >= MIN_INSERTED and Float64(paths.copying) > MAX_COPYING * Float64(paths.inserted):
            break
        if len(current) <= MAX_COPYING_DEL_LEN:
            var total_indels = paths.inserted + paths.deleted
            if total_indels >= MIN_INSERTED and Float64(paths.copying + paths.copying_del) > MAX_COPYING * Float64(
                total_indels
            ):
                break
        var length = len(current)
        var letters = Float64(max(1, paths.spanned))
        var pd = min(0.3, max(1e-4, Float64(paths.deleted) / letters))
        var ps = min(0.3, max(1e-4, Float64(paths.substituted) / Float64(max(1, paths.matched + paths.substituted))))
        var per_slot = Float64(paths.inserted) / Float64(max(1, paths.spanned + count))
        var pi = min(0.3, max(1e-4, per_slot / (1.0 + per_slot)))
        var rates = _HmmRates(pd, pi / 4.0, 1.0 - pi, 1.0 - pd, 1.0 - ps, ps / 3.0)
        _sites(paths, support, share, site)
        var mask = RepeatMask()
        mask.fill(
            Span(current),
            REPEAT_K,
            REPEAT_DISTANCE,
            scratch.rm_keys,
            scratch.rm_pos,
            scratch.rm_stamp,
            scratch.rm_gen,
            scratch.rm_marked,
        )
        var bounds = _segments(current, paths.discord, mask)

        var active = _active_segments(bounds, site, dirty, length, paths, count, True)

        # Deduplicate identical members (same letters and anchor via `realigned.same_as`) so pair-HMM DP runs once
        # per distinct read and accumulates in exact ascending member order (100% Float64 bit-exact).
        var uniq_k = List[Int](capacity=count)
        var member_to_uniq = List[Int](length=count, fill=0)
        var seen_first = List[Int](length=len(sequences), fill=-1)
        for k in range(count):
            var first = realigned.same_as[members[k]]
            var u = seen_first[first]
            if u < 0:
                u = len(uniq_k)
                seen_first[first] = u
                uniq_k.append(k)
            member_to_uniq[k] = u
        var u_count = len(uniq_k)

        var edits = _SegmentEdits()
        var n_active = len(active)
        if _use_flat_tasks(threads, n_active, u_count):
            _likely_edits_by_task(
                scratch, sequences, members, current, bounds, active, uniq_k, member_to_uniq, rates, threads, edits
            )
        elif n_active > 0:
            _likely_edits_by_segment(
                scratch, sequences, members, current, bounds, active, uniq_k, member_to_uniq, rates, threads, edits
            )
        if len(edits.starts) == 0:
            break
        var marks = List[Int]()
        var next = _applied(current, edits, marks)
        if all_both and len(current) <= max_read_len and len(next) > max_read_len:
            break
        if next == before:
            break
        before = current^
        current = next^
        dirty = _mark_dirty(len(current), marks)
    return current^
