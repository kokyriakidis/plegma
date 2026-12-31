"""Consensus polishing: one-letter and whole-repeat-unit edits to a consensus, each kept when it lowers the sequences'
summed edit distance to it, followed by pair-HMM likelihood polishing (`likelihood.mojo`) and empirical homopolymer
run-length repair (`run_lengths.mojo`)."""

from std.atomic import Atomic
from std.math import iota
from std.sys import simd_width_of

from karan import Aligner
from karan.common import spread, thread_count

from .alphabet import encode_into
from .bands import (
    APART,
    FAR,
    INF,
    MAX_KEEP_ALL_SPAN,
    MIN_OUTLIER_SPAN,
    OUTLIER,
    SHORT_INDEL_MAX_EXCESS,
    SHORT_INDEL_OUTLIER_SPAN,
    REPEAT_DISTANCE,
    REPEAT_K,
    SLOTS,
    PolishScratch,
    RepeatMask,
    _Bands,
    _EditWorker,
    _Paths,
    _Realigned,
    _SegmentEdits,
    _active_segments,
    _applied,
    _backward_column,
    _code,
    _decode_edit,
    _edit_span,
    _forward_column,
    _longest_first_indices,
    _mark_dirty,
    _segments,
    _segment_blocks,
    _use_flat_tasks,
    past_the_end,
)
from .homopolymer import HomopolymerModel
from .kernel import BOTH
from .likelihood import _likely, _sites
from .run_lengths import _groups, _lengthen_ties, _runs
from .trace import POLISH, Trace


@inline(.always)
def _same(seq: List[UInt8], first: Int, last: Int, consensus: List[UInt8], s: Int, e: Int) -> Bool:
    """Whether read letters first ..< last are consensus letters s ..< e exactly."""
    if last - first != e - s:
        return False
    for t in range(e - s):
        if seq[first + t] != consensus[s + t]:
            return False
    return True


def _fill_edit_exact_gains(
    current: List[UInt8],
    s: Int,
    e: Int,
    top: Int,
    columns: Int,
    site: List[Bool],
    block_at: List[Int],
    block_period: List[Int],
    wk: Int32,
    mut gains: List[Int32],
    mut block_gain: List[Int32],
    gain_base: Int,
    block_base: Int,
):
    """Applies exact-match negative gains when a read spans `s..e` with no edits."""
    for c in range(columns):
        var i = s + c
        if i >= top or not site[i]:
            continue
        var row = gain_base + c * SLOTS
        for x in range(4):
            gains[row + x] -= wk
        if i < e:
            gains[row + 4] -= wk
            var own = _code(current[i])
            for x in range(4):
                gains[row + 5 + x] -= Int32(0) if x == own else wk
    for b in range(len(block_at)):
        block_gain[block_base + b] -= wk * Int32(block_period[b])


def _fill_edit_dp(
    paths: _Paths,
    seq: List[UInt8],
    current: List[UInt8],
    s: Int,
    e: Int,
    k: Int,
    first: Int,
    last: Int,
    free_start: Bool,
    free_end: Bool,
    mut bands: _Bands,
    mut forward: List[Int32],
    mut backward: List[Int32],
) -> Int32:
    """Fills forward and backward edit-distance matrices in `bands` and returns the baseline segment cost."""
    var columns = e - s + 1
    var c_last = columns - 1
    bands.fill(paths, k, s, e, first, last)
    forward.resize(bands.start[columns], INF)
    for j in range(bands.low[0], bands.high[0] + 1):
        forward[j - bands.low[0]] = Int32(j - first)
    for c in range(c_last):
        var letter = current[s + c]
        var lo = bands.low[c + 1]
        var at = bands.start[c + 1]
        _forward_column(forward, bands, c, seq, letter, first)
        if free_start and first >= lo and first <= bands.high[c + 1]:
            forward[at + first - lo] = 0
        if free_end and last >= lo and last <= bands.high[c + 1]:
            forward[at + last - lo] = min(forward[at + last - lo], bands.at(forward, c, last))
    backward.resize(bands.start[columns], INF)
    for j in range(bands.low[c_last], bands.high[c_last] + 1):
        backward[bands.start[c_last] + j - bands.low[c_last]] = Int32(last - j)
    for c in reversed(range(c_last)):
        _backward_column(backward, bands, c, seq, current[s + c], first, last, free_start, free_end)
    return backward[bands.start[0]]


def _accumulate_edit_site_gains(
    seq_codes: List[UInt8],
    s: Int,
    e: Int,
    top: Int,
    columns: Int,
    site: List[Bool],
    first: Int,
    last: Int,
    free_start: Bool,
    free_end: Bool,
    bands: _Bands,
    forward: List[Int32],
    backward: List[Int32],
    base: Int32,
    wk: Int32,
    mut gains: List[Int32],
    gain_base: Int,
):
    """Accumulates single-letter insert, delete, and substitute edit-distance gains across site columns using SIMD."""
    comptime W = simd_width_of[DType.int32]()
    comptime Vec = SIMD[DType.int32, W]
    comptime VecU8 = SIMD[DType.uint8, W]
    var inf_v = Vec(INF)
    var fwd_p = forward.unsafe_ptr()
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

        var kept = INF
        var inserted = INF
        var inserted_by = SIMD[DType.int32, 4](INF)
        var deleted = INF
        var through = INF
        var through_by = SIMD[DType.int32, 4](INF)

        var pre_end = min(j_start, hi + 1)
        for j in range(lo, pre_end):
            var f = fwd_p[unsafe_offset=at + j - lo]
            if f >= INF:
                continue
            kept = min(kept, f + bwd_p[unsafe_offset=at + j - lo])
            if has_next:
                deleted = min(deleted, f + bands.at(backward, c + 1, j))
            if j < last:
                var code = Int(cod_p[unsafe_offset=j - first])
                var u = f + bwd_p[unsafe_offset=at + j + 1 - lo] if j + 1 <= hi else INF
                inserted = min(inserted, u)
                if code < 4:
                    inserted_by[code] = min(inserted_by[code], u)
                if has_next:
                    var t = f + bands.at(backward, c + 1, j + 1)
                    through = min(through, t)
                    if code < 4:
                        through_by[code] = min(through_by[code], t)

        var vec_start = max(lo, j_start)
        var j = vec_start
        if j + W <= j_end:
            var kept_v = inf_v
            var ins_v = inf_v
            var ins0 = inf_v
            var ins1 = inf_v
            var ins2 = inf_v
            var ins3 = inf_v
            var del_v = inf_v
            var thr_v = inf_v
            var thr0 = inf_v
            var thr1 = inf_v
            var thr2 = inf_v
            var thr3 = inf_v
            while j + W <= j_end:
                var off = at + j - lo
                var f = fwd_p.unsafe_load[width=W](off)
                var valid = f.lt(inf_v)
                var b0 = bwd_p.unsafe_load[width=W](off)
                var b1 = bwd_p.unsafe_load[width=W](off + 1)
                kept_v = min(kept_v, valid.select(f + b0, inf_v))
                var u = valid.select(f + b1, inf_v)
                ins_v = min(ins_v, u)
                var cv = cod_p.unsafe_load[width=W](j - first)
                ins0 = min(ins0, cv.eq(VecU8(0)).select(u, inf_v))
                ins1 = min(ins1, cv.eq(VecU8(1)).select(u, inf_v))
                ins2 = min(ins2, cv.eq(VecU8(2)).select(u, inf_v))
                ins3 = min(ins3, cv.eq(VecU8(3)).select(u, inf_v))
                if has_next:
                    var noff = at_next + j - lo_next
                    var bn0 = bwd_p.unsafe_load[width=W](noff)
                    var bn1 = bwd_p.unsafe_load[width=W](noff + 1)
                    del_v = min(del_v, valid.select(f + bn0, inf_v))
                    var t = valid.select(f + bn1, inf_v)
                    thr_v = min(thr_v, t)
                    thr0 = min(thr0, cv.eq(VecU8(0)).select(t, inf_v))
                    thr1 = min(thr1, cv.eq(VecU8(1)).select(t, inf_v))
                    thr2 = min(thr2, cv.eq(VecU8(2)).select(t, inf_v))
                    thr3 = min(thr3, cv.eq(VecU8(3)).select(t, inf_v))
                j += W
            kept = min(kept, kept_v.reduce_min())
            inserted = min(inserted, ins_v.reduce_min())
            inserted_by[0] = min(inserted_by[0], ins0.reduce_min())
            inserted_by[1] = min(inserted_by[1], ins1.reduce_min())
            inserted_by[2] = min(inserted_by[2], ins2.reduce_min())
            inserted_by[3] = min(inserted_by[3], ins3.reduce_min())
            if has_next:
                deleted = min(deleted, del_v.reduce_min())
                through = min(through, thr_v.reduce_min())
                through_by[0] = min(through_by[0], thr0.reduce_min())
                through_by[1] = min(through_by[1], thr1.reduce_min())
                through_by[2] = min(through_by[2], thr2.reduce_min())
                through_by[3] = min(through_by[3], thr3.reduce_min())

        while j <= hi:
            var f = fwd_p[unsafe_offset=at + j - lo]
            if f < INF:
                kept = min(kept, f + bwd_p[unsafe_offset=at + j - lo])
                if has_next:
                    deleted = min(deleted, f + bands.at(backward, c + 1, j))
                if j < last:
                    var code = Int(cod_p[unsafe_offset=j - first])
                    var u = f + bwd_p[unsafe_offset=at + j + 1 - lo] if j + 1 <= hi else INF
                    inserted = min(inserted, u)
                    if code < 4:
                        inserted_by[code] = min(inserted_by[code], u)
                    if has_next:
                        var t = f + bands.at(backward, c + 1, j + 1)
                        through = min(through, t)
                        if code < 4:
                            through_by[code] = min(through_by[code], t)
            j += 1

        var unread = INF
        var unread_next = INF
        if free_end and last >= lo and last <= hi:
            var f = fwd_p[unsafe_offset=at + last - lo]
            unread = f + bwd_p[unsafe_offset=at + last - lo]
            if has_next:
                unread_next = f + bands.at(backward, c + 1, last)
        if free_start and first >= lo and first <= hi:
            var f = fwd_p[unsafe_offset=at + first - lo]
            unread = min(unread, f + bwd_p[unsafe_offset=at + first - lo])
            if has_next:
                unread_next = min(unread_next, f + bands.at(backward, c + 1, first))
        var row = gain_base + c * SLOTS
        for x in range(4):
            gains[row + x] += wk * (base - min(min(kept + 1, unread), min(inserted + 1, inserted_by[x])))
        if has_next:
            gains[row + 4] += wk * (base - deleted)
            for x in range(4):
                gains[row + 5 + x] += wk * (base - min(min(deleted + 1, unread_next), min(through + 1, through_by[x])))


@inline(.always)
def _block_up[k: Int, W: Int](v: SIMD[DType.int32, W]) -> SIMD[DType.int32, W]:
    """`v` moved `k` lanes up (lane i + k holds lane i), `FAR` below."""
    return SIMD[DType.int32, W](FAR).join(v).slice[W, offset=W - k]()


@inline(.always)
def _block_prefix_min_up[W: Int](var y: SIMD[DType.int32, W]) -> SIMD[DType.int32, W]:
    """Inclusive running minimum from lane 0 to lane W - 1."""
    comptime if W >= 2:
        y = min(y, _block_up[1, W](y))
    comptime if W >= 4:
        y = min(y, _block_up[2, W](y))
    comptime if W >= 8:
        y = min(y, _block_up[4, W](y))
    comptime if W >= 16:
        y = min(y, _block_up[8, W](y))
    comptime if W >= 32:
        y = min(y, _block_up[16, W](y))
    return y


@inline(.always)
def _block_shift_vec[W: Int](prev_v: SIMD[DType.int32, W], cur_v: SIMD[DType.int32, W]) -> SIMD[DType.int32, W]:
    """Vector `[prev_v[W - 1], cur_v[0], ..., cur_v[W - 2]]`."""
    return prev_v.join(cur_v).slice[W, offset=W - 1]()


def _copy_block_reg3w[
    W: Int
](
    fwd: Pointer[Int32, _],
    bwd: Pointer[Int32, _],
    seq_p: Pointer[UInt8, _],
    cur_p: Pointer[UInt8, _],
    p: Int,
    lo: Int,
    has_fs: Bool,
) -> Int32:
    """Register-resident repeat-copy DP in offset-shifted `u[off] = d[off] - off` coordinates for `width_n == 1 + 3 * W`
    without a free end at `hi`."""
    comptime Vec = SIMD[DType.int32, W]
    var o1 = Vec(Int32(1)) + iota[DType.int32, W]()
    var o2 = o1 + Int32(W)
    var o3 = o2 + Int32(W)
    var u0 = fwd[unsafe_offset=0]
    var u1 = fwd.unsafe_load[width=W](1) - o1
    var u2 = fwd.unsafe_load[width=W](1 + W) - o2
    var u3 = fwd.unsafe_load[width=W](1 + 2 * W) - o3
    var s1 = seq_p.unsafe_load[width=W](lo)
    var s2 = seq_p.unsafe_load[width=W](lo + W)
    var s3 = seq_p.unsafe_load[width=W](lo + 2 * W)
    for t in range(p):
        var letter = cur_p[unsafe_offset=t]
        var n0 = Int32(0) if has_fs else (u0 + 1)
        var d1 = _block_shift_vec[W](Vec(u0), u1) - s1.eq(letter).cast[DType.int32]()
        var n1 = min(_block_prefix_min_up[W](min(u1 + 1, d1)), Vec(n0))

        var d2 = _block_shift_vec[W](u1, u2) - s2.eq(letter).cast[DType.int32]()
        var n2 = min(_block_prefix_min_up[W](min(u2 + 1, d2)), Vec(n1[W - 1]))

        var d3 = _block_shift_vec[W](u2, u3) - s3.eq(letter).cast[DType.int32]()
        var n3 = min(_block_prefix_min_up[W](min(u3 + 1, d3)), Vec(n2[W - 1]))

        u0 = n0
        u1 = n1
        u2 = n2
        u3 = n3
    var b1 = (u1 + o1) + bwd.unsafe_load[width=W](1)
    var b2 = (u2 + o2) + bwd.unsafe_load[width=W](1 + W)
    var b3 = (u3 + o3) + bwd.unsafe_load[width=W](1 + 2 * W)
    return min(u0 + bwd[unsafe_offset=0], min(min(b1, b2), b3).reduce_min())


@inline(.always)
def _copy_block_u_step[
    W: Int, from_raw: Bool
](
    cp: Pointer[Int32, _],
    ap: MutPointer[Int32, _],
    seq_p: Pointer[UInt8, _],
    lo: Int,
    width_n: Int,
    letter: UInt8,
    has_fs: Bool,
    has_fe: Bool,
    end_off: Int,
    last: Int,
):
    """One fused DP + prefix-min step writing shifted `u[off] = d[off] - off` into `ap`."""
    comptime Vec = SIMD[DType.int32, W]
    comptime HW = W // 2
    comptime HVec = SIMD[DType.int32, HW]
    var c0 = cp[unsafe_offset=0]
    var v0 = Int32(0) if has_fs else (c0 if (has_fe and width_n == 1) else (c0 + 1))
    ap[unsafe_offset=0] = v0
    var above_v = Vec(v0)
    var prev_v_in = Vec(c0)
    var offs = Vec(Int32(1)) + iota[DType.int32, W]()
    var off = 1
    while off + W <= end_off:
        var cur = cp.unsafe_load[width=W](off)
        var left = _block_shift_vec[W](prev_v_in, cur)
        prev_v_in = cur
        var y: Vec
        comptime if from_raw:
            var diag = left + seq_p.unsafe_load[width=W](lo + off - 1).ne(letter).cast[DType.int32]()
            y = _block_prefix_min_up[W](min(cur + 1, diag) - offs)
            offs += Int32(W)
        else:
            var diag = left - seq_p.unsafe_load[width=W](lo + off - 1).eq(letter).cast[DType.int32]()
            y = _block_prefix_min_up[W](min(cur + 1, diag))
        var res = min(y, above_v)
        above_v = Vec(res[W - 1])
        ap.unsafe_store(off, res)
        off += W
    var above_y = above_v[0]
    comptime if W >= 16:
        if off + HW <= end_off:
            var cur = cp.unsafe_load[width=HW](off)
            var left = cp.unsafe_load[width=HW](off - 1)
            var hy: HVec
            comptime if from_raw:
                var hoffs = HVec(Int32(off)) + iota[DType.int32, HW]()
                var diag = left + seq_p.unsafe_load[width=HW](lo + off - 1).ne(letter).cast[DType.int32]()
                hy = _block_prefix_min_up[HW](min(cur + 1, diag) - hoffs)
            else:
                var diag = left - seq_p.unsafe_load[width=HW](lo + off - 1).eq(letter).cast[DType.int32]()
                hy = _block_prefix_min_up[HW](min(cur + 1, diag))
            var hres = min(hy, HVec(above_y))
            above_y = hres[HW - 1]
            ap.unsafe_store(off, hres)
            off += HW
    while off < end_off:
        var y_cur: Int32
        comptime if from_raw:
            var v = min(
                cp[unsafe_offset=off] + 1,
                cp[unsafe_offset=off - 1] + Int32(1 if seq_p[unsafe_offset=lo + off - 1] != letter else 0),
            )
            y_cur = min(v - Int32(off), above_y)
        else:
            var v = min(
                cp[unsafe_offset=off] + 1,
                cp[unsafe_offset=off - 1] - Int32(1 if seq_p[unsafe_offset=lo + off - 1] == letter else 0),
            )
            y_cur = min(v, above_y)
        ap[unsafe_offset=off] = y_cur
        above_y = y_cur
        off += 1
    if has_fe and width_n > 1:
        var off_last = width_n - 1
        comptime if from_raw:
            var stay_v = min(
                cp[unsafe_offset=off_last],
                cp[unsafe_offset=off_last - 1] + Int32(1 if seq_p[unsafe_offset=last - 1] != letter else 0),
            )
            ap[unsafe_offset=off_last] = min(stay_v - Int32(off_last), above_y)
        else:
            var stay_v = min(
                cp[unsafe_offset=off_last],
                cp[unsafe_offset=off_last - 1] - Int32(1 if seq_p[unsafe_offset=last - 1] == letter else 0),
            )
            ap[unsafe_offset=off_last] = min(stay_v, above_y)


@inline(.always)
def _copy_block_u_final[
    W: Int, from_raw: Bool
](
    cp: Pointer[Int32, _],
    bwd_p: Pointer[Int32, _],
    seq_p: Pointer[UInt8, _],
    at: Int,
    lo: Int,
    width_n: Int,
    letter: UInt8,
    has_fs: Bool,
    has_fe: Bool,
    end_off: Int,
    last: Int,
) -> Int32:
    """Final fused DP + prefix-min step reduced directly against `bwd_p` without storing the row."""
    comptime Vec = SIMD[DType.int32, W]
    comptime HW = W // 2
    comptime HVec = SIMD[DType.int32, HW]
    var c0 = cp[unsafe_offset=0]
    var v0 = Int32(0) if has_fs else (c0 if (has_fe and width_n == 1) else (c0 + 1))
    var best = v0 + bwd_p[unsafe_offset=at]
    var best_v = Vec(INF)
    var above_v = Vec(v0)
    var prev_v_in = Vec(c0)
    var offs = Vec(Int32(1)) + iota[DType.int32, W]()
    var off = 1
    while off + W <= end_off:
        var cur = cp.unsafe_load[width=W](off)
        var left = _block_shift_vec[W](prev_v_in, cur)
        prev_v_in = cur
        var y: Vec
        comptime if from_raw:
            var diag = left + seq_p.unsafe_load[width=W](lo + off - 1).ne(letter).cast[DType.int32]()
            y = _block_prefix_min_up[W](min(cur + 1, diag) - offs)
        else:
            var diag = left - seq_p.unsafe_load[width=W](lo + off - 1).eq(letter).cast[DType.int32]()
            y = _block_prefix_min_up[W](min(cur + 1, diag))
        var res = min(y, above_v)
        above_v = Vec(res[W - 1])
        best_v = min(best_v, (res + offs) + bwd_p.unsafe_load[width=W](at + off))
        off += W
        offs += Int32(W)
    var above_y = above_v[0]
    comptime if W >= 16:
        if off + HW <= end_off:
            var hoffs = HVec(Int32(off)) + iota[DType.int32, HW]()
            var cur = cp.unsafe_load[width=HW](off)
            var left = cp.unsafe_load[width=HW](off - 1)
            var hy: HVec
            comptime if from_raw:
                var diag = left + seq_p.unsafe_load[width=HW](lo + off - 1).ne(letter).cast[DType.int32]()
                hy = _block_prefix_min_up[HW](min(cur + 1, diag) - hoffs)
            else:
                var diag = left - seq_p.unsafe_load[width=HW](lo + off - 1).eq(letter).cast[DType.int32]()
                hy = _block_prefix_min_up[HW](min(cur + 1, diag))
            var hres = min(hy, HVec(above_y))
            above_y = hres[HW - 1]
            best = min(best, ((hres + hoffs) + bwd_p.unsafe_load[width=HW](at + off)).reduce_min())
            off += HW
    while off < end_off:
        var y_cur: Int32
        comptime if from_raw:
            var v = min(
                cp[unsafe_offset=off] + 1,
                cp[unsafe_offset=off - 1] + Int32(1 if seq_p[unsafe_offset=lo + off - 1] != letter else 0),
            )
            y_cur = min(v - Int32(off), above_y)
        else:
            var v = min(
                cp[unsafe_offset=off] + 1,
                cp[unsafe_offset=off - 1] - Int32(1 if seq_p[unsafe_offset=lo + off - 1] == letter else 0),
            )
            y_cur = min(v, above_y)
        best = min(best, (y_cur + Int32(off)) + bwd_p[unsafe_offset=at + off])
        above_y = y_cur
        off += 1
    if has_fe and width_n > 1:
        var off_last = width_n - 1
        var y_cur: Int32
        comptime if from_raw:
            var stay_v = min(
                cp[unsafe_offset=off_last],
                cp[unsafe_offset=off_last - 1] + Int32(1 if seq_p[unsafe_offset=last - 1] != letter else 0),
            )
            y_cur = min(stay_v - Int32(off_last), above_y)
        else:
            var stay_v = min(
                cp[unsafe_offset=off_last],
                cp[unsafe_offset=off_last - 1] - Int32(1 if seq_p[unsafe_offset=last - 1] == letter else 0),
            )
            y_cur = min(stay_v, above_y)
        best = min(best, (y_cur + Int32(off_last)) + bwd_p[unsafe_offset=at + off_last])
    return min(best, best_v.reduce_min())


def _copy_block_general[
    W: Int
](
    fwd_at: Pointer[Int32, _],
    bwd_p: Pointer[Int32, _],
    seq_p: Pointer[UInt8, _],
    cur_p: Pointer[UInt8, _],
    at: Int,
    lo: Int,
    width_n: Int,
    p: Int,
    has_fs: Bool,
    has_fe: Bool,
    last: Int,
    mut copied: List[Int32],
    mut ahead: List[Int32],
) -> Int32:
    """General fused repeat-copy DP for arbitrary band width `width_n` (including free ends)."""
    var end_off = width_n - 1 if has_fe else width_n
    if p == 1:
        return _copy_block_u_final[W, True](
            fwd_at, bwd_p, seq_p, at, lo, width_n, cur_p[unsafe_offset=0], has_fs, has_fe, end_off, last
        )
    copied.resize(unsafe_uninit_length=width_n)
    ahead.resize(unsafe_uninit_length=width_n)
    _copy_block_u_step[W, True](
        fwd_at, copied.unsafe_ptr(), seq_p, lo, width_n, cur_p[unsafe_offset=0], has_fs, has_fe, end_off, last
    )
    for t in range(1, p - 1):
        _copy_block_u_step[W, False](
            copied.unsafe_ptr(),
            ahead.unsafe_ptr(),
            seq_p,
            lo,
            width_n,
            cur_p[unsafe_offset=t],
            has_fs,
            has_fe,
            end_off,
            last,
        )
        swap(copied, ahead)
    return _copy_block_u_final[W, False](
        copied.unsafe_ptr(), bwd_p, seq_p, at, lo, width_n, cur_p[unsafe_offset=p - 1], has_fs, has_fe, end_off, last
    )


def _accumulate_edit_block_gains(
    seq: List[UInt8],
    current: List[UInt8],
    s: Int,
    first: Int,
    last: Int,
    free_start: Bool,
    free_end: Bool,
    block_at: List[Int],
    block_period: List[Int],
    block_copy: List[Bool],
    bands: _Bands,
    forward: List[Int32],
    backward: List[Int32],
    base: Int32,
    wk: Int32,
    mut copied: List[Int32],
    mut ahead: List[Int32],
    mut block_gain: List[Int32],
    block_base: Int,
):
    """Accumulates whole-repeat-unit delete and copy edit-distance gains into `block_gain`."""
    comptime W = simd_width_of[DType.int32]()
    comptime Vec = SIMD[DType.int32, W]
    comptime HW = W // 2
    var seq_p = seq.unsafe_ptr()
    var cur_p = current.unsafe_ptr()
    var bwd_p = backward.unsafe_ptr()
    var fwd_p = forward.unsafe_ptr()
    for b in range(len(block_at)):
        var c = block_at[b] - s
        var p = block_period[b]
        var lo = bands.low[c]
        var hi = bands.high[c]
        var at = bands.start[c]
        var best = INF
        if not block_copy[b]:
            var plo = bands.low[c - p]
            var phi = bands.high[c - p]
            var pat = bands.start[c - p]
            var core_lo = max(lo, plo)
            var core_hi = min(hi, phi)
            var best_v = Vec(INF)
            var j = core_lo
            while j + W - 1 <= core_hi:
                best_v = min(
                    best_v,
                    fwd_p.unsafe_load[width=W](pat + j - plo) + bwd_p.unsafe_load[width=W](at + j - lo),
                )
                j += W
            comptime if W >= 16:
                if j + HW - 1 <= core_hi:
                    var bv = (
                        fwd_p.unsafe_load[width=HW](pat + j - plo)
                        + bwd_p.unsafe_load[width=HW](at + j - lo)
                    )
                    best = min(best, bv.reduce_min())
                    j += HW
            while j <= core_hi:
                best = min(best, fwd_p[unsafe_offset=pat + j - plo] + bwd_p[unsafe_offset=at + j - lo])
                j += 1
            best = min(best, best_v.reduce_min())
        else:
            var width_n = hi - lo + 1
            var has_fs = free_start and first == lo
            var has_fe = free_end and last == hi and not (free_start and last == first)
            if width_n == 1 + 3 * W and not has_fe:
                best = _copy_block_reg3w[W](
                    fwd_p.unsafe_offset(at),
                    bwd_p.unsafe_offset(at),
                    seq_p,
                    cur_p.unsafe_offset(s + c - p),
                    p,
                    lo,
                    has_fs,
                )
            else:
                best = _copy_block_general[W](
                    fwd_p.unsafe_offset(at),
                    bwd_p,
                    seq_p,
                    cur_p.unsafe_offset(s + c - p),
                    at,
                    lo,
                    width_n,
                    p,
                    has_fs,
                    has_fe,
                    last,
                    copied,
                    ahead,
                )
        block_gain[block_base + b] += wk * (base - min(best, base + Int32(p)))

def _score_edit_read(
    paths: _Paths,
    sequences: List[List[UInt8]],
    unique: List[Int],
    weight: List[Int],
    current: List[UInt8],
    s: Int,
    e: Int,
    top: Int,
    length: Int,
    site: List[Bool],
    block_at: List[Int],
    block_period: List[Int],
    block_copy: List[Bool],
    k: Int,
    mut bands: _Bands,
    mut forward: List[Int32],
    mut backward: List[Int32],
    mut copied: List[Int32],
    mut ahead: List[Int32],
    mut seq_codes: List[UInt8],
    mut gains: List[Int32],
    mut block_gain: List[Int32],
    gain_base: Int = 0,
    block_base: Int = 0,
):
    """Scores one unique read `k` across segment `s..e`, accumulating weighted edit-distance gains into `gains` and
    `block_gain` (at `gain_base` / `block_base`)."""
    if paths.span_end[k] <= s or paths.span_start[k] >= e:
        return
    var columns = e - s + 1
    var free_start = paths.span_start[k] > s
    var free_end = paths.span_end[k] < e
    ref seq = sequences[unique[k]]
    var wk = Int32(weight[k])
    var kb = k * paths.stride
    var first = Int(paths.enter[kb + s])
    var last = Int(paths.enter[kb + e]) if e < length else Int(paths.leave[kb + length])
    if not free_start and not free_end and _same(seq, first, last, current, s, e):
        _fill_edit_exact_gains(
            current, s, e, top, columns, site, block_at, block_period, wk, gains, block_gain, gain_base, block_base
        )
        return
    var base = _fill_edit_dp(paths, seq, current, s, e, k, first, last, free_start, free_end, bands, forward, backward)
    var slen = max(0, last - first)
    seq_codes.resize(unsafe_uninit_length=slen)
    if slen > 0:
        encode_into(Span(seq)[first:last], seq_codes.unsafe_ptr())
    _accumulate_edit_site_gains(
        seq_codes,
        s,
        e,
        top,
        columns,
        site,
        first,
        last,
        free_start,
        free_end,
        bands,
        forward,
        backward,
        base,
        wk,
        gains,
        gain_base,
    )
    _accumulate_edit_block_gains(
        seq,
        current,
        s,
        first,
        last,
        free_start,
        free_end,
        block_at,
        block_period,
        block_copy,
        bands,
        forward,
        backward,
        base,
        wk,
        copied,
        ahead,
        block_gain,
        block_base,
    )


def _pick_segment_edits(
    current: List[UInt8],
    s: Int,
    alone: Bool,
    gains: List[Int32],
    block_at: List[Int],
    block_period: List[Int],
    block_copy: List[Bool],
    block_gain: List[Int32],
    gain_base: Int = 0,
    gain_len: Int = -1,
    block_base: Int = 0,
) -> _SegmentEdits:
    """Selects the best non-overlapping (`APART` apart, or single if `alone`) edits for segment starting at `s`."""
    var n_gains = len(gains) if gain_len < 0 else gain_len
    var cur_len = len(current)
    var keys = List[UInt64]()
    for x in range(n_gains):
        var gx = gains[gain_base + x]
        var slot = x % SLOTS
        var pos = s + x // SLOTS
        if gx <= 0 or (slot >= 4 and pos >= cur_len) or (slot >= 5 and _code(current[pos]) == slot - 5):
            continue
        keys.append((UInt64((1 << 24) - min(Int(gx), (1 << 24) - 1)) << 32) | UInt64(x))
    for b in range(len(block_at)):
        var bg = block_gain[block_base + b]
        if bg > 0:
            var x = n_gains + b
            keys.append((UInt64((1 << 24) - min(Int(bg), (1 << 24) - 1)) << 32) | UInt64(x))
    sort(keys)
    var out = _SegmentEdits()
    var chosen = List[Int]()
    for key in keys:
        var x = Int(key & 0xFFFFFFFF)
        var span = _edit_span(s, n_gains, x, block_at, block_period, block_copy)
        var far = True
        for q in chosen:
            far = far and abs(q - span[0]) >= APART
        if not far:
            continue
        var start = span[0]
        var end = span[1]
        var text = List[UInt8]()
        _decode_edit(current, s, n_gains, x, block_at, block_period, block_copy, start, end, text)
        chosen.append(start)
        out.starts.append(start)
        out.ends.append(end)
        out.texts.append(text^)
        if alone:
            break
    return out^


def _append_segment_edits(se: _SegmentEdits, mut edits: _SegmentEdits):
    """Appends all edits from `se` onto `edits`."""
    for t in range(len(se.starts)):
        edits.starts.append(se.starts[t])
        edits.ends.append(se.ends[t])
        edits.texts.append(se.texts[t].copy())


def _reduce_edit_task_gains(
    workers: List[_EditWorker],
    flat_workers: Int,
    total_gains: Int,
    total_blocks: Int,
    mut gains: List[Int32],
    mut block_gain: List[Int32],
):
    """Sums per-worker exact Int32 gain arrays into `gains` and `block_gain`."""
    gains.resize(total_gains, 0)
    for x in range(total_gains):
        gains[x] = 0
    block_gain.resize(total_blocks, 0)
    for b in range(total_blocks):
        block_gain[b] = 0
    for slot in range(flat_workers):
        ref w = workers[slot]
        for x in range(total_gains):
            gains[x] += w.gains[x]
        for b in range(total_blocks):
            block_gain[b] += w.block_gain[b]


def _edits_by_task(
    mut scratch: PolishScratch,
    sequences: List[List[UInt8]],
    unique: List[Int],
    weight: List[Int],
    current: List[UInt8],
    bounds: List[Int],
    active: List[Int],
    mask: RepeatMask,
    one_each: Bool,
    threads: Int,
    mut edits: _SegmentEdits,
):
    """The edits of a round's `active` segments, appended to `edits`: every (segment, read) scored as a task of its
    own across the workers, so a few active segments (a long tandem repeat's among them) still fill every thread.
    The gains are exact integer sums, the same in any order."""
    ref paths = scratch.paths
    ref site = scratch.site
    ref gains = scratch.gains
    ref periods = scratch.periods
    ref block_gain = scratch.block_gain
    var length = len(current)
    var count = len(unique)
    var n_active = len(active)
    # Flatten `(active_seg, read_k)` across all workers so 1..2*threads-1 active segments (including long
    # tandem-repeat stragglers) saturate every core. Exact Int32 reduction is 100% bit-exact.
    var total_tasks = n_active * count
    var flat_workers = thread_count(threads, total_tasks)
    while len(scratch.edit_workers) < flat_workers:
        scratch.edit_workers.append(_EditWorker())
    var seg_s = List[Int](capacity=n_active)
    var seg_e = List[Int](capacity=n_active)
    var seg_top = List[Int](capacity=n_active)
    var gain_off = List[Int](capacity=n_active + 1)
    var block_off = List[Int](capacity=n_active + 1)
    var seg_block_at = List[List[Int]](capacity=n_active)
    var seg_block_period = List[List[Int]](capacity=n_active)
    var seg_block_copy = List[List[Bool]](capacity=n_active)
    gain_off.append(0)
    block_off.append(0)
    for idx in range(n_active):
        var g = active[idx]
        var s = bounds[g]
        var e = bounds[g + 1]
        var top = e + 1 if e == length else e
        seg_s.append(s)
        seg_e.append(e)
        seg_top.append(top)
        gain_off.append(gain_off[idx] + (top - s) * SLOTS)
        var bat = List[Int]()
        var bper = List[Int]()
        var bcop = List[Bool]()
        _segment_blocks(current, s, top, site, periods, bat, bper, bcop)
        block_off.append(block_off[idx] + len(bat))
        seg_block_at.append(bat^)
        seg_block_period.append(bper^)
        seg_block_copy.append(bcop^)
    var total_gains = gain_off[n_active]
    var total_blocks = block_off[n_active]
    # Order segments longest-first so repeat stragglers launch first across all workers.
    var seg_order = _longest_first_indices(bounds, active)
    var seg_rank = List[Int](capacity=n_active)
    for pos in range(n_active):
        seg_rank.append(Int(seg_order[pos] & 0xFFFFFFFF))
    var pool = scratch.edit_workers.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var taken = Atomic[Int64](0)

    def score_edit_flat(
        slot: Int,
    ) {
        mut taken,
        imm total_tasks,
        imm count,
        imm seg_rank,
        imm seg_s,
        imm seg_e,
        imm seg_top,
        imm gain_off,
        imm block_off,
        imm seg_block_at,
        imm seg_block_period,
        imm seg_block_copy,
        imm total_gains,
        imm total_blocks,
        imm paths,
        imm sequences,
        imm unique,
        imm weight,
        imm current,
        imm length,
        imm site,
        imm pool,
    }:
        ref w = pool[unsafe_offset=slot]
        w.gains.resize(total_gains, 0)
        for x in range(total_gains):
            w.gains[x] = 0
        w.block_gain.resize(total_blocks, 0)
        for b in range(total_blocks):
            w.block_gain[b] = 0
        while True:
            var task = Int(taken.fetch_add(1))
            if task >= total_tasks:
                return
            var idx = seg_rank[task // count]
            var k = task % count
            _score_edit_read(
                paths,
                sequences,
                unique,
                weight,
                current,
                seg_s[idx],
                seg_e[idx],
                seg_top[idx],
                length,
                site,
                seg_block_at[idx],
                seg_block_period[idx],
                seg_block_copy[idx],
                k,
                w.bands,
                w.forward,
                w.backward,
                w.copied,
                w.ahead,
                w.seq_codes,
                w.gains,
                w.block_gain,
                gain_off[idx],
                block_off[idx],
            )

    spread(score_edit_flat, flat_workers, flat_workers)
    _reduce_edit_task_gains(scratch.edit_workers, flat_workers, total_gains, total_blocks, gains, block_gain)
    for idx in range(n_active):
        var s = seg_s[idx]
        var e = seg_e[idx]
        var alone = one_each or mask.covers(s, e)
        var se = _pick_segment_edits(
            current,
            s,
            alone,
            gains,
            seg_block_at[idx],
            seg_block_period[idx],
            seg_block_copy[idx],
            block_gain,
            gain_off[idx],
            gain_off[idx + 1] - gain_off[idx],
            block_off[idx],
        )
        _append_segment_edits(se, edits)


def _score_edit_segment(
    mut w: _EditWorker,
    paths: _Paths,
    sequences: List[List[UInt8]],
    unique: List[Int],
    weight: List[Int],
    current: List[UInt8],
    site: List[Bool],
    mask: RepeatMask,
    one_each: Bool,
    s: Int,
    e: Int,
    length: Int,
    count: Int,
) -> _SegmentEdits:
    """Scores every unique read across segment `s..e` on worker `w` and picks its best edits."""
    var top = e + 1 if e == length else e
    w.gains.resize((top - s) * SLOTS, 0)
    for x in range(len(w.gains)):
        w.gains[x] = 0
    _segment_blocks(current, s, top, site, w.periods, w.block_at, w.block_period, w.block_copy)
    w.block_gain.resize(len(w.block_at), 0)
    for b in range(len(w.block_gain)):
        w.block_gain[b] = 0
    for k in range(count):
        _score_edit_read(
            paths,
            sequences,
            unique,
            weight,
            current,
            s,
            e,
            top,
            length,
            site,
            w.block_at,
            w.block_period,
            w.block_copy,
            k,
            w.bands,
            w.forward,
            w.backward,
            w.copied,
            w.ahead,
            w.seq_codes,
            w.gains,
            w.block_gain,
        )
    var alone = one_each or mask.covers(s, e)
    return _pick_segment_edits(current, s, alone, w.gains, w.block_at, w.block_period, w.block_copy, w.block_gain)


def _edits_by_segment(
    mut scratch: PolishScratch,
    sequences: List[List[UInt8]],
    unique: List[Int],
    weight: List[Int],
    current: List[UInt8],
    bounds: List[Int],
    active: List[Int],
    mask: RepeatMask,
    one_each: Bool,
    threads: Int,
    mut edits: _SegmentEdits,
):
    """The edits of a round's `active` segments, appended to `edits`: segment by segment, each on one worker (one
    worker: the caller's thread)."""
    ref paths = scratch.paths
    ref site = scratch.site
    var length = len(current)
    var count = len(unique)
    var n_active = len(active)
    var seg_workers = thread_count(threads, n_active)
    while len(scratch.edit_workers) < seg_workers:
        scratch.edit_workers.append(_EditWorker())
    var seg_order = _longest_first_indices(bounds, active)
    var seg_edits = List[_SegmentEdits](length=n_active, fill=_SegmentEdits())
    var seg_edits_p = seg_edits.unsafe_ptr()
    var pool = scratch.edit_workers.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var taken = Atomic[Int64](0)

    def score_edit_segments(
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
        imm unique,
        imm weight,
        imm count,
        imm one_each,
        imm mask,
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
            seg_edits_p[unsafe_offset=idx] = _score_edit_segment(
                w,
                paths,
                sequences,
                unique,
                weight,
                current,
                site,
                mask,
                one_each,
                bounds[g],
                bounds[g + 1],
                length,
                count,
            )

    spread(score_edit_segments, seg_workers, seg_workers)
    for idx in range(n_active):
        _append_segment_edits(seg_edits[idx], edits)


def polish(
    consensus: List[UInt8],
    sequences: List[List[UInt8]],
    members: List[Int],
    rounds: Int,
    support: Int = 2,
    share: Float64 = 0.5,
    likely_rounds: Int = 20,
    anchors: List[Int] = List[Int](),
    homopolymers: HomopolymerModel = HomopolymerModel(),
    strands: List[Int] = List[Int](),
    threads: Int = 1,
) raises -> List[UInt8]:
    """`consensus` polished against the `members` of `sequences`, for at most `rounds` edit-distance rounds, then at
    most `likely_rounds` likelihood rounds, and (when `homopolymers` is loaded) empirical homopolymer run-length
    repair."""
    var aligner = Aligner(warm=False)
    var scratch = PolishScratch()
    return polish_with_scratch(
        aligner,
        scratch,
        consensus,
        sequences,
        members,
        rounds,
        support,
        share,
        likely_rounds,
        anchors,
        homopolymers,
        strands,
        threads,
    )


def _check(sequences: List[List[UInt8]], members: List[Int], anchors: List[Int], strands: List[Int]) raises:
    """Refuses anchors or strands not one a sequence, and a member that is no sequence."""
    if len(anchors) > 0 and len(anchors) != len(sequences):
        raise Error(t"polish: {len(anchors)} anchors for {len(sequences)} sequences")
    if len(strands) > 0 and len(strands) != len(sequences):
        raise Error(t"polish: {len(strands)} strands for {len(sequences)} sequences")
    for r in members:
        if r < 0 or r >= len(sequences):
            raise Error(t"polish: member {r} is not one of the {len(sequences)} sequences")


def _without_outliers(
    realigned: _Realigned,
    sequences: List[List[UInt8]],
    members: List[Int],
    anchors: List[Int],
    mut unique: List[Int],
    mut weight: List[Int],
    trace: Trace,
    letters: Int,
) -> List[Int]:
    """The members that vote: all of them, less those whose alignment to the consensus (in `realigned`) costs over
    `OUTLIER` edits a letter. When every member spans both anchors (`BOTH`) and half or more exceed `OUTLIER`, the
    initial consensus itself is the outlier and no reads are dropped. `unique` and `weight`, the distinct members and
    how many each stands for, lose the same."""
    var count = len(unique)
    var voters = members.copy()
    var is_out = List[Bool](length=count, fill=False)
    var both_members = 0
    var kept_both = 0
    for k in range(count):
        var r = unique[k]
        ref found = realigned.found[r].value()
        var r_span = found.reference_end - found.reference_start
        var q_span = found.query_end - found.query_start
        var extent = max(r_span, q_span)
        var excess = found.cost - abs(r_span - q_span)
        var is_both = len(anchors) == 0 or anchors[r] == BOTH
        var out_k = Float64(found.cost) > OUTLIER * Float64(max(MIN_OUTLIER_SPAN, extent))
        if out_k and is_both and extent <= SHORT_INDEL_OUTLIER_SPAN and excess <= SHORT_INDEL_MAX_EXCESS:
            out_k = False
        is_out[k] = out_k
        if is_both:
            both_members += weight[k]
            if not out_k:
                kept_both += weight[k]
    var keep_all_both = (
        both_members == len(members)
        and kept_both * 2 <= both_members
        and (letters <= MAX_KEEP_ALL_SPAN or kept_both < 2)
    )
    var kept = List[Int]()
    var kept_weight = List[Int]()
    var outlier = List[Bool](length=len(sequences), fill=False)
    for k in range(count):
        var r = unique[k]
        var is_both = len(anchors) == 0 or anchors[r] == BOTH
        if is_out[k] and not (keep_all_both and is_both):
            outlier[r] = True
        else:
            kept.append(r)
            kept_weight.append(weight[k])
    if trace.on(POLISH):
        trace.line(
            POLISH,
            String(
                letters,
                " letters, ",
                len(members),
                " reads (",
                count,
                " distinct), ",
                count - len(kept),
                " distinct outliers past ",
                OUTLIER,
                " edits a letter",
                " (spanning kept)" if keep_all_both else ("" if len(kept) > 0 else " (all: none left out)"),
            ),
        )
    if len(kept) > 0 and len(kept) < count:
        unique = kept^
        weight = kept_weight^
        voters.clear()
        for r in members:
            if not outlier[realigned.same_as[r]]:
                voters.append(r)
    return voters^


def _edit_rounds(
    mut aligner: Aligner,
    mut scratch: PolishScratch,
    mut realigned: _Realigned,
    var current: List[UInt8],
    sequences: List[List[UInt8]],
    unique: List[Int],
    anchors: List[Int],
    weight: List[Int],
    rounds: Int,
    support: Int,
    share: Float64,
    threads: Int,
    trace: Trace,
) raises -> List[UInt8]:
    """`current` after at most `rounds` rounds, each taking the one-letter and whole-repeat-unit edits that lower the
    reads' summed edit distance to it; a round that does not lower it is reverted and tried again one edit a
    segment, and the rounds end when that does not either, or no edit is left."""
    var count = len(unique)
    ref paths = scratch.paths
    ref site = scratch.site
    var dirty = List[Bool](length=len(current) + 1, fill=True)
    var previous = List[UInt8]()
    var previous_dirty = List[Bool]()
    var previous_total = Int.max
    var one_each = False
    var unchecked = False
    for round in range(rounds):
        paths.fill(aligner, realigned, current, sequences, unique, anchors, weight, threads=threads)
        unchecked = False
        if paths.total >= previous_total:
            if trace.on(POLISH):
                trace.line(
                    POLISH,
                    String(
                        "round ",
                        round,
                        ": edit distance ",
                        paths.total,
                        ", not under ",
                        previous_total,
                        "; the round reverted, ",
                        "done" if one_each else "next one edit a segment",
                    ),
                )
            current = previous^
            previous = List[UInt8]()
            if one_each:
                break
            dirty = previous_dirty^
            previous_dirty = List[Bool]()
            one_each = True
            previous_total = Int.max
            continue
        previous_total = paths.total
        var length = len(current)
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

        var active = _active_segments(bounds, site, dirty, length, paths, count, False)
        var edits = _SegmentEdits()
        var n_active = len(active)
        if _use_flat_tasks(threads, n_active, count):
            _edits_by_task(scratch, sequences, unique, weight, current, bounds, active, mask, one_each, threads, edits)
        elif n_active > 0:
            _edits_by_segment(
                scratch, sequences, unique, weight, current, bounds, active, mask, one_each, threads, edits
            )
        if trace.on(POLISH):
            trace.line(
                POLISH,
                t"round {round}: edit distance {paths.total}, {len(edits.starts)} edits taken",
            )
        if len(edits.starts) == 0:
            break
        var marks = List[Int]()
        var next = _applied(current, edits, marks)
        previous = current^
        previous_dirty = dirty^
        current = next^
        unchecked = True
        dirty = _mark_dirty(len(current), marks)
    if unchecked:
        paths.fill(aligner, realigned, current, sequences, unique, anchors, weight, threads=threads)
        if paths.total >= previous_total:
            current = previous^
    return current^


def polish_with_scratch(
    mut aligner: Aligner,
    mut scratch: PolishScratch,
    consensus: List[UInt8],
    sequences: List[List[UInt8]],
    members: List[Int],
    rounds: Int,
    support: Int = 2,
    share: Float64 = 0.5,
    likely_rounds: Int = 20,
    anchors: List[Int] = List[Int](),
    homopolymers: HomopolymerModel = HomopolymerModel(),
    strands: List[Int] = List[Int](),
    threads: Int = 1,
) raises -> List[UInt8]:
    """As `polish`, reusing `aligner` and `scratch` across calls."""
    var unused_voters = List[Int]()
    return _polish_inner(
        aligner,
        scratch,
        consensus,
        sequences,
        members,
        rounds,
        support,
        share,
        likely_rounds,
        anchors,
        homopolymers,
        strands,
        threads,
        True,
        unused_voters,
    )


def _polish_inner(
    mut aligner: Aligner,
    mut scratch: PolishScratch,
    consensus: List[UInt8],
    sequences: List[List[UInt8]],
    members: List[Int],
    rounds: Int,
    support: Int,
    share: Float64,
    likely_rounds: Int,
    anchors: List[Int],
    homopolymers: HomopolymerModel,
    strands: List[Int],
    threads: Int,
    run_hp: Bool,
    mut out_voters: List[Int],
) raises -> List[UInt8]:
    _check(sequences, members, anchors, strands)
    out_voters.clear()
    var current = consensus.copy()
    if len(members) == 0 or (rounds == 0 and likely_rounds == 0 and not homopolymers.loaded()):
        return current^
    var unique = List[Int]()
    var weight = List[Int]()
    var same_as = List[Int]()
    _groups(sequences, members, anchors, unique, weight, same_as)
    var realigned = _Realigned(same_as^)
    ref paths = scratch.paths
    paths.fill(aligner, realigned, current, sequences, unique, anchors, weight, threads=threads)
    var trace = Trace()
    var voters = _without_outliers(realigned, sequences, members, anchors, unique, weight, trace, len(current))
    current = _edit_rounds(
        aligner,
        scratch,
        realigned,
        current^,
        sequences,
        unique,
        anchors,
        weight,
        rounds,
        support,
        share,
        threads,
        trace,
    )
    if rounds > 0:
        current = _lengthen_ties(
            aligner, current^, sequences, unique, anchors, weight, realigned, scratch, threads=threads
        )
    trace.line(POLISH, t"edit distance stage: {len(current)} letters")
    var out = _likely(
        aligner,
        current^,
        sequences,
        voters,
        likely_rounds,
        support,
        share,
        anchors,
        realigned,
        scratch,
        threads=threads,
    )
    trace.line(POLISH, t"likelihood stage: {len(out)} letters")
    if run_hp and homopolymers.loaded():
        out = _runs(
            aligner, out^, sequences, voters, anchors, homopolymers, strands, realigned, scratch, threads=threads
        )
        trace.line(POLISH, t"homopolymer stage: {len(out)} letters")
    elif not run_hp:
        out_voters = voters^
    return out^
