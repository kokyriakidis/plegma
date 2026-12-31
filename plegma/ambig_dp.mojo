"""Exact affine and two-piece affine global alignment with neutral ambiguous-base (`N`/`n`) scoring.

`karan`'s byte-equality matcher treats `N` vs `A`/`C`/`G`/`T` as a full mismatch. In `pgrealign`/`abPOA` scoring,
any base paired with `N` scores `0` (cost `ambig_cost = scale * match_score` in `karan.Costs` deficit units).
This module runs a 5-state (`M, E1, E2, F1, F2`) Gotoh minimization DP with 1 byte/cell traceback and rolling
`Int32` rows, guarded by `AMBIG_DP_MAX_BYTES`.
"""

from std.math import iota
from std.sys import simd_width_of

from karan import Costs

from .kernel_simd import _last, _prefix_max, _up

comptime PGREALIGN_AMBIG_COST = 8
"""`N`-vs-base cost for `pgrealign_costs()` (`M=8, X=16, O=(16,96), E=(8,1)` where score(`N`, any) = 0)."""

comptime AMBIG_DP_MAX_BYTES = 250_000_000
"""Maximum traceback matrix size (250 MB at 1 byte/cell) for `align_two_piece_ambig`."""

comptime _INF = Int32(1 << 29)
comptime _ST_M = UInt8(0)
comptime _ST_E1 = UInt8(1)
comptime _ST_E2 = UInt8(2)
comptime _ST_F1 = UInt8(3)
comptime _ST_F2 = UInt8(4)
comptime _EXT_E1 = UInt8(0x08)
comptime _EXT_E2 = UInt8(0x10)
comptime _EXT_F1 = UInt8(0x20)
comptime _EXT_F2 = UInt8(0x40)


def ambig_cost_from_scores(match_score: Int) -> Int:
    """`karan.Costs` deficit equivalent of score(`N`, any) = 0 for a maximize scoring with `match_score`."""
    var scale = 1 if (match_score % 2 == 0) else 2
    return scale * match_score


@always_inline
def is_ambig_base(b: UInt8) -> Bool:
    """True for ASCII `'N'` (78) or `'n'` (110)."""
    return b == 78 or b == 110


def has_ambig(seq: Span[UInt8, _]) -> Bool:
    """True if `seq` contains any `'N'` or `'n'` byte."""
    var p = seq.unsafe_ptr()
    var n = len(seq)
    for i in range(n):
        if is_ambig_base(p[unsafe_offset=i]):
            return True
    return False


@inline(.always)
def _ambig_row_simd[two_piece: Bool, r_amb_row: Bool](
    hp: ImmPointer[Int32, _],
    hc: MutPointer[Int32, _],
    f1p: MutPointer[Int32, _],
    f2p: MutPointer[Int32, _],
    tbp: MutPointer[UInt8, _],
    qp: ImmPointer[UInt8, _],
    row_len: Int,
    row_off: Int,
    h0: Int32,
    rb: UInt8,
    mm: Int32,
    ac: Int32,
    o1: Int32,
    e1: Int32,
    oe1: Int32,
    o2: Int32,
    e2: Int32,
    oe2: Int32,
    doe1: Int32,
    de1: Int32,
    doe2: Int32,
    de2: Int32,
    e_idx1: SIMD[DType.int32, simd_width_of[DType.int32]()],
    e_idx2: SIMD[DType.int32, simd_width_of[DType.int32]()],
    oe1_idx1: SIMD[DType.int32, simd_width_of[DType.int32]()],
    oe2_idx2: SIMD[DType.int32, simd_width_of[DType.int32]()],
):
    """Vectorized row sweep for `align_two_piece_ambig` in negated max-space using `_prefix_max`.

    Requires `o1 > 0 and e1 >= 0` (and `o2 > 0 and e1 >= e2 >= 0` when `two_piece`), guaranteeing that horizontal
    insertions never beneficially chain through `hc[j - 1]`'s own insertion states and that every tie breaks
    identically to the scalar loop (`M < E1 < E2 < F1 < F2`, extensions winning open ties).
    """
    comptime V = simd_width_of[DType.int32]()
    comptime Vec = SIMD[DType.int32, V]
    comptime ByteVec = SIMD[DType.uint8, V]

    var doe1_v = Vec(doe1)
    var de1_v = Vec(de1)
    var doe2_v = Vec(doe2)
    var de2_v = Vec(de2)
    var e1_step = Vec(e1 * Int32(V))
    var e2_step = Vec(e2 * Int32(V))
    var ac_v = Vec(ac)
    var mm_v = Vec(mm)
    var zero_v = Vec(Int32(0))
    var rb_v = ByteVec(rb)
    var n_v = ByteVec(UInt8(110))
    var bit32_v = ByteVec(UInt8(32))
    var st_e1_v = Vec(Int32(_ST_E1))
    var st_e2_v = Vec(Int32(_ST_E2))
    var st_f1_v = Vec(Int32(_ST_F1))
    var st_f2_v = Vec(Int32(_ST_F2))
    var ext_e1_b = ByteVec(_EXT_E1)
    var ext_e2_b = ByteVec(_EXT_E2)
    var ext_f1_b = ByteVec(_EXT_F1)
    var ext_f2_b = ByteVec(_EXT_F2)
    var zero_b = ByteVec(UInt8(0))

    var carry1 = Vec(-_INF)
    var carry2 = Vec(-_INF)
    var prev_here = Vec(h0)
    var j = 1
    while j + V <= row_len:
        var hp_diag = hp.unsafe_load[width=V](j - 1)
        var hp_up = hp.unsafe_load[width=V](j)
        var here: Vec
        comptime if r_amb_row:
            here = hp_diag + ac_v
        else:
            var qb = qp.unsafe_load[width=V](j - 1)
            var q_amb = (qb | bit32_v).eq(n_v)
            here = hp_diag + q_amb.select(ac_v, qb.eq(rb_v).select(zero_v, mm_v))
        var here_st = zero_v

        var f1_open = hp_up + doe1_v
        var f1_ext = f1p.unsafe_load[width=V](j) + de1_v
        var f1_is_ext = f1_ext.le(f1_open)
        var f1_cur = f1_is_ext.select(f1_ext, f1_open)
        f1p.unsafe_store(j, f1_cur)

        var take_f1 = f1_cur.lt(here)
        here = take_f1.select(f1_cur, here)
        here_st = take_f1.select(st_f1_v, here_st)

        var f2_is_ext = SIMD[DType.bool, V](fill=False)
        comptime if two_piece:
            var f2_open = hp_up + doe2_v
            var f2_ext = f2p.unsafe_load[width=V](j) + de2_v
            f2_is_ext = f2_ext.le(f2_open)
            var f2_cur = f2_is_ext.select(f2_ext, f2_open)
            f2p.unsafe_store(j, f2_cur)
            var take_f2 = f2_cur.lt(here)
            here = take_f2.select(f2_cur, here)
            here_st = take_f2.select(st_f2_v, here_st)

        var here_prev = _up[1](here, prev_here)
        prev_here = _last(here)

        var neg_sh1 = e_idx1 - here_prev
        var reach1 = max(_prefix_max(neg_sh1), carry1)
        var e1_cur = oe1_idx1 - reach1
        var e1_is_ext = _up[1](reach1, carry1).ge(neg_sh1)
        carry1 = _last(reach1) - e1_step

        # `E1` precedes `F1`/`F2` in tie-break order (`M < E1 < E2 < F1 < F2`), so `E1` wins ties over `here_st > 0`.
        var take_e1 = e1_cur.lt(here) | (e1_cur.eq(here) & here_st.gt(zero_v))
        var best_val = take_e1.select(e1_cur, here)
        var best_st = take_e1.select(st_e1_v, here_st)

        var e2_is_ext = SIMD[DType.bool, V](fill=False)
        comptime if two_piece:
            var neg_sh2 = e_idx2 - here_prev
            var reach2 = max(_prefix_max(neg_sh2), carry2)
            var e2_cur = oe2_idx2 - reach2
            e2_is_ext = _up[1](reach2, carry2).ge(neg_sh2)
            carry2 = _last(reach2) - e2_step
            var take_e2 = e2_cur.lt(best_val) | (e2_cur.eq(best_val) & best_st.gt(st_e2_v))
            best_val = take_e2.select(e2_cur, best_val)
            best_st = take_e2.select(st_e2_v, best_st)

        var code = (
            best_st.cast[DType.uint8]()
            | e1_is_ext.select(ext_e1_b, zero_b)
            | f1_is_ext.select(ext_f1_b, zero_b)
        )
        comptime if two_piece:
            code |= e2_is_ext.select(ext_e2_b, zero_b) | f2_is_ext.select(ext_f2_b, zero_b)

        hc.unsafe_store(j, best_val)
        tbp.unsafe_store(row_off + j - 1, code)
        j += V

    var e1_prev = (o1 - carry1[0]) if j > 1 else _INF
    var e2_prev = (o2 - carry2[0]) if (two_piece and j > 1) else _INF
    while j < row_len:
        var sub: Int32
        comptime if r_amb_row:
            sub = ac
        else:
            var qb = qp[unsafe_offset=j - 1]
            sub = ac if is_ambig_base(qb) else (Int32(0) if rb == qb else mm)
        var best_val = hp[unsafe_offset=j - 1] + sub
        var best_st = _ST_M

        var e1_open = hc[unsafe_offset=j - 1] + oe1
        var e1_ext = e1_prev + e1
        var e1_is_ext = e1_ext <= e1_open
        var e1_cur = e1_ext if e1_is_ext else e1_open
        e1_prev = e1_cur

        var f1_open = hp[unsafe_offset=j] + doe1
        var f1_ext = f1p[unsafe_offset=j] + de1
        var f1_is_ext = f1_ext <= f1_open
        var f1_cur = f1_ext if f1_is_ext else f1_open
        f1p[unsafe_offset=j] = f1_cur

        if e1_cur < best_val:
            best_val = e1_cur
            best_st = _ST_E1

        var code: UInt8
        comptime if two_piece:
            var e2_open = hc[unsafe_offset=j - 1] + oe2
            var e2_ext = e2_prev + e2
            var e2_is_ext = e2_ext <= e2_open
            var e2_cur = e2_ext if e2_is_ext else e2_open
            e2_prev = e2_cur

            var f2_open = hp[unsafe_offset=j] + doe2
            var f2_ext = f2p[unsafe_offset=j] + de2
            var f2_is_ext = f2_ext <= f2_open
            var f2_cur = f2_ext if f2_is_ext else f2_open
            f2p[unsafe_offset=j] = f2_cur

            if e2_cur < best_val:
                best_val = e2_cur
                best_st = _ST_E2
            if f1_cur < best_val:
                best_val = f1_cur
                best_st = _ST_F1
            if f2_cur < best_val:
                best_val = f2_cur
                best_st = _ST_F2
            code = best_st
            if e2_is_ext:
                code |= _EXT_E2
            if f2_is_ext:
                code |= _EXT_F2
        else:
            if f1_cur < best_val:
                best_val = f1_cur
                best_st = _ST_F1
            code = best_st

        if e1_is_ext:
            code |= _EXT_E1
        if f1_is_ext:
            code |= _EXT_F1

        hc[unsafe_offset=j] = best_val
        tbp[unsafe_offset=row_off + j - 1] = code
        j += 1


def align_two_piece_ambig(
    ref_span: Span[UInt8, _],
    q_span: Span[UInt8, _],
    costs: Costs,
    ambig_cost: Int,
    max_memory: Int = AMBIG_DP_MAX_BYTES,
) -> Optional[List[Int]]:
    """Exact global alignment of `q_span` onto `ref_span` under `costs`, charging `ambig_cost` when either base is `N`.

    Returns `Optional(pairing)` where `pairing[j]` is the matched reference index (`-1` for insertion), or `None` if
    the traceback matrix would exceed `min(max_memory, AMBIG_DP_MAX_BYTES)` or `Int32` scores could overflow.
    """
    var rlen = len(ref_span)
    var qlen = len(q_span)
    if qlen == 0:
        return Optional(List[Int]())
    if rlen == 0:
        return Optional(List[Int](length=qlen, fill=-1))

    var cap = min(max_memory, AMBIG_DP_MAX_BYTES)
    if cap <= 0 or rlen > cap // qlen:
        return None

    var two_piece = costs.pieces() == 2
    var mm = Int32(costs.mismatch)
    var o1 = Int32(costs.opening)
    var e1 = Int32(costs.extension)
    var do1 = Int32(costs.deletion_opening)
    var de1 = Int32(costs.deletion_extension)
    var o2 = Int32(costs.opening2) if two_piece else Int32(0)
    var e2 = Int32(costs.extension2) if two_piece else Int32(0)
    var do2 = Int32(costs.deletion_opening2) if two_piece else Int32(0)
    var de2 = Int32(costs.deletion_extension2) if two_piece else Int32(0)
    var ac = Int32(ambig_cost)

    var max_step = max(max(Int(mm), Int(ac)), max(Int(e1), Int(de1)))
    var max_open = max(max(Int(o1), Int(do1)), max(Int(o2), Int(do2)))
    if (rlen + qlen) * max_step + max_open >= (1 << 28):
        return None

    var row_len = qlen + 1
    var h_prev = List[Int32](length=row_len, fill=0)
    var h_curr = List[Int32](length=row_len, fill=0)
    var f1_row = List[Int32](length=row_len, fill=_INF)
    var f2_row = List[Int32](length=row_len, fill=_INF)
    var tb = List[UInt8](length=rlen * qlen, fill=0)

    var hp = h_prev.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var hc = h_curr.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var f1p = f1_row.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var f2p = f2_row.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var tbp = tb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    var rp = ref_span.unsafe_ptr()
    var qp = q_span.unsafe_ptr()

    var oe1 = o1 + e1
    var doe1 = do1 + de1
    var oe2 = o2 + e2
    var doe2 = do2 + de2

    comptime V = simd_width_of[DType.int32]()
    comptime Vec = SIMD[DType.int32, V]
    var lane = iota[DType.int32, V]()
    var e_idx1 = lane * Vec(e1)
    var e_idx2 = lane * Vec(e2)
    var oe1_idx1 = Vec(oe1) + e_idx1
    var oe2_idx2 = Vec(oe2) + e_idx2

    if two_piece:
        var use_simd = o1 > 0 and o2 > 0 and e1 >= e2 and e2 >= 0
        for j in range(1, row_len):
            var v1 = o1 + Int32(j) * e1
            var v2 = o2 + Int32(j) * e2
            hp[unsafe_offset=j] = v2 if v2 < v1 else v1

        if use_simd:
            for i in range(1, rlen + 1):
                var rb = rp[unsafe_offset=i - 1]
                var d1 = do1 + Int32(i) * de1
                var d2 = do2 + Int32(i) * de2
                var h0 = d2 if d2 < d1 else d1
                hc[unsafe_offset=0] = h0
                var row_off = (i - 1) * qlen
                if is_ambig_base(rb):
                    _ambig_row_simd[True, True](
                        hp, hc, f1p, f2p, tbp, qp, row_len, row_off, h0, rb, mm, ac,
                        o1, e1, oe1, o2, e2, oe2, doe1, de1, doe2, de2,
                        e_idx1, e_idx2, oe1_idx1, oe2_idx2,
                    )
                else:
                    _ambig_row_simd[True, False](
                        hp, hc, f1p, f2p, tbp, qp, row_len, row_off, h0, rb, mm, ac,
                        o1, e1, oe1, o2, e2, oe2, doe1, de1, doe2, de2,
                        e_idx1, e_idx2, oe1_idx1, oe2_idx2,
                    )
                var tmp = hp
                hp = hc
                hc = tmp
        else:
            for i in range(1, rlen + 1):
                var rb = rp[unsafe_offset=i - 1]
                var r_amb = is_ambig_base(rb)
                var d1 = do1 + Int32(i) * de1
                var d2 = do2 + Int32(i) * de2
                hc[unsafe_offset=0] = d2 if d2 < d1 else d1
                var e1_prev = _INF
                var e2_prev = _INF
                var row_off = (i - 1) * qlen

                for j in range(1, row_len):
                    var qb = qp[unsafe_offset=j - 1]
                    var sub = ac if (r_amb or is_ambig_base(qb)) else (Int32(0) if rb == qb else mm)
                    var best_val = hp[unsafe_offset=j - 1] + sub
                    var best_st = _ST_M

                    var e1_open = hc[unsafe_offset=j - 1] + oe1
                    var e1_ext = e1_prev + e1
                    var e1_is_ext = e1_ext <= e1_open
                    var e1_cur = e1_ext if e1_is_ext else e1_open
                    e1_prev = e1_cur

                    var e2_open = hc[unsafe_offset=j - 1] + oe2
                    var e2_ext = e2_prev + e2
                    var e2_is_ext = e2_ext <= e2_open
                    var e2_cur = e2_ext if e2_is_ext else e2_open
                    e2_prev = e2_cur

                    var f1_open = hp[unsafe_offset=j] + doe1
                    var f1_ext = f1p[unsafe_offset=j] + de1
                    var f1_is_ext = f1_ext <= f1_open
                    var f1_cur = f1_ext if f1_is_ext else f1_open
                    f1p[unsafe_offset=j] = f1_cur

                    var f2_open = hp[unsafe_offset=j] + doe2
                    var f2_ext = f2p[unsafe_offset=j] + de2
                    var f2_is_ext = f2_ext <= f2_open
                    var f2_cur = f2_ext if f2_is_ext else f2_open
                    f2p[unsafe_offset=j] = f2_cur

                    if e1_cur < best_val:
                        best_val = e1_cur
                        best_st = _ST_E1
                    if e2_cur < best_val:
                        best_val = e2_cur
                        best_st = _ST_E2
                    if f1_cur < best_val:
                        best_val = f1_cur
                        best_st = _ST_F1
                    if f2_cur < best_val:
                        best_val = f2_cur
                        best_st = _ST_F2

                    var code = best_st
                    if e1_is_ext:
                        code |= _EXT_E1
                    if e2_is_ext:
                        code |= _EXT_E2
                    if f1_is_ext:
                        code |= _EXT_F1
                    if f2_is_ext:
                        code |= _EXT_F2

                    hc[unsafe_offset=j] = best_val
                    tbp[unsafe_offset=row_off + j - 1] = code

                var tmp = hp
                hp = hc
                hc = tmp
    else:
        var use_simd = o1 > 0 and e1 >= 0
        for j in range(1, row_len):
            hp[unsafe_offset=j] = o1 + Int32(j) * e1

        if use_simd:
            for i in range(1, rlen + 1):
                var rb = rp[unsafe_offset=i - 1]
                var h0 = do1 + Int32(i) * de1
                hc[unsafe_offset=0] = h0
                var row_off = (i - 1) * qlen
                if is_ambig_base(rb):
                    _ambig_row_simd[False, True](
                        hp, hc, f1p, f2p, tbp, qp, row_len, row_off, h0, rb, mm, ac,
                        o1, e1, oe1, o2, e2, oe2, doe1, de1, doe2, de2,
                        e_idx1, e_idx2, oe1_idx1, oe2_idx2,
                    )
                else:
                    _ambig_row_simd[False, False](
                        hp, hc, f1p, f2p, tbp, qp, row_len, row_off, h0, rb, mm, ac,
                        o1, e1, oe1, o2, e2, oe2, doe1, de1, doe2, de2,
                        e_idx1, e_idx2, oe1_idx1, oe2_idx2,
                    )
                var tmp = hp
                hp = hc
                hc = tmp
        else:
            for i in range(1, rlen + 1):
                var rb = rp[unsafe_offset=i - 1]
                var r_amb = is_ambig_base(rb)
                hc[unsafe_offset=0] = do1 + Int32(i) * de1
                var e1_prev = _INF
                var row_off = (i - 1) * qlen

                for j in range(1, row_len):
                    var qb = qp[unsafe_offset=j - 1]
                    var sub = ac if (r_amb or is_ambig_base(qb)) else (Int32(0) if rb == qb else mm)
                    var best_val = hp[unsafe_offset=j - 1] + sub
                    var best_st = _ST_M

                    var e1_open = hc[unsafe_offset=j - 1] + oe1
                    var e1_ext = e1_prev + e1
                    var e1_is_ext = e1_ext <= e1_open
                    var e1_cur = e1_ext if e1_is_ext else e1_open
                    e1_prev = e1_cur

                    var f1_open = hp[unsafe_offset=j] + doe1
                    var f1_ext = f1p[unsafe_offset=j] + de1
                    var f1_is_ext = f1_ext <= f1_open
                    var f1_cur = f1_ext if f1_is_ext else f1_open
                    f1p[unsafe_offset=j] = f1_cur

                    if e1_cur < best_val:
                        best_val = e1_cur
                        best_st = _ST_E1
                    if f1_cur < best_val:
                        best_val = f1_cur
                        best_st = _ST_F1

                    var code = best_st
                    if e1_is_ext:
                        code |= _EXT_E1
                    if f1_is_ext:
                        code |= _EXT_F1

                    hc[unsafe_offset=j] = best_val
                    tbp[unsafe_offset=row_off + j - 1] = code

                var tmp = hp
                hp = hc
                hc = tmp

    var raw = List[Int](length=qlen, fill=-1)
    var i = rlen
    var j = qlen
    var state = Int(tbp[unsafe_offset=(i - 1) * qlen + (j - 1)] & 7)
    while i > 0 and j > 0:
        var code = tbp[unsafe_offset=(i - 1) * qlen + (j - 1)]
        if state == 0:
            raw[j - 1] = i - 1
            i -= 1
            j -= 1
            if i > 0 and j > 0:
                state = Int(tbp[unsafe_offset=(i - 1) * qlen + (j - 1)] & 7)
        elif state == 1:
            raw[j - 1] = -1
            var ext = (code & _EXT_E1) != 0
            j -= 1
            if i > 0 and j > 0:
                state = 1 if ext else Int(tbp[unsafe_offset=(i - 1) * qlen + (j - 1)] & 7)
        elif state == 2:
            raw[j - 1] = -1
            var ext = (code & _EXT_E2) != 0
            j -= 1
            if i > 0 and j > 0:
                state = 2 if ext else Int(tbp[unsafe_offset=(i - 1) * qlen + (j - 1)] & 7)
        elif state == 3:
            var ext = (code & _EXT_F1) != 0
            i -= 1
            if i > 0 and j > 0:
                state = 3 if ext else Int(tbp[unsafe_offset=(i - 1) * qlen + (j - 1)] & 7)
        else:
            var ext = (code & _EXT_F2) != 0
            i -= 1
            if i > 0 and j > 0:
                state = 4 if ext else Int(tbp[unsafe_offset=(i - 1) * qlen + (j - 1)] & 7)

    # Keep backing buffers alive past untracked pointer use (prevents Mojo ASAP destruction).
    if len(h_prev) < 0 or len(h_curr) < 0 or len(f1_row) < 0 or len(f2_row) < 0 or len(tb) < 0:
        return None
    return Optional(raw^)
