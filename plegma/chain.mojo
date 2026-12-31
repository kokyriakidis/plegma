"""minimap2 2.31 RMQ seed chaining (`mg_lchain_rmq`, `mg_chain_backtrack`, and long-join re-chaining)."""

from std.bit import count_leading_zeros, count_trailing_zeros
from std.builtin.globals import global_constant
from std.math import iota
from std.memory import bitcast, pack_bits

from .seeds import K, ReferenceIndex, Seed, collect_anchors, radix_sort, sorted_seeds

comptime MAX_GAP = 10000
comptime RMQ_INNER_DIST = 1000
comptime BW = 2000
"""dipcall's -r2k."""
comptime BW_LONG = 100000
comptime MAX_CHAIN_SKIP = 25
comptime MIN_CNT = 3
comptime MIN_CHAIN_SCORE = 40
comptime CHAIN_GAP_SCALE = 0.8
comptime RMQ_RESCUE_SIZE = 1000
comptime RMQ_RESCUE_RATIO = 0.1
comptime PENALTIES = RMQ_INNER_DIST
"""The gap penalties `rmq_chains` tabulates: every dd in `0 ..< RMQ_INNER_DIST` from `_walk`."""
comptime _PEN_GAP = Float32(CHAIN_GAP_SCALE * 0.01 * Float64(K))


@fieldwise_init
struct _Leaf(ImplicitlyCopyable, TrivialRegisterPassable):
    """An anchor as `rmq_chains`'s inner loop reads it, by leaf: its seed, score and predecessor's leaf, minimap2's
    skip mark t[], and the inner window's present leaf before it."""

    var x: Int32
    var q: Int32
    var span: Int32
    var f: Int32
    var j: Int32
    var p: Int32
    var t: Int32
    var before: Int32


@fieldwise_init
struct _Top(ImplicitlyCopyable, TrivialRegisterPassable):
    """A `_MaxTree` node: the greatest (priority, leaf) under it; an absent leaf is the lowest priority and leaf -1."""

    var pri: Float64
    var leaf: Int

    @inline(.always)
    def __ge__(self, other: Self) -> Bool:
        return self.pri > other.pri or (self.pri == other.pri and self.leaf >= other.leaf)


comptime _ABSENT = _Top(pri=-1e300, leaf=-1)
comptime _EMPTY_PRI = Float64(-1e308)
"""Internal absent sentinel strictly below `_ABSENT.pri` (`-1e300`)."""


@inline(.always)
def _highest_eq8(v: SIMD[DType.float64, 8], target: Float64) -> Int:
    """Highest lane index in `0..7` where `v[lane] == target` (at least one lane matches)."""
    var m = pack_bits(v.eq(SIMD[DType.float64, 8](target)))
    return 7 - Int(count_leading_zeros(m))


@inline(.always)
def _reduce_max8(v: SIMD[DType.float64, 8]) -> Float64:
    """Branchless horizontal max of 8 finite `Float64` priorities without NaN checks."""
    var lo4 = v.slice[4, offset=0]()
    var hi4 = v.slice[4, offset=4]()
    var m4 = hi4.gt(lo4).select(hi4, lo4)
    var lo2 = m4.slice[2, offset=0]()
    var hi2 = m4.slice[2, offset=2]()
    var m2 = hi2.gt(lo2).select(hi2, lo2)
    return m2[1] if m2[1] > m2[0] else m2[0]


@inline(.always)
def _mask_ge8(v: SIMD[DType.float64, 8], lo_lane: Int) -> SIMD[DType.float64, 8]:
    var idx = iota[DType.int8, 8]()
    return idx.ge(SIMD[DType.int8, 8](Int8(lo_lane))).select(v, SIMD[DType.float64, 8](_EMPTY_PRI))


@inline(.always)
def _mask_lt8(v: SIMD[DType.float64, 8], hi_lane: Int) -> SIMD[DType.float64, 8]:
    var idx = iota[DType.int8, 8]()
    return idx.lt(SIMD[DType.int8, 8](Int8(hi_lane))).select(v, SIMD[DType.float64, 8](_EMPTY_PRI))


@inline(.always)
def _mask_range8(v: SIMD[DType.float64, 8], lo_lane: Int, hi_lane: Int) -> SIMD[DType.float64, 8]:
    var idx = iota[DType.int8, 8]()
    var ok = idx.ge(SIMD[DType.int8, 8](Int8(lo_lane))) & idx.lt(SIMD[DType.int8, 8](Int8(hi_lane)))
    return ok.select(v, SIMD[DType.float64, 8](_EMPTY_PRI))


struct _MaxTree(Movable):
    """An 8-ary cache-line-aligned segment tree over the leaves (the anchors in (query end, index) order) holding each
    present leaf's RMQ priority: level 0 stores 64-byte `SIMD[Float64, 8]` priority blocks with implicit leaf indices,
    and internal levels store `SIMD[Float64, 8]` block maxima plus compact `Int32` winning leaves (ties broken to the
    greater leaf index)."""

    var n_levels: Int
    var int_blk_off: List[Int]
    var l0: List[SIMD[DType.float64, 8]]
    var int_pri: List[SIMD[DType.float64, 8]]
    var int_leaf: List[Int32]

    def __init__(out self, n: Int):
        self.int_blk_off = List[Int](capacity=12)
        self.int_blk_off.append(0)
        var cnt = max(n, 1)
        var nb0 = (cnt + 7) >> 3
        self.l0 = List[SIMD[DType.float64, 8]](length=nb0, fill=SIMD[DType.float64, 8](_EMPTY_PRI))
        if nb0 <= 1:
            self.n_levels = 1
            self.int_pri = List[SIMD[DType.float64, 8]]()
            self.int_leaf = List[Int32]()
            return
        var total_int = 0
        var lvl = 1
        cnt = nb0
        while True:
            self.int_blk_off.append(total_int)
            var nb = (cnt + 7) >> 3
            total_int += nb
            lvl += 1
            if nb <= 1:
                break
            cnt = nb
        self.n_levels = lvl
        self.int_pri = List[SIMD[DType.float64, 8]](length=total_int, fill=SIMD[DType.float64, 8](_EMPTY_PRI))
        self.int_leaf = List[Int32](length=total_int << 3, fill=-1)

    def _recompute_ancestors(mut self, leaf: Int):
        """Recompute internal ancestors of `leaf` while they still hold `leaf`."""
        if self.n_levels <= 1:
            return
        var b0 = self.l0.unsafe_ptr()
        var bi = self.int_pri.unsafe_ptr()
        var pi = bi.unsafe_bitcast[Float64]()
        var lp = self.int_leaf.unsafe_ptr()
        var op = self.int_blk_off.unsafe_ptr()
        var l32 = Int32(leaf)
        var blk = leaf >> 3
        if lp[unsafe_offset=blk] != l32:
            return
        var v0 = b0[unsafe_offset=blk]
        var mx = _reduce_max8(v0)
        pi[unsafe_offset=blk] = mx
        lp[unsafe_offset=blk] = Int32(-1) if mx == _EMPTY_PRI else Int32((blk << 3) + _highest_eq8(v0, mx))
        var idx = blk
        for lvl in range(2, self.n_levels):
            blk = idx >> 3
            var po = (op[unsafe_offset=lvl] << 3) + blk
            if lp[unsafe_offset=po] != l32:
                return
            var child_blk = op[unsafe_offset=lvl - 1] + blk
            var vc = bi[unsafe_offset=child_blk]
            mx = _reduce_max8(vc)
            pi[unsafe_offset=po] = mx
            if mx == _EMPTY_PRI:
                lp[unsafe_offset=po] = Int32(-1)
            else:
                var k = _highest_eq8(vc, mx)
                lp[unsafe_offset=po] = lp[unsafe_offset=(child_blk << 3) + k]
            idx = blk

    def set(mut self, leaf: Int, top: _Top):
        if top.leaf < 0:
            self.remove(leaf)
            return
        var p0 = self.l0.unsafe_ptr().unsafe_bitcast[Float64]()
        var old_pri = p0[unsafe_offset=leaf]
        if top.pri < old_pri:
            p0[unsafe_offset=leaf] = top.pri
            self._recompute_ancestors(leaf)
        elif top.pri > old_pri:
            self.insert(leaf, top)

    def insert(mut self, leaf: Int, top: _Top):
        """Insert `top` into an absent leaf (monotonic increase from `_ABSENT`)."""
        var p0 = self.l0.unsafe_ptr().unsafe_bitcast[Float64]()
        var pri = top.pri
        p0[unsafe_offset=leaf] = pri
        if self.n_levels <= 1:
            return
        var pi = self.int_pri.unsafe_ptr().unsafe_bitcast[Float64]()
        var lp = self.int_leaf.unsafe_ptr()
        var op = self.int_blk_off.unsafe_ptr()
        var l32 = Int32(leaf)
        var idx = leaf
        for lvl in range(1, self.n_levels):
            idx >>= 3
            var o = (op[unsafe_offset=lvl] << 3) + idx
            var cur = pi[unsafe_offset=o]
            if cur > pri:
                return
            if cur == pri and lp[unsafe_offset=o] >= l32:
                return
            pi[unsafe_offset=o] = pri
            lp[unsafe_offset=o] = l32

    def remove(mut self, leaf: Int):
        """Reset a present leaf to `_ABSENT`, walking up only while parent holds `leaf`."""
        self.l0.unsafe_ptr().unsafe_bitcast[Float64]()[unsafe_offset=leaf] = _EMPTY_PRI
        self._recompute_ancestors(leaf)

    def best(self, lo: Int, hi: Int) -> Int:
        """The greatest present leaf of leaves [lo, hi), -1 for none."""
        if lo >= hi:
            return -1
        var b0 = self.l0.unsafe_ptr()
        var ab = lo >> 3
        var bb = (hi - 1) >> 3
        if ab == bb:
            var v = _mask_range8(b0[unsafe_offset=ab], lo & 7, ((hi - 1) & 7) + 1)
            var mx = _reduce_max8(v)
            if mx == _EMPTY_PRI:
                return -1
            return (ab << 3) + _highest_eq8(v, mx)

        var left_pri = _EMPTY_PRI
        var left_lvl = -1
        var left_blk = 0
        var left_v = SIMD[DType.float64, 8](_EMPTY_PRI)
        var right_pri = _EMPTY_PRI
        var right_lvl = -1
        var right_blk = 0
        var right_v = SIMD[DType.float64, 8](_EMPTY_PRI)

        var a: Int
        if (lo & 7) != 0:
            left_v = _mask_ge8(b0[unsafe_offset=ab], lo & 7)
            left_pri = _reduce_max8(left_v)
            left_lvl = 0
            left_blk = ab
            a = ab + 1
        else:
            a = ab
        if (hi & 7) != 0:
            var rb = hi >> 3
            right_v = _mask_lt8(b0[unsafe_offset=rb], hi & 7)
            right_pri = _reduce_max8(right_v)
            right_lvl = 0
            right_blk = rb
        var b = hi >> 3

        var op = self.int_blk_off.unsafe_ptr()
        if a < b:
            var bi = self.int_pri.unsafe_ptr()
            for lvl in range(1, self.n_levels):
                var base = op[unsafe_offset=lvl]
                ab = a >> 3
                bb = (b - 1) >> 3
                if ab == bb:
                    var v = _mask_range8(bi[unsafe_offset=base + ab], a & 7, ((b - 1) & 7) + 1)
                    var mx = _reduce_max8(v)
                    if mx >= left_pri:
                        left_pri = mx
                        left_lvl = lvl
                        left_blk = ab
                        left_v = v
                    break
                if (a & 7) != 0:
                    var v = _mask_ge8(bi[unsafe_offset=base + ab], a & 7)
                    var mx = _reduce_max8(v)
                    if mx >= left_pri:
                        left_pri = mx
                        left_lvl = lvl
                        left_blk = ab
                        left_v = v
                    a = ab + 1
                else:
                    a = ab
                if (b & 7) != 0:
                    var rb = b >> 3
                    var v = _mask_lt8(bi[unsafe_offset=base + rb], b & 7)
                    var mx = _reduce_max8(v)
                    if mx > right_pri:
                        right_pri = mx
                        right_lvl = lvl
                        right_blk = rb
                        right_v = v
                b >>= 3
                if a >= b:
                    break

        var win_pri: Float64
        var win_lvl: Int
        var win_blk: Int
        var win_v: SIMD[DType.float64, 8]
        if right_pri >= left_pri:
            win_pri = right_pri
            win_lvl = right_lvl
            win_blk = right_blk
            win_v = right_v
        else:
            win_pri = left_pri
            win_lvl = left_lvl
            win_blk = left_blk
            win_v = left_v

        if win_pri == _EMPTY_PRI:
            return -1

        var k = _highest_eq8(win_v, win_pri)
        var node = (win_blk << 3) + k
        if win_lvl == 0:
            return node
        var o = (op[unsafe_offset=win_lvl] << 3) + node
        return Int(self.int_leaf.unsafe_ptr()[unsafe_offset=o])


struct _Present(Movable):
    """Which leaves (the anchors in (query end, index) order) are present: a 64-ary bitset hierarchy (1 bit per leaf,
    1 bit per 64 leaves, 1 bit per 4,096 leaves) for predecessor/successor queries without walking absent leaves."""

    var size: Int
    var l0: List[UInt64]
    var l1: List[UInt64]
    var l2: List[UInt64]

    def __init__(out self, n: Int):
        self.size = n
        var n0 = (n + 63) >> 6 if n > 0 else 0
        var n1 = (n0 + 63) >> 6 if n0 > 0 else 0
        var n2 = (n1 + 63) >> 6 if n1 > 0 else 0
        self.l0 = List[UInt64](length=n0, fill=0)
        self.l1 = List[UInt64](length=n1, fill=0)
        self.l2 = List[UInt64](length=n2, fill=0)

    def set(mut self, leaf: Int, present: Bool):
        var l0_p = self.l0.unsafe_ptr()
        var w0 = leaf >> 6
        var b0 = UInt64(1) << UInt64(leaf & 63)
        var old0 = l0_p[unsafe_offset=w0]
        var new0 = (old0 | b0) if present else (old0 & ~b0)
        if new0 == old0:
            return
        l0_p[unsafe_offset=w0] = new0
        if present:
            if old0 != 0:
                return
            var l1_p = self.l1.unsafe_ptr()
            var w1 = w0 >> 6
            var b1 = UInt64(1) << UInt64(w0 & 63)
            var old1 = l1_p[unsafe_offset=w1]
            l1_p[unsafe_offset=w1] = old1 | b1
            if old1 != 0:
                return
            var l2_p = self.l2.unsafe_ptr()
            var w2 = w1 >> 6
            var b2 = UInt64(1) << UInt64(w1 & 63)
            l2_p[unsafe_offset=w2] |= b2
        else:
            if new0 != 0:
                return
            var l1_p = self.l1.unsafe_ptr()
            var w1 = w0 >> 6
            var b1 = UInt64(1) << UInt64(w0 & 63)
            var new1 = l1_p[unsafe_offset=w1] & ~b1
            l1_p[unsafe_offset=w1] = new1
            if new1 != 0:
                return
            var l2_p = self.l2.unsafe_ptr()
            var w2 = w1 >> 6
            var b2 = UInt64(1) << UInt64(w1 & 63)
            l2_p[unsafe_offset=w2] &= ~b2

    def at_or_after(self, leaf: Int) -> Int:
        """The first present leaf at or after `leaf`, -1 for none."""
        if leaf >= self.size or self.size == 0:
            return -1
        var at = max(leaf, 0)
        var w0 = at >> 6
        var bit = at & 63
        var mask0 = ~UInt64(0) << UInt64(bit)
        var x0 = self.l0[w0] & mask0
        if x0 != 0:
            return (w0 << 6) + Int(count_trailing_zeros(x0))
        var w1 = w0 >> 6
        var rem1 = w0 & 63
        if rem1 < 63:
            var mask1 = ~UInt64(0) << UInt64(rem1 + 1)
            var x1 = self.l1[w1] & mask1
            if x1 != 0:
                var tw0 = (w1 << 6) + Int(count_trailing_zeros(x1))
                return (tw0 << 6) + Int(count_trailing_zeros(self.l0[tw0]))
        var w2 = w1 >> 6
        var rem2 = w1 & 63
        if rem2 < 63:
            var mask2 = ~UInt64(0) << UInt64(rem2 + 1)
            var x2 = self.l2[w2] & mask2
            if x2 != 0:
                var tw1 = (w2 << 6) + Int(count_trailing_zeros(x2))
                var tw0 = (tw1 << 6) + Int(count_trailing_zeros(self.l1[tw1]))
                return (tw0 << 6) + Int(count_trailing_zeros(self.l0[tw0]))
        var iw2 = w2 + 1
        var n2 = len(self.l2)
        while iw2 < n2:
            var x2 = self.l2[iw2]
            if x2 != 0:
                var tw1 = (iw2 << 6) + Int(count_trailing_zeros(x2))
                var tw0 = (tw1 << 6) + Int(count_trailing_zeros(self.l1[tw1]))
                return (tw0 << 6) + Int(count_trailing_zeros(self.l0[tw0]))
            iw2 += 1
        return -1

    def at_or_before(self, leaf: Int) -> Int:
        """The last present leaf at or before `leaf`, -1 for none."""
        if leaf < 0 or self.size == 0:
            return -1
        var at = min(leaf, self.size - 1)
        var w0 = at >> 6
        var bit = at & 63
        var mask0 = ~UInt64(0) >> UInt64(63 - bit)
        var x0 = self.l0[w0] & mask0
        if x0 != 0:
            return (w0 << 6) + (63 - Int(count_leading_zeros(x0)))
        var w1 = w0 >> 6
        var rem1 = w0 & 63
        if rem1 > 0:
            var mask1 = (UInt64(1) << UInt64(rem1)) - 1
            var x1 = self.l1[w1] & mask1
            if x1 != 0:
                var tw0 = (w1 << 6) + (63 - Int(count_leading_zeros(x1)))
                return (tw0 << 6) + (63 - Int(count_leading_zeros(self.l0[tw0])))
        var w2 = w1 >> 6
        var rem2 = w1 & 63
        if rem2 > 0:
            var mask2 = (UInt64(1) << UInt64(rem2)) - 1
            var x2 = self.l2[w2] & mask2
            if x2 != 0:
                var tw1 = (w2 << 6) + (63 - Int(count_leading_zeros(x2)))
                var tw0 = (tw1 << 6) + (63 - Int(count_leading_zeros(self.l1[tw1])))
                return (tw0 << 6) + (63 - Int(count_leading_zeros(self.l0[tw0])))
        var iw2 = w2 - 1
        while iw2 >= 0:
            var x2 = self.l2[iw2]
            if x2 != 0:
                var tw1 = (iw2 << 6) + (63 - Int(count_leading_zeros(x2)))
                var tw0 = (tw1 << 6) + (63 - Int(count_leading_zeros(self.l1[tw1])))
                return (tw0 << 6) + (63 - Int(count_leading_zeros(self.l0[tw0])))
            iw2 -= 1
        return -1


@inline(.always)
def _mg_log2(x: Float32) -> Float32:
    """minimap2's mg_log2: log2 from the float's exponent and a polynomial in its mantissa (not exact; x >= 2)."""
    var i = bitcast[.uint32](x)
    var log_2 = Float32(Int((i >> 23) & 255) - 128)
    i &= ~(UInt32(255) << 23)
    i += UInt32(127) << 23
    var z = bitcast[.float32](i)
    return log_2 + (Float32(-0.34484843) * z + Float32(2.02466578)) * z - Float32(0.67487759)


@inline(.always)
def _penalty(dd: Int, pen_gap: Float32) -> Int:
    """comput_sc_simple's penalty for a gap difference `dd` (0 for none)."""
    if dd == 0:
        return 0
    return Int(pen_gap * Float32(dd) + Float32(0.5) * _mg_log2(Float32(dd + 1)))


def _build_penalty_table() -> Array[Int32, PENALTIES]:
    var table = Array[Int32, PENALTIES](fill=0)
    for dd in range(PENALTIES):
        table[dd] = Int32(_penalty(dd, _PEN_GAP))
    return table^


@inline(.always)
def _score(ai: Seed, aj: Seed, pen_gap: Float32) -> Tuple[Int, Bool, Int]:
    """comput_sc_simple (no skip penalty): `(score, exact, width)`."""
    var dq = ai.q - aj.q
    var dr = ai.x - aj.x
    var dd = dr - dq if dr > dq else dq - dr
    var dg = min(dr, dq)
    var sc = min(aj.span, dg)
    var exact = dd == 0 and dg <= aj.span
    if dd != 0 or dq > aj.span:
        sc -= _penalty(dd, pen_gap)
    return (sc, exact, dd)


@inline(.never)
def _walk[
    check_bw: Bool
](
    leaves: MutPointer[_Leaf, _],
    penalty: ImmPointer[Int32, _],
    start: Int,
    i: Int32,
    xi: Int32,
    yi: Int32,
    bw: Int32,
    var max_f: Int32,
    var max_j: Int32,
) -> Tuple[Int, Int]:
    """mg_lchain_rmq's inner loop for anchor `i`: the inner window's anchors from leaf `start`, query end descending
    (minimap2's inner tree, walked back), each scored by `_score` with its penalty read from the table; the best
    score and predecessor, as given if none beats them. Out of line, the loop keeps its values in registers."""
    var n_skip = Int32(0)
    var m = start
    while m >= 0:
        ref here = leaves[unsafe_offset=m]
        m = Int(here.before)
        var dq = yi - here.q
        if dq > Int32(RMQ_INNER_DIST):
            break
        var dr = xi - here.x
        var dd = dr - dq if dr > dq else dq - dr
        comptime if check_bw:
            if dd > bw:
                continue
        var s = here.f + min(here.span, min(dr, dq)) - penalty[unsafe_offset=Int(UInt32(dd))]
        if s > max_f:
            max_f = s
            max_j = here.j
            if n_skip > 0:
                n_skip -= 1
        elif here.t == i:
            n_skip += 1
            if n_skip > MAX_CHAIN_SKIP:
                break
        var prior = Int(here.p)
        if prior >= 0:
            leaves[unsafe_offset=prior].t = i
    return (Int(max_f), Int(max_j))


def _backtrack_chains[
    idx_type: DType
](a: List[Seed], leaf: List[Scalar[idx_type]], leaves: List[_Leaf], bw: Int) -> List[List[Seed]]:
    """mg_chain_backtrack: extracts non-overlapping chains in descending score order."""
    var n = len(a)
    var raw_chains = List[List[Seed]]()
    var t = List[UInt8](length=n, fill=0)
    var z = List[UInt64](unsafe_uninit_length=n)
    var leaves_p = leaves.unsafe_ptr()
    var leaf_p = leaf.unsafe_ptr()
    var z_p = z.unsafe_ptr()
    var z_len = 0
    for m in range(n):
        var fi = Int(leaves_p[unsafe_offset=m].f)
        if fi >= MIN_CHAIN_SCORE:
            z_p[unsafe_offset=z_len] = (UInt64(fi) << 32) | UInt64(Int(leaves_p[unsafe_offset=m].j))
            z_len += 1
    z.shrink(z_len)
    radix_sort(z)
    var t_p = t.unsafe_ptr()
    var a_p = a.unsafe_ptr()
    z_p = z.unsafe_ptr()
    var members = List[Int](capacity=64)
    var order_keys = List[UInt64]()
    var is_sorted = True
    var prev_sc = Int.max
    var k = z_len - 1
    while k >= 0:
        var entry = z_p[unsafe_offset=k]
        var zf = Int(entry >> 32)
        var zi = Int(entry & 0xFFFFFFFF)
        k -= 1
        var m = Int(leaf_p[unsafe_offset=zi])
        if t_p[unsafe_offset=m] != 0:
            continue
        members.clear()
        var best_len = 0
        var max_s = 0
        while True:
            members.append(m)
            t_p[unsafe_offset=m] = 1
            m = Int(leaves_p[unsafe_offset=m].p)
            var s = zf if m < 0 else zf - Int(leaves_p[unsafe_offset=m].f)
            if s > max_s:
                max_s = s
                best_len = len(members)
            elif max_s - s > bw:
                break
            if not (m >= 0 and t_p[unsafe_offset=m] == 0):
                break
        var total_len = len(members)
        var mem_p = members.unsafe_ptr()
        for km in range(best_len, total_len):
            t_p[unsafe_offset=mem_p[unsafe_offset=km]] = 0
        if max_s >= MIN_CHAIN_SCORE and best_len >= MIN_CNT:
            var chain = List[Seed](unsafe_uninit_length=best_len)
            var ch_p = chain.unsafe_ptr()
            for km in range(best_len):
                var anchor_idx = Int(leaves_p[unsafe_offset=mem_p[unsafe_offset=best_len - 1 - km]].j)
                ch_p[unsafe_offset=km] = a_p[unsafe_offset=anchor_idx]
            var idx = len(raw_chains)
            if max_s > prev_sc:
                is_sorted = False
            prev_sc = max_s
            order_keys.append((UInt64(max_s) << 32) | UInt64(~UInt32(idx)))
            raw_chains.append(chain^)
    var k_chains = len(raw_chains)
    if is_sorted or k_chains <= 1:
        return raw_chains^
    radix_sort(order_keys)
    var chains = List[List[Seed]](capacity=k_chains)
    var ok_p = order_keys.unsafe_ptr()
    for r in range(k_chains - 1, -1, -1):
        var idx = Int((~ok_p[unsafe_offset=r]) & 0xFFFFFFFF)
        var c = List[Seed]()
        swap(c, raw_chains[idx])
        chains.append(c^)
    return chains^


def _rmq_chains_impl[idx_type: DType](a: List[Seed], bw: Int) -> List[List[Seed]]:
    var n = len(a)
    comptime PENALTY_TABLE = _build_penalty_table()
    var max_dist = max(MAX_GAP, bw)
    var max_dist_inner = min(RMQ_INNER_DIST, max_dist)
    var a_p = a.unsafe_ptr()
    var keys = List[UInt64](unsafe_uninit_length=n)
    var keys_p = keys.unsafe_ptr()
    for j in range(n):
        keys_p[unsafe_offset=j] = (UInt64(a_p[unsafe_offset=j].q) << 32) | UInt64(j)
    radix_sort(keys)
    keys_p = keys.unsafe_ptr()
    var leaf = List[Scalar[idx_type]](unsafe_uninit_length=n)
    var leaves = List[_Leaf](unsafe_uninit_length=n)
    var first = List[Scalar[idx_type]](unsafe_uninit_length=n)
    var near = List[Scalar[idx_type]](unsafe_uninit_length=n)
    var leaf_p = leaf.unsafe_ptr()
    var leaves_p = leaves.unsafe_ptr()
    var first_p = first.unsafe_ptr()
    var near_p = near.unsafe_ptr()
    var run = 0
    var lo = 0
    for m in range(n):
        var key_m = keys_p[unsafe_offset=m]
        var j = Int(key_m & 0xFFFFFFFF)
        var q = Int(key_m >> 32)
        leaf_p[unsafe_offset=j] = Scalar[idx_type](m)
        var aj = a_p[unsafe_offset=j]
        leaves_p[unsafe_offset=m] = _Leaf(
            x=Int32(aj.x), q=Int32(q), span=Int32(aj.span), f=0, j=Int32(j), p=-1, t=0, before=-1
        )
        if q != Int(keys_p[unsafe_offset=run] >> 32):
            run = m
        while Int(keys_p[unsafe_offset=lo] >> 32) <= q - max_dist:
            lo += 1
        first_p[unsafe_offset=m] = Scalar[idx_type](run)
        near_p[unsafe_offset=m] = Scalar[idx_type](lo)
    var outer = _MaxTree(n)
    var inner = _Present(n)
    var after = List[Scalar[idx_type]](length=n, fill=Scalar[idx_type](-1))
    var after_p = after.unsafe_ptr()
    var i0 = 0
    var st = 0
    var st_inner = 0
    var penalty_p = global_constant[PENALTY_TABLE]().unsafe_ptr()
    var check_bw = bw < max_dist_inner
    var bw32 = Int32(bw)
    var half_pen_gap = 0.5 * Float64(_PEN_GAP)
    for i in range(n):
        var ai = a_p[unsafe_offset=i]
        var max_j = -1
        var max_f = ai.span
        if i0 < i and a_p[unsafe_offset=i0].x != ai.x:
            for j in range(i0, i):
                var m = Int(leaf_p[unsafe_offset=j])
                var aj = a_p[unsafe_offset=j]
                outer.insert(
                    m,
                    _Top(pri=Float64(leaves_p[unsafe_offset=m].f) + half_pen_gap * Float64(aj.x + aj.q), leaf=m),
                )
                var prior = inner.at_or_before(m - 1)
                var next = Int(after_p[unsafe_offset=prior]) if prior >= 0 else inner.at_or_after(m + 1)
                leaves_p[unsafe_offset=m].before = Int32(prior)
                after_p[unsafe_offset=m] = Scalar[idx_type](next)
                if prior >= 0:
                    after_p[unsafe_offset=prior] = Scalar[idx_type](m)
                if next >= 0:
                    leaves_p[unsafe_offset=next].before = Int32(m)
                inner.set(m, True)
            i0 = i
        while st < i and ai.x > a_p[unsafe_offset=st].x + max_dist:
            if st < i0:
                outer.remove(Int(leaf_p[unsafe_offset=st]))
            st += 1
        while st_inner < i and ai.x > a_p[unsafe_offset=st_inner].x + max_dist_inner:
            var m = Int(leaf_p[unsafe_offset=st_inner])
            var prior = Int(leaves_p[unsafe_offset=m].before)
            var next = Int(after_p[unsafe_offset=m])
            if prior >= 0:
                after_p[unsafe_offset=prior] = Scalar[idx_type](next)
            if next >= 0:
                leaves_p[unsafe_offset=next].before = Int32(prior)
            leaves_p[unsafe_offset=m].before = -1
            after_p[unsafe_offset=m] = Scalar[idx_type](-1)
            inner.set(m, False)
            st_inner += 1
        var yi = ai.q
        var mi = Int(leaf_p[unsafe_offset=i])
        var first_mi = Int(first_p[unsafe_offset=mi])
        var best = outer.best(Int(near_p[unsafe_offset=mi]), first_mi)
        if best >= 0:
            var j = Int(leaves_p[unsafe_offset=best].j)
            var scored = _score(ai, a_p[unsafe_offset=j], _PEN_GAP)
            var sc = Int(leaves_p[unsafe_offset=best].f) + scored[0]
            if scored[2] <= bw and sc > max_f:
                max_f = sc
                max_j = j
            if not scored[1] and yi > 0:
                var start = inner.at_or_before(first_mi - 1)
                if start >= 0:
                    var yi32 = Int32(yi)
                    var walked = _walk[True](
                        leaves_p, penalty_p, start, Int32(i), Int32(ai.x), yi32, bw32, Int32(max_f), Int32(max_j)
                    ) if check_bw else _walk[False](
                        leaves_p, penalty_p, start, Int32(i), Int32(ai.x), yi32, bw32, Int32(max_f), Int32(max_j)
                    )
                    max_f = walked[0]
                    max_j = walked[1]
        leaves_p[unsafe_offset=mi].f = Int32(max_f)
        leaves_p[unsafe_offset=mi].p = Int32(leaf_p[unsafe_offset=max_j]) if max_j >= 0 else -1
    return _backtrack_chains[idx_type](a, leaf, leaves, bw)


def rmq_chains(a: List[Seed], bw: Int) -> List[List[Seed]]:
    """mg_lchain_rmq and mg_chain_backtrack: the chains, the best first, each its seeds in order."""
    var n = len(a)
    if n == 0:
        return List[List[Seed]]()
    if n < Int(Int32.max):
        return _rmq_chains_impl[DType.int32](a, bw)
    return _rmq_chains_impl[DType.int64](a, bw)


def primary_chain(a: List[Seed], query_len: Int) -> List[Seed]:
    """The primary chain of `a`, as map.c gets it: re-chained at `BW_LONG` over every chain's seeds when there are
    several."""
    var chains = rmq_chains(a, BW)
    if len(chains) > 1:
        var first = 0
        for c in range(1, len(chains)):
            if chains[c][0].x < chains[first][0].x:
                first = c
        var st = chains[first][0].q
        var en = chains[first][len(chains[first]) - 1].q
        if query_len - (en - st) > RMQ_RESCUE_SIZE or Float64(en - st) > Float64(query_len) * RMQ_RESCUE_RATIO:
            var pooled = List[Seed]()
            for c in chains:
                for s in c:
                    pooled.append(s)
            chains = rmq_chains(sorted_seeds(pooled), BW_LONG)
    if len(chains) == 0:
        return List[Seed]()
    return chains[0].copy()


def primary_chain(index: ReferenceIndex, query: List[UInt8]) -> List[Seed]:
    """The primary chain of `query` against pre-indexed `index`."""
    return primary_chain(collect_anchors(index, query), len(query))


def primary_chain(reference: List[UInt8], query: List[UInt8]) -> List[Seed]:
    """The primary chain of `query` against `reference`."""
    return primary_chain(collect_anchors(reference, query), len(query))
