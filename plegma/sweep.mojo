"""SIMD Suzuki-Kasahara difference-sweep distance for symmetric two-piece convex affine costs.

Provides exact `GLOBAL`, `PREFIX`, and `SUFFIX` distances in O(min(m, n)) L1-resident scratch memory (tens of KB
instead of multi-MB bidirectional WFA `Fronts[5]` rings) when reads diverge sharply or overhang long references.
"""

from std.math import ceildiv
from std.memory import unsafe_memcpy, unsafe_memset
from std.sys import simd_width_of

from karan import Costs, Mode


struct SweepScratch(Movable):
    """Reusable L1-resident scratch buffers for `sweep_distance_two_piece`."""

    var down: List[UInt8]
    var across: List[UInt8]
    var cells8: List[Int8]
    var cells16: List[Int16]
    var rev_ref: List[UInt8]
    var rev_query: List[UInt8]

    def __init__(out self):
        self.down = List[UInt8]()
        self.across = List[UInt8]()
        self.cells8 = List[Int8]()
        self.cells16 = List[Int16]()
        self.rev_ref = List[UInt8]()
        self.rev_query = List[UInt8]()

    def trim(mut self, max_bytes: Int = 2 * 1024 * 1024):
        var total = (
            self.down.capacity()
            + self.across.capacity()
            + self.cells8.capacity()
            + self.cells16.capacity() * 2
            + self.rev_ref.capacity()
            + self.rev_query.capacity()
        )
        if total > max_bytes:
            self.down = List[UInt8]()
            self.across = List[UInt8]()
            self.cells8 = List[Int8]()
            self.cells16 = List[Int16]()
            self.rev_ref = List[UInt8]()
            self.rev_query = List[UInt8]()


@inline(.always)
def _gap_two(k: Int, o1: Int, e1: Int, o2: Int, e2: Int) -> Int:
    if k <= 0:
        return 0
    return min(o1 + k * e1, o2 + k * e2)


@inline(.always)
def _max_gap_for_cost(cost: Int, o1: Int, e1: Int, o2: Int, e2: Int) -> Int:
    """Largest gap length `k >= 0` with `_gap_two(k, o1, e1, o2, e2) <= cost`
    (requires `o1 >= 0`, `o2 >= 0`, `e1 > 0`, `e2 > 0`)."""
    if cost <= 0:
        return 0
    var k = 0
    if cost >= o1:
        k = (cost - o1) // e1
    if cost >= o2:
        var k2 = (cost - o2) // e2
        if k2 > k:
            k = k2
    return k


@inline(.always)
def _hamming_prefix_cost_bounded(
    reference: ImmSpan[UInt8, _],
    query: ImmSpan[UInt8, _],
    mm: Int,
    limit: Int,
    suffix: Bool,
) -> Int:
    """Exact mismatch cost of aligning `query` against the anchored `len(query)`-base prefix or suffix of `reference`
    (requires `len(reference) >= len(query)`), stopping early once `cost >= limit`."""
    var m = len(query)
    var n = len(reference)
    if m == 0 or mm == 0:
        return 0
    var qp = query.unsafe_ptr()
    var rp = reference.unsafe_ptr()
    var cost = 0
    if suffix:
        var off = n - m
        for i in range(m - 1, -1, -1):
            if qp[unsafe_offset=i] != rp[unsafe_offset=off + i]:
                cost += mm
                if cost >= limit:
                    return limit
    else:
        for i in range(m):
            if qp[unsafe_offset=i] != rp[unsafe_offset=i]:
                cost += mm
                if cost >= limit:
                    return limit
    return cost


@inline(.always)
def is_symmetric_two_piece(costs: Costs) -> Bool:
    return (
        costs.opening2 >= 0
        and costs.deletion_opening == costs.opening
        and costs.deletion_extension == costs.extension
        and costs.deletion_opening2 == costs.opening2
        and costs.deletion_extension2 == costs.extension2
        and costs.opening >= 0
        and costs.extension > 0
        and costs.extension2 > 0
        and costs.mismatch > 0
    )


def _reverse_into(src: ImmSpan[UInt8, _], mut dst: List[UInt8]):
    var n = len(src)
    dst.resize(unsafe_uninit_length=n)
    var sp = src.unsafe_ptr()
    var dp = dst.unsafe_ptr()
    for i in range(n):
        dp[unsafe_offset=i] = sp[unsafe_offset=n - 1 - i]


def _sweep_core[
    dt: DType, prefix: Bool
](
    first: ImmSpan[UInt8, _],
    second: ImmSpan[UInt8, _],
    mismatch_s: Int,
    o1: Int,
    e1: Int,
    o2: Int,
    e2: Int,
    mut down: List[UInt8],
    mut across: List[UInt8],
    mut cells: List[Scalar[dt]],
    can_prune: Bool = False,
) -> Int:
    comptime WIDTH = simd_width_of[dt]()
    comptime Value = Scalar[dt]
    comptime Lanes = SIMD[dt, WIDTH]
    var rows = len(first)
    var columns = len(second)
    var span = rows + 2 + 2 * WIDTH
    var total_diags = rows + columns

    down.resize(unsafe_uninit_length=span)
    unsafe_memset(down.unsafe_ptr(), 0, span)
    if rows > 0:
        unsafe_memcpy(dest=down.unsafe_ptr().unsafe_offset(1), src=first.unsafe_ptr(), count=rows)

    var across_len = columns + span
    across.resize(unsafe_uninit_length=across_len)
    unsafe_memset(across.unsafe_ptr(), 0, across_len)
    var ap = across.unsafe_ptr()
    var sp2 = second.unsafe_ptr()
    for col in range(columns):
        ap[unsafe_offset=columns - 1 - col] = sp2[unsafe_offset=col]

    var cells_len = 6 * span
    cells.resize(unsafe_uninit_length=cells_len)
    unsafe_memset(cells.unsafe_ptr(), 0, cells_len)

    var delete_open = o1 + e1
    var delete_open2 = o2 + e2
    var mismatch = Lanes(Value(mismatch_s))
    var opened = Lanes(Value(delete_open))
    var ext1 = Lanes(Value(e1))
    var opened2 = Lanes(Value(delete_open2))
    var ext2 = Lanes(Value(e2))
    var nothing = Lanes(0)

    var down_p = down.unsafe_ptr()
    var across_p = across.unsafe_ptr()
    var cp = cells.unsafe_ptr()
    var up_cells = cp
    var left_cells = cp.unsafe_offset(span)
    var del_cells = cp.unsafe_offset(2 * span)
    var ins_cells = cp.unsafe_offset(3 * span)
    var del2_cells = cp.unsafe_offset(4 * span)
    var ins2_cells = cp.unsafe_offset(5 * span)

    var total = _gap_two(rows, o1, e1, o2, e2)
    var best = total
    var columns_eff = columns
    var stop_diag = total_diags

    for diagonal in range(1, total_diags + 1):
        comptime if prefix:
            if diagonal > stop_diag:
                break
        var low = max(1, diagonal - columns_eff)
        var high = min(rows, diagonal - 1)
        var lag = columns - diagonal
        var row = low + (ceildiv(high - low + 1, WIDTH) - 1) * WIDTH if high >= low else low - WIDTH
        while row >= low:
            var above = row - 1
            var left = row
            var mine = down_p.unsafe_offset(row).unsafe_load[width=WIDTH]()
            var theirs = across_p.unsafe_offset(lag + row).unsafe_load[width=WIDTH]()
            var substituted = mine.eq(theirs).select(nothing, mismatch)
            var above_over = left_cells.unsafe_offset(above).unsafe_load[width=WIDTH]()
            var left_over = up_cells.unsafe_offset(left).unsafe_load[width=WIDTH]()
            var ext_del = del_cells.unsafe_offset(above).unsafe_load[width=WIDTH]()
            var ext_ins = ins_cells.unsafe_offset(left).unsafe_load[width=WIDTH]()
            var ext_del2 = del2_cells.unsafe_offset(above).unsafe_load[width=WIDTH]()
            var ext_ins2 = ins2_cells.unsafe_offset(left).unsafe_load[width=WIDTH]()
            var deletion = min(opened, ext_del) + above_over
            var insertion = min(opened, ext_ins) + left_over
            var deletion2 = min(opened2, ext_del2) + above_over
            var insertion2 = min(opened2, ext_ins2) + left_over
            var cost = min(substituted, min(min(deletion, insertion), min(deletion2, insertion2)))
            up_cells.unsafe_offset(row).unsafe_store(cost - above_over)
            left_cells.unsafe_offset(row).unsafe_store(cost - left_over)
            del_cells.unsafe_offset(row).unsafe_store(deletion - cost + ext1)
            ins_cells.unsafe_offset(row).unsafe_store(insertion - cost + ext1)
            del2_cells.unsafe_offset(row).unsafe_store(deletion2 - cost + ext2)
            ins2_cells.unsafe_offset(row).unsafe_store(insertion2 - cost + ext2)
            row -= WIDTH
        if diagonal <= columns_eff:
            var dg = Value(_gap_two(diagonal, o1, e1, o2, e2) - _gap_two(diagonal - 1, o1, e1, o2, e2))
            left_cells[unsafe_offset=0] = dg
            del_cells[unsafe_offset=0] = Value(delete_open + 1)
            del2_cells[unsafe_offset=0] = Value(delete_open2 + 1)
        if diagonal <= rows:
            var ug = Value(_gap_two(diagonal, o1, e1, o2, e2) - _gap_two(diagonal - 1, o1, e1, o2, e2))
            up_cells[unsafe_offset=diagonal] = ug
            ins_cells[unsafe_offset=diagonal] = Value(delete_open + 1)
            ins2_cells[unsafe_offset=diagonal] = Value(delete_open2 + 1)
        if diagonal > rows:
            total += Int(left_cells[unsafe_offset=rows])
            comptime if prefix:
                if total < best:
                    best = total
                    if can_prune:
                        if best <= 0:
                            return 0
                        if columns_eff > rows:
                            var limit_cols = rows + _max_gap_for_cost(best - 1, o1, e1, o2, e2)
                            if limit_cols < columns_eff:
                                columns_eff = limit_cols
                                stop_diag = rows + columns_eff
    return best if prefix else total


def sweep_distance_two_piece(
    reference: ImmSpan[UInt8, _],
    query: ImmSpan[UInt8, _],
    costs: Costs,
    mode: Mode,
    mut scratch: SweepScratch,
    max_cost: Int = Int.max,
) -> Int:
    """Exact distance for symmetric two-piece affine `costs` across `GLOBAL`, `PREFIX`, and `SUFFIX` modes."""
    var m = len(query)
    var n = len(reference)
    if mode == Mode.PREFIX:
        if m == 0:
            return 0
        if n == 0:
            return _gap_two(m, costs.opening, costs.extension, costs.opening2, costs.extension2)
    elif mode == Mode.SUFFIX:
        if m == 0:
            return 0
        if n == 0:
            return _gap_two(m, costs.opening, costs.extension, costs.opening2, costs.extension2)
    else:
        if m == 0:
            return _gap_two(n, costs.opening, costs.extension, costs.opening2, costs.extension2)
        if n == 0:
            return _gap_two(m, costs.opening, costs.extension, costs.opening2, costs.extension2)

    var mm = costs.mismatch
    var o1 = costs.opening
    var e1 = costs.extension
    var o2 = costs.opening2
    var e2 = costs.extension2
    var scale = 1
    if (mm & 1) == 0 and (o1 & 1) == 0 and (e1 & 1) == 0 and (o2 & 1) == 0 and (e2 & 1) == 0:
        scale = 2
        mm >>= 1
        o1 >>= 1
        e1 >>= 1
        o2 >>= 1
        e2 >>= 1
    var use_i8 = 5 * (o2 + e2) < 127 and mm <= 126 and 2 * (o1 + e1) <= 126

    var can_prune = o1 >= 0 and o2 >= 0 and e1 >= e2 and e2 > 0 and mm >= 0
    if mode == Mode.SUFFIX or mode == Mode.PREFIX:
        var ref_span = reference
        if can_prune and n > m:
            if max_cost < 0:
                return scale * _gap_two(m, o1, e1, o2, e2)
            var ub = _gap_two(m, o1, e1, o2, e2)
            if max_cost < Int.max:
                var max_cost_s = max_cost // scale
                if max_cost_s < ub:
                    ub = max_cost_s
            if ub > 0:
                var ham = _hamming_prefix_cost_bounded(
                    reference, query, mm, ub, mode == Mode.SUFFIX
                )
                if ham < ub:
                    ub = ham
                    if ub == 0:
                        return 0
            elif _hamming_prefix_cost_bounded(reference, query, mm, 1, mode == Mode.SUFFIX) == 0:
                return 0
            var take = m + _max_gap_for_cost(ub, o1, e1, o2, e2)
            if take < n:
                ref_span = reference[n - take : n] if mode == Mode.SUFFIX else reference[0:take]
        if mode == Mode.SUFFIX:
            _reverse_into(query, scratch.rev_query)
            _reverse_into(ref_span, scratch.rev_ref)
            var fq = Span(scratch.rev_query)
            var fr = Span(scratch.rev_ref)
            if use_i8:
                return scale * _sweep_core[DType.int8, True](
                    fq, fr, mm, o1, e1, o2, e2, scratch.down, scratch.across, scratch.cells8, can_prune
                )
            return scale * _sweep_core[DType.int16, True](
                fq, fr, mm, o1, e1, o2, e2, scratch.down, scratch.across, scratch.cells16, can_prune
            )
        if use_i8:
            return scale * _sweep_core[DType.int8, True](
                query, ref_span, mm, o1, e1, o2, e2, scratch.down, scratch.across, scratch.cells8, can_prune
            )
        return scale * _sweep_core[DType.int16, True](
            query, ref_span, mm, o1, e1, o2, e2, scratch.down, scratch.across, scratch.cells16, can_prune
        )

    # GLOBAL: put shorter sequence down rows to maximize L1 locality.
    if m <= n:
        if use_i8:
            return scale * _sweep_core[DType.int8, False](
                query, reference, mm, o1, e1, o2, e2, scratch.down, scratch.across, scratch.cells8
            )
        return scale * _sweep_core[DType.int16, False](
            query, reference, mm, o1, e1, o2, e2, scratch.down, scratch.across, scratch.cells16
        )
    if use_i8:
        return scale * _sweep_core[DType.int8, False](
            reference, query, mm, o1, e1, o2, e2, scratch.down, scratch.across, scratch.cells8
        )
    return scale * _sweep_core[DType.int16, False](
        reference, query, mm, o1, e1, o2, e2, scratch.down, scratch.across, scratch.cells16
    )
