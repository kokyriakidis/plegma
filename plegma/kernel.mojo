"""Aligning a sequence to the whole graph: banded dynamic programming over the graph's nodes in topological order.

Scores are maximized, as abPOA's: a match earns `match`, a mismatch costs `mismatch`, a gap of `k` letters costs
the less of `open1 + extend1 k` and `open2 + extend2 k` (convex; `open2` 0 makes it affine, `open1` 0 linear).
Each node's row covers only its band of query positions: abPOA's adaptive band, `b + f m` letters either side of
the predecessors' best cells and of the diagonal the node's remaining path (along the heaviest edges) leaves.

Memory follows the band and the graph's width, not the graph times the query. A row's scores live only until its
last successor is computed; what the traceback needs is one byte per cell (where each cell's score came from), and
at nodes with several predecessors three more (which predecessor each move came from).
"""

from std.bit import count_leading_zeros, count_trailing_zeros
from std.math import clamp, iota
from std.memory import unsafe_memcpy
from std.sys import simd_width_of, size_of

from .alphabet import encode_base
from .graph import Graph
from .kernel_simd import (
    _End,
    _drop,
    _fill,
    _first_last_equal_from_first,
    _first_last_equal_vec,
    _floor,
    _last,
    _moved,
    _neg,
    _prefix_max,
    _up,
    _reach,
    _rebased,
    _zero,
)
from .topology import Topology


comptime SOURCE = -1
"""The left end before every path's first node."""
comptime SINK = -2
"""The right end after every path's last node."""
comptime GLOBAL = 0
"""The whole query against a path from a graph source to a graph sink."""
comptime LOCAL = 1
"""The best-scoring part of the query against any part of a path."""
comptime EXTENSION = 2
"""From the graph's sources and the query's start, as far as it pays."""
comptime PREFIX = 3
"""A read anchored at the graph's start: from a source and the query's start, every query letter, ending at any node;
past a sink, the query's remaining letters are free (an overhang the graph does not hold yet)."""
comptime SUFFIX = 4
"""A read anchored at the graph's end: from any node (the query's letters before a source free: an overhang), every
query letter, ending at a sink."""

comptime BOTH = 0
"""A read spanning both anchors of a local assembly (aligned `GLOBAL`)."""
comptime LEFT = 1
"""A read fixed at the left anchor only (aligned `PREFIX`)."""
comptime RIGHT = 2
"""A read fixed at the right anchor only (aligned `SUFFIX`)."""
comptime INSIDE = 3
"""A read covering neither anchor, inside the region: it builds no consensus, and is aligned inside one
(`clustered_consensus`)."""


# A cell's traceback byte: where its score came from (the low three bits), and whether each gap state extended
# a gap (rather than opening one).
comptime _DIAGONAL = UInt8(0)
comptime _DELETION1 = UInt8(1)
comptime _DELETION2 = UInt8(2)
comptime _INSERTION1 = UInt8(3)
comptime _INSERTION2 = UInt8(4)
comptime _START = UInt8(5)
comptime _SOURCE = UInt8(7)
comptime _D1_EXTENDS = UInt8(8)
comptime _D2_EXTENDS = UInt8(16)
comptime _F1_EXTENDS = UInt8(32)  # the insertion flags: whether the next cell's gap extends this one's
comptime _F2_EXTENDS = UInt8(64)


comptime REBASE = 512
"""A row of 16-bit scores moves to a base of its own when its best passes this, up or down."""
comptime REBASED_SPAN = 24576
"""The widest row 16-bit lanes take with loop-invariant `e_index` and bases: guarded by `_rebased_span_fits`."""


@inline(.always)
def _banded(mode: Int) -> Bool:
    """Whether `mode` runs in the adaptive band: those that use every query letter."""
    return mode == GLOBAL or mode == PREFIX or mode == SUFFIX


def _scoring_fits_16(scoring: Scoring) -> Bool:
    """Whether `scoring` penalties and loop-invariant SIMD `e_index` leave headroom around `_neg[.int16]()` without
    16-bit wraparound."""
    comptime V16 = simd_width_of[DType.int16]()
    var headroom = 32000 + Int(_neg[.int16]())
    var max_e = Int(max(scoring.extend1, scoring.extend2))
    var e_peak = max_e * V16
    var max_open = Int(max(scoring.open1, scoring.open2))
    return (
        Int(scoring.mismatch) < headroom
        and max_open + e_peak < headroom
        and REBASE + Int(scoring.match_score) < headroom
        and REBASE + Int(scoring.match_score) + e_peak < 32000
    )


def _fits_16_bits(scoring: Scoring, m: Int, n: Int) -> Bool:
    """Whether every score an alignment of `m` letters to `n` nodes can reach fits 16-bit lanes: a cell is
    never below deleting every node and inserting every letter, never above matching every letter, and the gap
    scan adds at most the extension cost of the whole query to that, a mismatch at most its penalty below it (the
    profile holds -mismatch itself). The floor stays above half the sentinel, below which a score counts as
    unreached."""
    if not _scoring_fits_16(scoring):
        return False
    var low = -Int(scoring.gap(n)) - Int(scoring.gap(m)) - Int(scoring.mismatch)
    var high = Int(scoring.match_score) * m + Int(max(scoring.extend1, scoring.extend2)) * (m + 1)
    return low > Int(_neg[.int16]()) // 2 + 500 and high < 30000


def _rebased_span_fits(scoring: Scoring, span: Int) -> Bool:
    """Whether a banded row of `span` cells kept relative to a base of its own fits 16-bit lanes under
    `scoring` with loop-invariant `e_index` (`<= max_e * V`)."""
    if not _scoring_fits_16(scoring):
        return False
    var spread = Int(scoring.gap(span)) + Int(scoring.mismatch) + Int(scoring.match_score)
    return span <= REBASED_SPAN and spread + 2 * REBASE < Int(-_neg[.int16]()) - 1000


def _rebased_fits(scoring: Scoring, reach: Int) -> Bool:
    """Whether a banded row of `2 reach + 1` cells fits 16-bit lanes under `scoring`."""
    return _rebased_span_fits(scoring, 2 * reach + 1)


struct Scoring(ImplicitlyCopyable):
    """abPOA's scoring: `match`, `mismatch`, and gaps of `k` letters at the less of `open1 + extend1 k` and
    `open2 + extend2 k` (convex), `open1 + extend1 k` when `open2` is 0 (affine), `extend1 k` when `open1` is 0
    (linear)."""

    var match_score: Int32
    var mismatch: Int32
    var open1: Int32
    var extend1: Int32
    var open2: Int32
    var extend2: Int32

    def __init__(
        out self,
        match_score: Int = 2,
        mismatch: Int = 4,
        open1: Int = 4,
        extend1: Int = 2,
        open2: Int = 24,
        extend2: Int = 1,
    ):
        self.match_score = Int32(match_score)
        self.mismatch = Int32(mismatch)
        self.open1 = Int32(open1)
        self.extend1 = Int32(extend1)
        self.open2 = Int32(open2)
        self.extend2 = Int32(extend2)

    def convex(self) -> Bool:
        return self.open1 > 0 and self.open2 > 0

    def gap(self, k: Int) -> Int32:
        """What a gap of `k` letters costs."""
        if k == 0:
            return 0
        var first = self.open1 + self.extend1 * Int32(k)
        return min(first, self.open2 + self.extend2 * Int32(k)) if self.convex() else first


struct GraphAlignment(Movable):
    """For each query letter, the node it is aligned to (-1: inserted, or outside a local alignment), the
    alignment's score, the DP cells computed and the most bytes the DP held at once."""

    var nodes: List[Int]
    var score: Int
    var cells: Int
    var peak_bytes: Int

    def __init__(out self, var nodes: List[Int], score: Int, cells: Int, peak_bytes: Int):
        self.nodes = nodes^
        self.score = score
        self.cells = cells
        self.peak_bytes = peak_bytes


def align_to_graph(
    graph: Graph,
    topology: Topology,
    query: Span[UInt8, _],
    scoring: Scoring,
    mode: Int = GLOBAL,
    band_b: Int = 10,
    band_f: Float64 = 0.01,
) raises -> GraphAlignment:
    """The best alignment of `query` to `graph` under `scoring` in `mode`, inside abPOA's adaptive band
    (`band_b` < 0: no band; a band the global end falls outside of is doubled and tried again). Of equal
    alignments, the one taking the diagonal first in the traceback, so gaps come first, then of equal gaps
    KSW2's order (a deletion of the first gap piece, an insertion of it, a deletion of the second, an
    insertion of it), as minimap2 and karan's `Ties.KSW2` choose; and of equal predecessors the one whose edge
    most sequences took."""
    var row_of = List[Int](length=len(graph), fill=-1)
    return align_between(graph, topology, topology.order, SOURCE, SINK, query, scoring, row_of, mode, band_b, band_f)


struct _RowScan[dt: DType, V: Int, convex: Bool, local: Bool, stopping: Bool]:
    """A row's cells finished a vector at a time, left to right (`_step[True]`, then `_step[False]`): the insertions
    along the row, the move each cell takes, and the row's best cell and, for an alignment that may stop early, its
    reach. Specialized at compile time on `convex`, `local`, and `stopping`."""

    comptime S = Scalar[Self.dt]
    comptime Vec = SIMD[Self.dt, Self.V]
    comptime NEG = _neg[Self.dt]()

    var e1: Self.S
    var e2: Self.S
    var gap1: Self.S
    var gap2: Self.S
    var opened1: Self.S
    """A gap's opening alone (`gap1` less its first letter's extension)."""
    var opened2: Self.S
    var per_letter: Self.S
    var e1_step: Self.S
    var e2_step: Self.S
    var lane_iota: Self.Vec
    var lane_letters: Self.Vec
    var ends: Self.Vec
    """The row's cell count: the last vector's lanes past it do not count."""
    var cell: Self.Vec
    """Loop-invariant lane offsets times each extension (carry shifts by `-e * V` between vectors)."""
    var e_index1: Self.Vec
    var e_index2: Self.Vec
    var letters_on: Self.Vec
    var carry1: Self.Vec
    var carry2: Self.Vec
    var best: Self.Vec
    var reach: Self.Vec

    def __init__(out self, scoring: Scoring):
        var lane = iota[Self.dt, Self.V]()
        self.e1 = Self.S(Int(scoring.extend1))
        self.e2 = Self.S(Int(scoring.extend2))
        self.gap1 = Self.S(Int(scoring.open1 + scoring.extend1))
        self.gap2 = Self.S(Int(scoring.open2 + scoring.extend2))
        self.opened1 = Self.S(Int(scoring.open1))
        self.opened2 = Self.S(Int(scoring.open2))
        self.per_letter = Self.S(Int(scoring.match_score))
        self.e1_step = Self.S(Int(scoring.extend1) * Self.V)
        self.e2_step = Self.S(Int(scoring.extend2) * Self.V)
        self.lane_iota = lane
        self.lane_letters = Self.Vec(self.per_letter) * lane
        self.ends = Self.Vec(0)
        self.cell = lane
        self.e_index1 = Self.Vec(self.e1) * lane
        self.e_index2 = Self.Vec(self.e2) * lane
        self.letters_on = self.lane_letters
        self.carry1 = Self.Vec(Self.NEG)
        self.carry2 = Self.Vec(Self.NEG)
        self.best = Self.Vec(Self.NEG)
        self.reach = Self.Vec(Self.NEG)

    @inline(.always)
    def begin(mut self, span: Int):
        """Before a row of `span` cells."""
        self.ends = Self.Vec(Self.S(span))
        self.cell = self.lane_iota
        comptime if Self.convex:
            self.carry2 = Self.Vec(Self.NEG)
        comptime if Self.stopping:
            self.letters_on = self.lane_letters
            self.reach = Self.Vec(Self.NEG)
        self.carry1 = Self.Vec(Self.NEG)
        self.best = Self.Vec(Self.NEG)

    @inline(.always)
    def _step[
        first: Bool, record_trace: Bool = True
    ](mut self, here: Self.Vec, packed: Self.Vec) -> Tuple[Self.Vec, Self.Vec]:
        comptime NEG = Self.NEG
        var one = Self.Vec(1)
        var nothing = Self.Vec(0)
        var reach1 = max(_prefix_max(here + self.e_index1), self.carry1)
        var inserted1 = _floor(reach1 - self.opened1 - self.e_index1)
        comptime if first:
            inserted1[0] = NEG
        self.carry1 = _floor(_last(reach1) - self.e1_step)
        var value = here
        var source = nothing
        var ext_bits = nothing
        comptime if record_trace:
            var extends1 = (inserted1 - self.e1).gt(here - self.gap1).select(one, nothing)
            source = packed & Self.Vec(Self.S(7))
            var take1 = inserted1.gt(value) | (inserted1.eq(value) & source.eq(Self.Vec(Self.S(_DELETION2))))
            value = take1.select(inserted1, value)
            source = take1.select(Self.Vec(Self.S(_INSERTION1)), source)
            ext_bits = extends1 << 5
        else:
            value = max(value, inserted1)
        comptime if Self.convex:
            var shifted2 = here + self.e_index2
            var prev_carry2 = self.carry2
            if not shifted2.gt(prev_carry2).reduce_or():
                # Carry dominates every lane in this chunk: reach2 == prev_carry2, skip _prefix_max.
                var inserted2 = _floor(prev_carry2 - self.opened2 - self.e_index2)
                comptime if first:
                    inserted2[0] = NEG
                self.carry2 = _floor(_last(prev_carry2) - self.e2_step)
                comptime if record_trace:
                    var extends2 = (inserted2 - self.e2).gt(here - self.gap2).select(one, nothing)
                    var take2 = inserted2.gt(value)
                    value = take2.select(inserted2, value)
                    source = take2.select(Self.Vec(Self.S(_INSERTION2)), source)
                    ext_bits = ext_bits | (extends2 << 6)
                else:
                    value = max(value, inserted2)
            else:
                var prev_lane2 = _up[1](shifted2, prev_carry2)
                var need2 = (prev_lane2.gt(shifted2) | here.lt(Self.Vec(NEG + self.opened2))).reduce_or()
                if not need2:
                    # Shifted scores are non-decreasing above carry and no lane clamps at NEG:
                    # reach2 == shifted2, so inserted2 <= here <= value and extends2 == 0 everywhere.
                    self.carry2 = _floor(_last(shifted2) - self.e2_step)
                else:
                    var reach2 = max(_prefix_max(shifted2), prev_carry2)
                    var inserted2 = _floor(reach2 - self.opened2 - self.e_index2)
                    comptime if first:
                        inserted2[0] = NEG
                    self.carry2 = _floor(_last(reach2) - self.e2_step)
                    comptime if record_trace:
                        var extends2 = (inserted2 - self.e2).gt(here - self.gap2).select(one, nothing)
                        var take2 = inserted2.gt(value)
                        value = take2.select(inserted2, value)
                        source = take2.select(Self.Vec(Self.S(_INSERTION2)), source)
                        ext_bits = ext_bits | (extends2 << 6)
                    else:
                        value = max(value, inserted2)
        comptime if Self.local:
            comptime if record_trace:
                var below = value.lt(Self.Vec(0))
                value = below.select(Self.Vec(0), value)
                source = below.select(Self.Vec(Self.S(_START)), source)
            else:
                value = max(value, Self.Vec(0))
        var byte = nothing
        comptime if record_trace:
            byte = source | (packed & Self.Vec(Self.S(~7))) | ext_bits
        var inside = self.cell.lt(self.ends)
        self.best = max(self.best, inside.select(value, Self.Vec(NEG)))
        comptime if Self.stopping:
            var reachable = inside & value.gt(Self.Vec(NEG))
            var shifted = max(value, Self.Vec(NEG) + self.letters_on) - self.letters_on
            self.reach = max(self.reach, reachable.select(shifted, Self.Vec(NEG)))
            self.letters_on += self.per_letter * Self.S(Self.V)
        self.cell += Self.S(Self.V)
        return (value, byte)


struct Workspace(Movable):
    """What an alignment needs beside the graph, kept from one alignment to the next so that a run of them
    allocates once: per-row bands and traceback offsets, the live score rows, the traceback itself."""

    var profile: List[UInt8]
    var lo: List[Int32]
    var hi: List[Int32]
    var trace_at: List[Int]
    var choice_at: List[Int]
    var left_best: List[Int32]
    var right_best: List[Int32]
    var trace: List[UInt8]
    var choices8: List[UInt8]
    var choices16: List[UInt16]
    var arena: List[UInt8]
    var slot_off: List[Int]
    var slot_cap: List[Int]
    var arena_used: Int
    var slot_of: List[Int32]
    var waiting: List[Int32]
    var free: List[Int]
    var free_buckets: List[List[Int]]
    var free_mask: UInt64
    var aux: List[UInt8]
    var pred_rows: List[Int]
    var pred_at: List[Int]
    var preds: List[Int]
    var keys: List[UInt64]
    var base_of: List[Int32]
    """Per row, the score its stored scores are relative to (16-bit lanes; 0 in 32-bit ones)."""
    var reach_of: List[Int]
    """Per row (PREFIX), the most any cell after it can score through it (absolute)."""
    var shifted: List[UInt8]
    """A predecessor row's scores moved to this row's base, when the two differ."""
    var open: List[Int]
    """Active rows for `PREFIX` early-stopping."""
    var record_choices: Bool
    """False during Pass 1 of checkpointed traceback so `choices8`/`choices16` do not grow."""
    var last_row: Int
    """Last row processed by `_align_rows`."""
    var cp_bytes: List[UInt8]
    var cp_meta_off: List[Int]
    var cp_row: List[Int32]
    var cp_wait: List[Int32]
    var cp_byte_off: List[Int]
    var cp_byte_len: List[Int]
    var live: Int
    """The bytes the arena currently holds (live score rows: H, then the two deletion states, each over its band)."""

    def __init__(out self):
        self.profile = List[UInt8]()
        self.lo = List[Int32]()
        self.hi = List[Int32]()
        self.trace_at = List[Int]()
        self.choice_at = List[Int]()
        self.left_best = List[Int32]()
        self.right_best = List[Int32]()
        self.trace = List[UInt8]()
        self.choices8 = List[UInt8]()
        self.choices16 = List[UInt16]()
        self.arena = List[UInt8]()
        self.slot_off = List[Int]()
        self.slot_cap = List[Int]()
        self.arena_used = 0
        self.slot_of = List[Int32]()
        self.waiting = List[Int32]()
        self.free = List[Int]()
        self.free_buckets = List[List[Int]](length=32, fill=List[Int]())
        self.free_mask = 0
        self.aux = List[UInt8]()
        self.pred_rows = List[Int]()
        self.pred_at = List[Int]()
        self.preds = List[Int]()
        self.keys = List[UInt64]()
        self.base_of = List[Int32]()
        self.reach_of = List[Int]()
        self.shifted = List[UInt8]()
        self.open = List[Int]()
        self.record_choices = True
        self.last_row = 0
        self.cp_bytes = List[UInt8]()
        self.cp_meta_off = List[Int]()
        self.cp_row = List[Int32]()
        self.cp_wait = List[Int32]()
        self.cp_byte_off = List[Int]()
        self.cp_byte_len = List[Int]()
        self.live = 0

    def trim(mut self, max_bytes: Int = 6 * 1024 * 1024):
        """Releases oversized workspace buffers when aggregate capacity exceeds `max_bytes`."""
        var total = (
            self.arena.capacity()
            + self.trace.capacity()
            + self.choices8.capacity()
            + self.choices16.capacity() * 2
            + self.aux.capacity()
            + self.shifted.capacity()
            + self.profile.capacity()
            + self.cp_bytes.capacity()
        )
        if total <= max_bytes:
            return
        var per_buf = max_bytes // 3
        if self.arena.capacity() > per_buf:
            self.arena = List[UInt8]()
            self.slot_off = List[Int]()
            self.slot_cap = List[Int]()
            self.free = List[Int]()
            self.free_buckets = List[List[Int]](length=32, fill=List[Int]())
            self.free_mask = 0
            self.arena_used = 0
            self.live = 0
        if self.trace.capacity() > per_buf:
            self.trace = List[UInt8]()
        if self.choices8.capacity() > per_buf:
            self.choices8 = List[UInt8]()
        if self.choices16.capacity() * 2 > per_buf:
            self.choices16 = List[UInt16]()
        if self.aux.capacity() > per_buf // 2:
            self.aux = List[UInt8]()
        if self.shifted.capacity() > per_buf // 2:
            self.shifted = List[UInt8]()
        if self.profile.capacity() > per_buf // 2:
            self.profile = List[UInt8]()
        if len(self.cp_bytes) > 0 or self.cp_bytes.capacity() > per_buf // 2:
            self.cp_bytes = List[UInt8]()
            self.cp_meta_off = List[Int]()
            self.cp_row = List[Int32]()
            self.cp_wait = List[Int32]()
            self.cp_byte_off = List[Int]()
            self.cp_byte_len = List[Int]()

    @inline(.always)
    def _row_ptr[dt: DType](mut self, slot: Int) -> MutPointer[Scalar[dt], MutUntrackedOrigin]:
        return (
            self.arena.unsafe_ptr()
            .unsafe_offset(self.slot_off[slot])
            .unsafe_bitcast[Scalar[dt]]()
            .unsafe_origin_cast[MutUntrackedOrigin]()
        )

    def align(
        mut self,
        graph: Graph,
        topology: Topology,
        nodes: List[Int],
        left: Int,
        right: Int,
        query: Span[UInt8, _],
        scoring: Scoring,
        mut row_of: List[Int],
        mode: Int = GLOBAL,
        band_b: Int = 10,
        band_f: Float64 = 0.01,
        band_max: Int = -1,
        retry: Bool = True,
        trace_limit: Int = 16 * 1024 * 1024,
    ) raises -> GraphAlignment:
        """`align_to_graph` over `nodes` alone (in topological order): those strictly between node `left` and node
        `right` (`SOURCE` and `SINK` for the graph's ends), the alignment leaving `left` and, globally, reaching
        `right`. The band reaches `b + f m` letters either side, at most `band_max` (none when negative). `row_of`
        is scratch, as long as the graph, every entry -1, and left so. In 16-bit lanes (twice
        as many a vector) when every score the alignment can reach fits them (on shasta2's local assemblies the
        same alignments as 32-bit lanes and 2% faster, narrow rows too)."""
        var m = len(query)
        var banded = band_b >= 0 and _banded(mode)
        var b_cur = band_b
        var f_cur = band_f
        var max_cur = band_max
        var reach = _reach(b_cur, f_cur, max_cur, m) if banded else m + 1
        if banded and mode == GLOBAL:
            var n_nodes = len(nodes)
            while reach < m + 1 and reach + n_nodes < m:
                b_cur = 2 * b_cur + 10
                f_cur = 2.0 * f_cur
                max_cur = -1
                reach = _reach(b_cur, f_cur, max_cur, m)
        reach = min(reach, m + 1)
        comptime V16 = simd_width_of[DType.int16]()
        var found: GraphAlignment
        var fits_16 = _fits_16_bits(scoring, m, len(nodes))
        if fits_16 or (banded and _rebased_span_fits(scoring, min(m + 1, 2 * reach + 1) + V16)):
            found = self._align[.int16](
                graph,
                topology,
                nodes,
                left,
                right,
                query,
                scoring,
                row_of,
                mode,
                b_cur,
                f_cur,
                max_cur,
                banded and not fits_16,
                trace_limit,
            )
            if found.cells < 0:
                found = self._align[.int32](
                    graph,
                    topology,
                    nodes,
                    left,
                    right,
                    query,
                    scoring,
                    row_of,
                    mode,
                    b_cur,
                    f_cur,
                    max_cur,
                    False,
                    trace_limit,
                )
        else:
            found = self._align[.int32](
                graph,
                topology,
                nodes,
                left,
                right,
                query,
                scoring,
                row_of,
                mode,
                b_cur,
                f_cur,
                max_cur,
                False,
                trace_limit,
            )
        # A read anchored at one end always reaches an end, so a band that lost its path is not retried as a global
        # one is: under a third of matching every letter (abPOA's poor score), the band doubled and uncapped once
        # (`retry`; a read poor in itself is not widened again and again), the better kept. Its diagonal follows the
        # graph's heaviest remaining path, which the read's own may leave by more than the band: on simulated local
        # assemblies at 10% errors a right side's reads, aligned so, made its consensus 18 letters long and the two
        # sides were not joined.
        if retry and banded and (mode == PREFIX or mode == SUFFIX) and reach <= m:
            if found.score < Int(scoring.match_score) * m // 3:
                var wider = self.align(
                    graph,
                    topology,
                    nodes,
                    left,
                    right,
                    query,
                    scoring,
                    row_of,
                    mode,
                    2 * b_cur + 10,
                    2 * f_cur,
                    retry=False,
                )
                if wider.score > found.score:
                    return wider^
        return found^

    def _align[
        dt: DType
    ](
        mut self,
        graph: Graph,
        topology: Topology,
        nodes: List[Int],
        left: Int,
        right: Int,
        query: Span[UInt8, _],
        scoring: Scoring,
        mut row_of: List[Int],
        mode: Int = GLOBAL,
        band_b: Int = 10,
        band_f: Float64 = 0.01,
        band_max: Int = -1,
        rebase: Bool = False,
        trace_limit: Int = 16 * 1024 * 1024,
    ) raises -> GraphAlignment:
        """`align_to_graph` over `nodes` alone (in topological order): those strictly between node `left` and node
        `right` (`SOURCE` and `SINK` for the graph's ends), the alignment leaving `left` and, globally, reaching
        `right`. `row_of` is scratch, as long as the graph, every entry -1, and left so. With `rebase` (16-bit lanes,
        banded) each row's scores are kept relative to a base of the row's (`base_of`), moved by the row's best
        when that passes `REBASE`: the same moves as absolute scores, as no cell an alignment can take is near the
        lanes' floor; a row wider than `REBASED_SPAN` gives up (`cells` -1) for 32-bit lanes."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime Vec = SIMD[dt, V]
        comptime NEG = _neg[dt]()
        comptime BYTES = size_of[S]()
        var n = len(nodes)
        var nodes_p = nodes.unsafe_ptr()
        var row_of_p = row_of.unsafe_ptr()
        for r in range(n):
            row_of_p[unsafe_offset=nodes_p[unsafe_offset=r]] = r + 1
        var m = len(query)
        var width = m + 1
        var banded = band_b >= 0 and _banded(mode)
        var w = _reach(band_b, band_f, band_max, m) if banded else width
        var local = mode == LOCAL
        var free_start = mode == SUFFIX

        self._reset[dt](n, query, scoring)
        var profile = self.profile.unsafe_ptr().unsafe_bitcast[S]().unsafe_origin_cast[MutUntrackedOrigin]()

        # Row 0 is the left end before every source; row r is node order[r - 1].
        var base_remaining = topology.remaining[right] + 1 if right >= 0 else 0
        self._link_rows(graph, nodes, left, row_of)
        var direct = self._init_start_row[dt](graph, left, right, m, w, n, banded, free_start, local, scoring)
        # A read free at its end may end before any node, its every letter left free: when there is none to align
        # to, and, anchored at the left alone, when that end reaches the right one directly (it then scored below 0).
        var empty_free = (n == 0 and (mode == PREFIX or mode == EXTENSION)) or (direct and mode == PREFIX)
        var end = _End(0 if (local or empty_free) else Int(NEG), local or empty_free)
        var start_floor = Int(NEG) + 500 if (rebase and dt == .int16) else Int(NEG) // 2
        if mode == PREFIX and Int(self.hi[0]) == m:
            var start_row = self._row_ptr[dt](Int(self.slot_of[0]))
            end.offer(Int(start_row[unsafe_offset=V + m]), 0, 0, m, Int(NEG), start_floor)
        var cells = Int(self.hi[0]) + 1
        var rebasing = rebase and dt == .int16
        var stopping = mode == PREFIX
        var convex = scoring.convex()
        var full_graph = left == SOURCE and right == SINK and n == len(graph)
        self.open.clear()
        if stopping:
            self._init_stopping[dt](m, scoring.match_score)
        var est_span = min(width, max(2 * w + 1, abs(n - m) + 2 * w + 1)) if banded else width
        var block_rows = 0
        var use_cp = False
        if trace_limit > 0 and n > 1 and est_span > 0 and n * est_span > trace_limit:
            block_rows = max(1, (trace_limit // 2) // est_span)
            if block_rows < n:
                use_cp = True
                self.cp_bytes.clear()
                self.cp_meta_off.clear()
                self.cp_row.clear()
                self.cp_wait.clear()
                self.cp_byte_off.clear()
                self.cp_byte_len.clear()
                self.record_choices = False
                self.trace.clear()
        var ok = self._dispatch_rows[dt](
            graph,
            topology,
            nodes,
            right,
            row_of,
            profile,
            width,
            m,
            w,
            banded,
            mode,
            free_start,
            local,
            stopping,
            convex,
            base_remaining,
            rebasing,
            full_graph,
            scoring,
            cells,
            end,
            1,
            n,
            use_cp,
            block_rows,
            False,
        )
        if use_cp:
            self.cp_meta_off.append(len(self.cp_row))
            self.record_choices = True
        if not ok:
            Self._clear_row_of(nodes, row_of)
            return GraphAlignment(List[Int](), 0, -1, 0)
        var peak = (
            self.arena_used
            + self.trace.capacity()
            + self.choices8.capacity()
            + 2 * self.choices16.capacity()
            + self.aux.capacity()
        )

        if mode == GLOBAL or mode == SUFFIX:
            if direct and self.slot_of[0] >= 0 and Int(self.hi[0]) == m:
                var start_row = self._row_ptr[dt](Int(self.slot_of[0]))
                end.offer(Int(start_row[unsafe_offset=V + m]), 0, 0, m, Int(NEG), start_floor)
            # Scores near the sentinel are cells nothing reaches.
            if not end.reached:
                Self._clear_row_of(nodes, row_of)
                if banded and w < width:
                    # Wider, and uncapped: the band missed the end.
                    return self.align(
                        graph,
                        topology,
                        nodes,
                        left,
                        right,
                        query,
                        scoring,
                        row_of,
                        mode,
                        2 * band_b + 10,
                        2 * band_f,
                        retry=False,
                    )
                raise Error("no alignment reaches the graph's end")

        var aligned: List[Int]
        if use_cp and end.row > 0 and end.col > 0:
            aligned = self._traceback_checkpointed[dt](
                graph,
                topology,
                nodes,
                right,
                row_of,
                profile,
                width,
                m,
                w,
                banded,
                mode,
                free_start,
                local,
                stopping,
                convex,
                base_remaining,
                rebasing,
                full_graph,
                scoring,
                end.row,
                end.col,
                block_rows,
                self.last_row,
            )
        else:
            aligned = self._traceback(nodes, m, end.row, end.col, scoring)
        Self._clear_row_of(nodes, row_of)
        return GraphAlignment(aligned^, end.score, cells, peak)

    def _init_start_row[
        dt: DType
    ](
        mut self,
        graph: Graph,
        left: Int,
        right: Int,
        m: Int,
        w: Int,
        n: Int,
        banded: Bool,
        free_start: Bool,
        local: Bool,
        scoring: Scoring,
    ) -> Bool:
        """Initializes row 0 (virtual source before every first node); returns whether `left` feeds `right` directly."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime NEG = _neg[dt]()
        comptime BYTES = size_of[S]()
        var hi0 = min(m, w) if banded and not free_start else m
        self.hi[0] = Int32(hi0)
        var direct = n == 0
        if left >= 0 and right >= 0:
            direct = direct or graph.edge(left, right) >= 0
        if direct:
            self.waiting[0] += 1
        var first_stride = hi0 + 1 + 2 * V
        var first_slot = self._claim(0, BYTES * 3 * first_stride)
        var first_row = self._row_ptr[dt](first_slot)
        _fill[dt](first_row, V)
        _fill[dt](first_row.unsafe_offset(V + hi0 + 1), 3 * first_stride - (V + hi0 + 1))
        var h0 = first_row.unsafe_offset(V)
        if local or free_start:
            for j in range(hi0 + 1):
                h0[unsafe_offset=j] = S(0)
        else:
            h0[unsafe_offset=0] = S(0)
            if scoring.convex():
                var g1 = scoring.open1
                var e1 = scoring.extend1
                var g2 = scoring.open2
                var e2 = scoring.extend2
                for j in range(1, hi0 + 1):
                    g1 += e1
                    g2 += e2
                    var g = g1 if g1 < g2 else g2
                    h0[unsafe_offset=j] = max(S(-Int(g)), NEG)
            else:
                var g1 = scoring.open1
                var e1 = scoring.extend1
                for j in range(1, hi0 + 1):
                    g1 += e1
                    h0[unsafe_offset=j] = max(S(-Int(g1)), NEG)
        self.trace.resize(hi0 + 1, _SOURCE)
        return direct

    @inline(.always)
    def _init_stopping[dt: DType](mut self, m: Int, match_score: Int32):
        """Initializes row 0's upper bound and active frontier for `PREFIX` early stopping."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime NEG = _neg[dt]()
        var first_row = self._row_ptr[dt](Int(self.slot_of[0]))
        var top = Int(NEG)
        for j in range(Int(self.hi[0]) + 1):
            top = max(top, Int(first_row[unsafe_offset=V + j]) + Int(match_score) * (m - j))
        self.reach_of[0] = top
        if self.waiting[0] > 0:
            self.open.append(0)

    @inline(.always)
    def _save_checkpoint[dt: DType](mut self, r_start: Int):
        comptime V = simd_width_of[dt]()
        comptime BYTES = size_of[Scalar[dt]]()
        self.cp_meta_off.append(len(self.cp_row))
        for u in range(r_start):
            var slot = Int(self.slot_of[u])
            if slot >= 0 and self.waiting[u] > 0:
                var span = Int(self.hi[u]) - Int(self.lo[u]) + 1
                var nbytes = BYTES * 3 * (span + 2 * V)
                var boff = len(self.cp_bytes)
                self.cp_bytes.resize(unsafe_uninit_length=boff + nbytes)
                unsafe_memcpy(
                    dest=self.cp_bytes.unsafe_ptr().unsafe_offset(boff),
                    src=self.arena.unsafe_ptr().unsafe_offset(self.slot_off[slot]),
                    count=nbytes,
                )
                self.cp_row.append(Int32(u))
                self.cp_wait.append(self.waiting[u])
                self.cp_byte_off.append(boff)
                self.cp_byte_len.append(nbytes)

    def _restore_checkpoint[dt: DType](mut self, b: Int, r_start: Int):
        self.arena_used = 0
        self.slot_off.clear()
        self.slot_cap.clear()
        self.free.clear()
        self.free_mask = 0
        for b in range(32):
            self.free_buckets[b].clear()
        self.live = 0
        for u in range(r_start):
            self.slot_of[u] = -1
        var m_start = self.cp_meta_off[b]
        var m_end = self.cp_meta_off[b + 1]
        for k in range(m_start, m_end):
            var u = Int(self.cp_row[k])
            var w = self.cp_wait[k]
            var boff = self.cp_byte_off[k]
            var nbytes = self.cp_byte_len[k]
            var slot = self._claim(u, nbytes)
            unsafe_memcpy(
                dest=self.arena.unsafe_ptr().unsafe_offset(self.slot_off[slot]),
                src=self.cp_bytes.unsafe_ptr().unsafe_offset(boff),
                count=nbytes,
            )
            self.waiting[u] = w

    def _dispatch_rows[
        dt: DType
    ](
        mut self,
        graph: Graph,
        topology: Topology,
        nodes: List[Int],
        right: Int,
        row_of: List[Int],
        profile: ImmPointer[Scalar[dt], _],
        width: Int,
        m: Int,
        w: Int,
        banded: Bool,
        mode: Int,
        free_start: Bool,
        local: Bool,
        stopping: Bool,
        convex: Bool,
        base_remaining: Int,
        rebasing: Bool,
        full_graph: Bool,
        scoring: Scoring,
        mut cells: Int,
        mut end: _End,
        r_first: Int,
        r_last: Int,
        discard_trace: Bool,
        cp_block_rows: Int,
        replay: Bool,
    ) -> Bool:
        if discard_trace:
            return self._dispatch_rows_mode[dt, False](
                graph,
                topology,
                nodes,
                right,
                row_of,
                profile,
                width,
                m,
                w,
                banded,
                mode,
                free_start,
                local,
                stopping,
                convex,
                base_remaining,
                rebasing,
                full_graph,
                scoring,
                cells,
                end,
                r_first,
                r_last,
                cp_block_rows,
                replay,
            )
        return self._dispatch_rows_mode[dt, True](
            graph,
            topology,
            nodes,
            right,
            row_of,
            profile,
            width,
            m,
            w,
            banded,
            mode,
            free_start,
            local,
            stopping,
            convex,
            base_remaining,
            rebasing,
            full_graph,
            scoring,
            cells,
            end,
            r_first,
            r_last,
            cp_block_rows,
            replay,
        )

    def _dispatch_rows_mode[
        dt: DType, record_trace: Bool
    ](
        mut self,
        graph: Graph,
        topology: Topology,
        nodes: List[Int],
        right: Int,
        row_of: List[Int],
        profile: ImmPointer[Scalar[dt], _],
        width: Int,
        m: Int,
        w: Int,
        banded: Bool,
        mode: Int,
        free_start: Bool,
        local: Bool,
        stopping: Bool,
        convex: Bool,
        base_remaining: Int,
        rebasing: Bool,
        full_graph: Bool,
        scoring: Scoring,
        mut cells: Int,
        mut end: _End,
        r_first: Int,
        r_last: Int,
        cp_block_rows: Int,
        replay: Bool,
    ) -> Bool:
        if local:
            if convex:
                return self._align_rows[dt, True, True, False, record_trace](
                    graph,
                    topology,
                    nodes,
                    right,
                    row_of,
                    profile,
                    width,
                    m,
                    w,
                    banded,
                    mode,
                    free_start,
                    base_remaining,
                    rebasing,
                    full_graph,
                    scoring,
                    cells,
                    end,
                    r_first,
                    r_last,
                    cp_block_rows,
                    replay,
                )
            return self._align_rows[dt, False, True, False, record_trace](
                graph,
                topology,
                nodes,
                right,
                row_of,
                profile,
                width,
                m,
                w,
                banded,
                mode,
                free_start,
                base_remaining,
                rebasing,
                full_graph,
                scoring,
                cells,
                end,
                r_first,
                r_last,
                cp_block_rows,
                replay,
            )
        elif stopping:
            if convex:
                return self._align_rows[dt, True, False, True, record_trace](
                    graph,
                    topology,
                    nodes,
                    right,
                    row_of,
                    profile,
                    width,
                    m,
                    w,
                    banded,
                    mode,
                    free_start,
                    base_remaining,
                    rebasing,
                    full_graph,
                    scoring,
                    cells,
                    end,
                    r_first,
                    r_last,
                    cp_block_rows,
                    replay,
                )
            return self._align_rows[dt, False, False, True, record_trace](
                graph,
                topology,
                nodes,
                right,
                row_of,
                profile,
                width,
                m,
                w,
                banded,
                mode,
                free_start,
                base_remaining,
                rebasing,
                full_graph,
                scoring,
                cells,
                end,
                r_first,
                r_last,
                cp_block_rows,
                replay,
            )
        elif convex:
            return self._align_rows[dt, True, False, False, record_trace](
                graph,
                topology,
                nodes,
                right,
                row_of,
                profile,
                width,
                m,
                w,
                banded,
                mode,
                free_start,
                base_remaining,
                rebasing,
                full_graph,
                scoring,
                cells,
                end,
                r_first,
                r_last,
                cp_block_rows,
                replay,
            )
        return self._align_rows[dt, False, False, False, record_trace](
            graph,
            topology,
            nodes,
            right,
            row_of,
            profile,
            width,
            m,
            w,
            banded,
            mode,
            free_start,
            base_remaining,
            rebasing,
            full_graph,
            scoring,
            cells,
            end,
            r_first,
            r_last,
            cp_block_rows,
            replay,
        )

    def _traceback_checkpointed[
        dt: DType
    ](
        mut self,
        graph: Graph,
        topology: Topology,
        nodes: List[Int],
        right: Int,
        row_of: List[Int],
        profile: ImmPointer[Scalar[dt], _],
        width: Int,
        m: Int,
        w: Int,
        banded: Bool,
        mode: Int,
        free_start: Bool,
        local: Bool,
        stopping: Bool,
        convex: Bool,
        base_remaining: Int,
        rebasing: Bool,
        full_graph: Bool,
        scoring: Scoring,
        best_row: Int,
        best_col: Int,
        block_rows: Int,
        last_row: Int,
    ) -> List[Int]:
        """Replays only traceback-visited blocks in reverse order into a bounded trace buffer."""
        var aligned = List[Int](length=m, fill=-1)
        var r = best_row
        var j = best_col
        var state = UInt8(0)
        var done = False
        while r > 0 and j > 0 and not done:
            var b = (r - 1) // block_rows
            var r_start = b * block_rows + 1
            var r_end = min(last_row, (b + 1) * block_rows)
            self._restore_checkpoint[dt](b, r_start)
            self.trace.clear()
            self.choices8.clear()
            self.choices16.clear()
            var dummy_cells = 0
            var dummy_end = _End(0, False)
            _ = self._dispatch_rows[dt](
                graph,
                topology,
                nodes,
                right,
                row_of,
                profile,
                width,
                m,
                w,
                banded,
                mode,
                free_start,
                local,
                stopping,
                convex,
                base_remaining,
                rebasing,
                full_graph,
                scoring,
                dummy_cells,
                dummy_end,
                r_start,
                r_end,
                False,
                0,
                True,
            )
            if not self._traceback_loop[True](nodes, aligned, r, j, state, r_start):
                done = True
        return aligned^

    def _align_rows[
        dt: DType, convex: Bool, local: Bool, stopping: Bool, record_trace: Bool = True
    ](
        mut self,
        graph: Graph,
        topology: Topology,
        nodes: List[Int],
        right: Int,
        row_of: List[Int],
        profile: ImmPointer[Scalar[dt], _],
        width: Int,
        m: Int,
        w: Int,
        banded: Bool,
        mode: Int,
        free_start: Bool,
        base_remaining: Int,
        rebasing: Bool,
        full_graph: Bool,
        scoring: Scoring,
        mut cells: Int,
        mut end: _End,
        r_first: Int = 1,
        r_last: Int = -1,
        cp_block_rows: Int = 0,
        replay: Bool = False,
    ) -> Bool:
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime NEG = _neg[dt]()
        comptime BYTES = size_of[S]()
        var n = len(nodes)
        var end_r = r_last if r_last >= 0 else n
        var trace_len = 0
        var trace_cap = 0
        comptime if record_trace:
            trace_len = 0 if replay else len(self.trace)
            trace_cap = self.trace.capacity()
            if trace_cap > trace_len:
                self.trace.resize(unsafe_uninit_length=trace_cap)
        var scan = _RowScan[dt, V, convex, local, stopping](scoring)
        var need_lr_always = (banded and mode != SUFFIX) or local or mode == EXTENSION
        if not replay:
            self.last_row = end_r
        var lo_p = self.lo.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var hi_p = self.hi.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var base_of_p = self.base_of.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var waiting_p = self.waiting.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var pred_at_p = self.pred_at.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var pred_rows_p = self.pred_rows.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var trace_at_p = self.trace_at.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var choice_at_p = self.choice_at.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var slot_of_p = self.slot_of.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var left_best_p = self.left_best.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var right_best_p = self.right_best.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var nodes_p = nodes.unsafe_ptr()
        var out_degree_p = graph.out_degree.unsafe_ptr()
        var bases_p = graph.bases.unsafe_ptr()
        var remaining_p = topology.remaining.unsafe_ptr()
        var trace_p = self.trace.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var arena_p = self.arena.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var slot_off_p = self.slot_off.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var slot_cap_p = self.slot_cap.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var fast_slot = -1
        var fast_off = 0
        var fast_cap = 0
        for r in range(r_first, end_r + 1):
            if cp_block_rows > 0 and (r - 1) % cp_block_rows == 0:
                self._save_checkpoint[dt](r)
            var node = nodes_p[unsafe_offset=r - 1]
            var ends_here: Bool
            var row_dead: Bool
            if full_graph:
                var deg = out_degree_p[unsafe_offset=node]
                waiting_p[unsafe_offset=r] = deg
                ends_here = deg == 0
                row_dead = ends_here
            else:
                ends_here = self._count_row_out(graph, r, node, right, row_of)
                row_dead = waiting_p[unsafe_offset=r] == 0
            var p_start = pred_at_p[unsafe_offset=r]
            var p_end = pred_at_p[unsafe_offset=r + 1]
            var single = (p_end - p_start) == 1
            var single_p = pred_rows_p[unsafe_offset=p_start]
            choice_at_p[unsafe_offset=r] = single_p
            var low: Int
            var high: Int
            var base_r: Int
            var p_lo = 0
            var p_hi = 0
            var diag = m - max(0, remaining_p[unsafe_offset=node] - base_remaining)
            if single:
                p_lo = Int(lo_p[unsafe_offset=single_p])
                p_hi = Int(hi_p[unsafe_offset=single_p])
                low = p_lo
                high = min(p_hi + 1, m)
                var reach_low = low
                var reach_high = high
                if banded:
                    match mode:
                        case == PREFIX:
                            var left_b = Int(left_best_p[unsafe_offset=single_p]) + 1
                            var right_b = Int(right_best_p[unsafe_offset=single_p]) + 1
                            low = max(low, left_b - w)
                            high = min(high, right_b + w)
                        case == SUFFIX:
                            low = max(low, diag - w)
                            high = min(high, diag + w)
                        case _:
                            var left_b = Int(left_best_p[unsafe_offset=single_p]) + 1
                            var right_b = Int(right_best_p[unsafe_offset=single_p]) + 1
                            low = max(low, min(left_b, diag) - w)
                            high = min(high, max(right_b, diag) + w)
                low = clamp(low, reach_low, reach_high)
                high = max(min(high, reach_high), low)
                base_r = Int(base_of_p[unsafe_offset=single_p])
            else:
                self.preds.clear()
                for k in range(p_start, p_end):
                    self.preds.append(pred_rows_p[unsafe_offset=k])
                var band = self._band(banded, mode, w, m, diag)
                low = band[0]
                high = band[1]
                base_r = Int(base_of_p[unsafe_offset=single_p])
                for p in self.preds:
                    base_r = max(base_r, Int(base_of_p[unsafe_offset=p]))
            lo_p[unsafe_offset=r] = Int32(low)
            hi_p[unsafe_offset=r] = Int32(high)
            var span = high - low + 1
            cells += span
            if rebasing and (
                not _rebased_span_fits(scoring, span + V)
                or (stopping and (span + V) * Int(scoring.match_score) >= 32000)
            ):
                if fast_slot >= 0:
                    self._release_slot(fast_slot)
                comptime if record_trace:
                    self.trace.resize(unsafe_uninit_length=trace_len)
                return False
            var stride = span + 2 * V
            var need_bytes = BYTES * 3 * stride
            var slot: Int
            var off: Int
            if fast_slot >= 0 and fast_cap >= need_bytes:
                slot = fast_slot
                off = fast_off
                fast_slot = -1
                slot_of_p[unsafe_offset=r] = Int32(slot)
            else:
                slot = self._claim_slow(r, need_bytes, fast_slot)
                arena_p = self.arena.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
                slot_off_p = self.slot_off.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
                slot_cap_p = self.slot_cap.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
                off = slot_off_p[unsafe_offset=slot]
            var row = arena_p.unsafe_offset(off).unsafe_bitcast[S]()
            var h = row.unsafe_offset(V)
            var d1 = row.unsafe_offset(stride + V)
            var d2 = row.unsafe_offset(2 * stride + V)
            var letters = profile.unsafe_offset(Int(encode_base(bases_p[unsafe_offset=node])) * width)
            var zero = S(clamp(-base_r, Int(NEG), 30000))
            var tbase = 0
            var bytes = trace_p
            comptime if record_trace:
                tbase = trace_len
                trace_at_p[unsafe_offset=r] = tbase - low
                var need = tbase + span + V
                if need > trace_cap:
                    var grow = trace_cap // 4 if trace_cap >= 16 * 1024 * 1024 else max(trace_cap // 2, 4096)
                    var new_cap = max(trace_cap + grow, need)
                    self.trace.resize(unsafe_uninit_length=new_cap)
                    trace_cap = new_cap
                    trace_p = self.trace.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
                bytes = trace_p.unsafe_offset(tbase)
            scan.begin(span)
            var first_vec: SIMD[dt, V]
            var p_slot = -1
            var p_off = 0
            if single:
                p_slot = Int(slot_of_p[unsafe_offset=single_p])
                p_off = slot_off_p[unsafe_offset=p_slot]
                var prow = arena_p.unsafe_offset(p_off).unsafe_bitcast[S]()
                var pstride = p_hi - p_lo + 1 + 2 * V
                var shift = low - p_lo
                first_vec = Self._single_pred_row[dt, convex, local, stopping, record_trace](
                    row, stride, low, span, prow, pstride, shift, letters, free_start, zero, scan, bytes
                )
                _fill[dt](d1.unsafe_offset(span), V)
                comptime if convex:
                    _fill[dt](d2.unsafe_offset(span), V)
            else:
                first_vec = self._multi_pred_row[dt, convex, local, stopping, record_trace](
                    r, row, stride, low, high, span, base_r, letters, free_start, zero, scan, bytes
                )
            var row_best = scan.best.reduce_max()
            _fill[dt](h.unsafe_offset(span), V)
            comptime if record_trace:
                trace_len = tbase + span
            var lb = low
            var rb = low
            if need_lr_always or (mode == PREFIX and ends_here):
                var lr = (
                    _first_last_equal_vec[dt](first_vec, span, row_best)
                    if span <= V
                    else _first_last_equal_from_first[dt](first_vec, h, span, row_best)
                )
                lb = low + lr[0]
                rb = low + lr[1]
                left_best_p[unsafe_offset=r] = Int32(lb)
                right_best_p[unsafe_offset=r] = Int32(rb)
            var reached_floor = Int(NEG) + 500 if rebasing else Int(NEG) // 2
            Self._offer_row_end[dt](mode, r, low, high, m, base_r, ends_here, row_best, lb, rb, h, end, reached_floor)
            var shift = Self._rebase_row[dt, convex](row_best, h, d1, d2, span, reached_floor) if rebasing else 0
            base_of_p[unsafe_offset=r] = Int32(base_r + shift)
            if single:
                var wp = waiting_p[unsafe_offset=single_p] - 1
                waiting_p[unsafe_offset=single_p] = wp
                if wp == 0:
                    slot_of_p[unsafe_offset=single_p] = -1
                    fast_slot = p_slot
                    fast_off = p_off
                    fast_cap = slot_cap_p[unsafe_offset=p_slot]
                    comptime if stopping:
                        _drop(self.open, single_p)
                if row_dead:
                    slot_of_p[unsafe_offset=r] = -1
                    if fast_slot < 0:
                        fast_slot = slot
                        fast_off = off
                        fast_cap = slot_cap_p[unsafe_offset=slot]
                    else:
                        self._release_slot(slot)
            else:
                var np = len(self.preds)
                var preds_p = self.preds.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
                for k in range(np):
                    var p = preds_p[unsafe_offset=k]
                    var wp = waiting_p[unsafe_offset=p] - 1
                    waiting_p[unsafe_offset=p] = wp
                    if wp == 0:
                        var ps = Int(slot_of_p[unsafe_offset=p])
                        slot_of_p[unsafe_offset=p] = -1
                        if fast_slot < 0:
                            fast_slot = ps
                            fast_off = slot_off_p[unsafe_offset=ps]
                            fast_cap = slot_cap_p[unsafe_offset=ps]
                        else:
                            self._release_slot(ps)
                        comptime if stopping:
                            _drop(self.open, p)
                if row_dead:
                    slot_of_p[unsafe_offset=r] = -1
                    if fast_slot < 0:
                        fast_slot = slot
                        fast_off = off
                        fast_cap = slot_cap_p[unsafe_offset=slot]
                    else:
                        self._release_slot(slot)
            comptime if stopping:
                if not replay:
                    var top = self._update_stopping[dt](r, low, m, base_r, scoring.match_score, scan.reach)
                    if end.reached and top <= end.score:
                        self.last_row = r
                        break
        if fast_slot >= 0:
            self._release_slot(fast_slot)
        comptime if record_trace:
            self.trace.resize(unsafe_uninit_length=trace_len)
        return True

    @inline(.always)
    def _count_row_out(mut self, graph: Graph, r: Int, node: Int, right: Int, row_of: List[Int]) -> Bool:
        var ends_here = False
        var waiting = Int32(0)
        var e = Int(graph.first_out[node])
        while e >= 0:
            var s = Int(graph.edge_to[e])
            if row_of[s] >= 0:
                waiting += 1
            ends_here = ends_here or s == right
            e = Int(graph.next_out[e])
        self.waiting[r] = waiting
        if right == SINK:
            ends_here = waiting == 0
        return ends_here

    @staticmethod
    @inline(.always)
    def _offer_row_end[
        dt: DType
    ](
        mode: Int,
        r: Int,
        low: Int,
        high: Int,
        m: Int,
        base_r: Int,
        ends_here: Bool,
        row_best: Scalar[dt],
        row_left: Int,
        row_right: Int,
        h: ImmPointer[Scalar[dt], _],
        mut end: _End,
        reached_floor: Int = 0,
    ):
        """Offers row `r`'s eligible end position(s) to `end` according to `mode`."""
        comptime NEG = _neg[dt]()
        if mode == LOCAL or mode == EXTENSION:
            end.offer(Int(row_best), base_r, r, row_left, Int(NEG), reached_floor)
        elif mode == PREFIX:
            # Every query letter used, at any node; at a sink, the letters left free.
            if high == m:
                end.offer(Int(h[unsafe_offset=m - low]), base_r, r, m, Int(NEG), reached_floor)
            if ends_here:
                end.offer(Int(row_best), base_r, r, row_right, Int(NEG), reached_floor)
        elif ends_here and high == m:
            end.offer(Int(h[unsafe_offset=m - low]), base_r, r, m, Int(NEG), reached_floor)

    @staticmethod
    @inline(.always)
    def _rebase_row[
        dt: DType, convex: Bool
    ](
        row_best: Scalar[dt],
        h: MutPointer[Scalar[dt], _],
        d1: MutPointer[Scalar[dt], _],
        d2: MutPointer[Scalar[dt], _],
        span: Int,
        reached_floor: Int = 0,
    ) -> Int:
        """Rebases `h`, `d1`, (and `d2` if `convex`) by `row_best` when it moves beyond `REBASE`."""
        comptime S = Scalar[dt]
        comptime NEG = _neg[dt]()
        var limit = reached_floor if reached_floor != 0 else Int(NEG) // 2
        if Int(row_best) >= limit and (Int(row_best) > REBASE or Int(row_best) < -REBASE):
            var shift = Int(row_best)
            _rebased[dt](h, span, S(shift))
            _rebased[dt](d1, span, S(shift))
            comptime if convex:
                _rebased[dt](d2, span, S(shift))
            return shift
        return 0

    @inline(.always)
    def _update_stopping[
        dt: DType
    ](
        mut self,
        r: Int,
        low: Int,
        m: Int,
        base_r: Int,
        match_score: Int32,
        reach: SIMD[dt, simd_width_of[dt]()],
    ) -> Int:
        """Records row `r`'s optimistic bound if still open and returns the frontier's max reach."""
        if self.waiting[r] > 0:
            self.reach_of[r] = Int(reach.reduce_max()) + Int(match_score) * (m - low) + base_r
            self.open.append(r)
        var top = -(1 << 62)
        for x in self.open:
            top = max(top, self.reach_of[x])
        return top

    @staticmethod
    @inline(.always)
    def _clear_row_of(nodes: List[Int], mut row_of: List[Int]):
        """Restores `row_of` entries for `nodes` back to -1."""
        var nodes_p = nodes.unsafe_ptr()
        var row_of_p = row_of.unsafe_ptr()
        for k in range(len(nodes)):
            row_of_p[unsafe_offset=nodes_p[unsafe_offset=k]] = -1

    @inline(.always)
    def _multi_pred_row[
        dt: DType, convex: Bool, local: Bool, stopping: Bool, record_trace: Bool = True
    ](
        mut self,
        r: Int,
        row: MutPointer[Scalar[dt], _],
        stride: Int,
        low: Int,
        high: Int,
        span: Int,
        base_r: Int,
        letters: ImmPointer[Scalar[dt], _],
        free_start: Bool,
        zero: Scalar[dt],
        mut scan: _RowScan[dt, simd_width_of[dt](), convex, local, stopping],
        bytes: MutPointer[UInt8, _],
    ) -> SIMD[dt, simd_width_of[dt]()]:
        """Merges multiple predecessors, applies free-start, runs the horizontal insertion scan, and saves choices."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        var h = row.unsafe_offset(V)
        self._merge[dt, convex, local, stopping](row, stride, low, high, base_r, letters, scan)
        var flags = self.aux.unsafe_ptr().unsafe_bitcast[S]().unsafe_origin_cast[MutUntrackedOrigin]()
        var source_of = flags.unsafe_offset(5 * (span + V))
        if free_start and low == 0 and h[unsafe_offset=0] < zero:
            h[unsafe_offset=0] = zero
            source_of[unsafe_offset=0] = (source_of[unsafe_offset=0] & S(~7)) | S(_START)
        var done0 = scan._step[True, record_trace](h.unsafe_load[width=V](0), source_of.unsafe_load[width=V](0))
        h.unsafe_store(0, done0[0])
        comptime if record_trace:
            bytes.unsafe_store(0, done0[1].cast[.uint8]())
        var at = V
        while at < span:
            var here = h.unsafe_load[width=V](at)
            var packed = source_of.unsafe_load[width=V](at)
            var done = scan._step[False, record_trace](here, packed)
            h.unsafe_store(at, done[0])
            comptime if record_trace:
                bytes.unsafe_store(at, done[1].cast[.uint8]())
            at += V
        self._keep_choices[dt](r, span)
        return done0[0]

    @staticmethod
    @inline(.always)
    def _single_pred_row[
        dt: DType, convex: Bool, local: Bool, stopping: Bool, record_trace: Bool = True
    ](
        row: MutPointer[Scalar[dt], _],
        stride: Int,
        low: Int,
        span: Int,
        prow: ImmPointer[Scalar[dt], _],
        pstride: Int,
        shift: Int,
        letters: ImmPointer[Scalar[dt], _],
        free_start: Bool,
        zero: Scalar[dt],
        mut scan: _RowScan[dt, simd_width_of[dt](), convex, local, stopping],
        bytes: MutPointer[UInt8, _],
    ) -> SIMD[dt, simd_width_of[dt]()]:
        """Fused diagonal/deletions + insertion scan for a row with one predecessor (~90% of nodes), keeping
        `here` and `packed` in SIMD registers with zero `self.aux` traffic."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime Vec = SIMD[dt, V]
        var h = row.unsafe_offset(V)
        var d1 = row.unsafe_offset(stride + V)
        var d2 = row.unsafe_offset(2 * stride + V)
        var one = Vec(1)
        var nothing = Vec(0)
        var gap1 = scan.gap1
        var gap2 = scan.gap2
        var e1 = scan.e1
        var e2 = scan.e2
        # Only h[-1] (row[V - 1]) is ever read from leading sentinels (by a successor with shift == 0).
        row[unsafe_offset=V - 1] = _neg[dt]()
        var ph = prow.unsafe_offset(V)
        var pd1 = prow.unsafe_offset(pstride + V)
        var pd2 = prow.unsafe_offset(2 * pstride + V)

        var from_h0 = ph.unsafe_load[width=V](shift)
        var open1_0 = from_h0 - gap1
        var extend1_0 = pd1.unsafe_load[width=V](shift) - e1
        var deleted1_0 = _floor(max(open1_0, extend1_0))
        var here0 = _floor(ph.unsafe_load[width=V](shift - 1) + letters.unsafe_load[width=V](low))
        var source0 = nothing
        var dflags0 = nothing
        comptime if record_trace:
            var take_d1_0 = deleted1_0.gt(here0)
            source0 = take_d1_0.select(Vec(S(_DELETION1)), Vec(0))
            here0 = take_d1_0.select(deleted1_0, here0)
            dflags0 = extend1_0.gt(open1_0).select(one, nothing) << 3
        else:
            here0 = max(here0, deleted1_0)
        d1.unsafe_store(0, deleted1_0)
        comptime if convex:
            var open2_0 = from_h0 - gap2
            var extend2_0 = pd2.unsafe_load[width=V](shift) - e2
            var deleted2_0 = _floor(max(open2_0, extend2_0))
            comptime if record_trace:
                var take_d2_0 = deleted2_0.gt(here0)
                source0 = take_d2_0.select(Vec(S(_DELETION2)), source0)
                here0 = take_d2_0.select(deleted2_0, here0)
                dflags0 = dflags0 | (extend2_0.gt(open2_0).select(one, nothing) << 4)
            else:
                here0 = max(here0, deleted2_0)
            d2.unsafe_store(0, deleted2_0)
        var packed0 = nothing
        comptime if record_trace:
            packed0 = source0 | dflags0
        if free_start and low == 0 and here0[0] < zero:
            here0[0] = zero
            comptime if record_trace:
                packed0[0] = (packed0[0] & S(~7)) | S(_START)
        var done0 = scan._step[True, record_trace](here0, packed0)
        h.unsafe_store(0, done0[0])
        comptime if record_trace:
            bytes.unsafe_store(0, done0[1].cast[.uint8]())

        var at = V
        while at < span:
            var pat = at + shift
            var from_h = ph.unsafe_load[width=V](pat)
            var open1 = from_h - gap1
            var extend1 = pd1.unsafe_load[width=V](pat) - e1
            var deleted1 = _floor(max(open1, extend1))
            var here = _floor(ph.unsafe_load[width=V](pat - 1) + letters.unsafe_load[width=V](low + at))
            var source = nothing
            var dflags = nothing
            comptime if record_trace:
                var take_d1 = deleted1.gt(here)
                source = take_d1.select(Vec(S(_DELETION1)), Vec(0))
                here = take_d1.select(deleted1, here)
                dflags = extend1.gt(open1).select(one, nothing) << 3
            else:
                here = max(here, deleted1)
            d1.unsafe_store(at, deleted1)
            comptime if convex:
                var open2 = from_h - gap2
                var extend2 = pd2.unsafe_load[width=V](pat) - e2
                var deleted2 = _floor(max(open2, extend2))
                comptime if record_trace:
                    var take_d2 = deleted2.gt(here)
                    source = take_d2.select(Vec(S(_DELETION2)), source)
                    here = take_d2.select(deleted2, here)
                    dflags = dflags | (extend2.gt(open2).select(one, nothing) << 4)
                else:
                    here = max(here, deleted2)
                d2.unsafe_store(at, deleted2)
            var packed = nothing
            comptime if record_trace:
                packed = source | dflags
            var done = scan._step[False, record_trace](here, packed)
            h.unsafe_store(at, done[0])
            comptime if record_trace:
                bytes.unsafe_store(at, done[1].cast[.uint8]())
            at += V
        return done0[0]

    @inline(.always)
    def _merge[
        dt: DType, convex: Bool, local: Bool, stopping: Bool
    ](
        mut self,
        row: MutPointer[Scalar[dt], _],
        stride: Int,
        low: Int,
        high: Int,
        base_r: Int,
        letters: ImmPointer[Scalar[dt], _],
        scan: _RowScan[dt, simd_width_of[dt](), convex, local, stopping],
    ):
        """A row of several predecessors (`preds`), before its insertions: each cell's best score by the diagonal
        (in `row`'s H) and by a deletion (its D1 and D2) over the predecessors, the earlier one kept on ties, their
        scores moved to this row's base `base_r`; in `aux`, six arrays of the row's cells: whether each deletion
        extends, the predecessor each of H, D1 and D2 came from, and the move H took with the extension flags."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime BYTES = size_of[S]()
        var span = high - low + 1
        _fill[dt](row, 3 * stride)
        var lanes = span + V  # a vector of slack: the last vector of a row runs whole
        self.aux.resize(unsafe_uninit_length=BYTES * 6 * lanes)
        var flags = self.aux.unsafe_ptr().unsafe_bitcast[S]().unsafe_origin_cast[MutUntrackedOrigin]()
        _zero[dt](flags, 5 * lanes)
        for k in range(len(self.preds)):
            var p = self.preds[k]
            var pstride = Int(self.hi[p]) - Int(self.lo[p]) + 1 + 2 * V
            var prow = self._row_ptr[dt](Int(self.slot_of[p]))
            var delta = Int(self.base_of[p]) - base_r
            if delta != 0:
                self.shifted.resize(unsafe_uninit_length=BYTES * 3 * pstride)
                var moved = self.shifted.unsafe_ptr().unsafe_bitcast[S]().unsafe_origin_cast[MutUntrackedOrigin]()
                _moved[dt](prow, moved, 3 * pstride, delta)
                prow = moved
            self._merge_pred_deletions[dt, convex, local, stopping](
                p, k, low, high, scan, prow, pstride, row, stride, flags, lanes
            )
            self._merge_pred_diagonal[dt](p, k, low, high, letters, prow, row, flags, lanes)
        Self._merge_reduce[dt](span, convex, row, stride, flags, lanes)

    def _merge_pred_deletions[
        dt: DType, convex: Bool, local: Bool, stopping: Bool
    ](
        self,
        p: Int,
        k: Int,
        low: Int,
        high: Int,
        scan: _RowScan[dt, simd_width_of[dt](), convex, local, stopping],
        prow: ImmPointer[Scalar[dt], _],
        pstride: Int,
        row: MutPointer[Scalar[dt], _],
        stride: Int,
        flags: MutPointer[Scalar[dt], _],
        lanes: Int,
    ):
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime Vec = SIMD[dt, V]
        var ph = prow.unsafe_offset(V)
        var pd1 = prow.unsafe_offset(pstride + V)
        var pd2 = prow.unsafe_offset(2 * pstride + V)
        var d1 = row.unsafe_offset(stride + V)
        var d2 = row.unsafe_offset(2 * stride + V)
        var x1 = flags
        var x2 = flags.unsafe_offset(lanes)
        var pick_d1 = flags.unsafe_offset(3 * lanes)
        var pick_d2 = flags.unsafe_offset(4 * lanes)
        var gap1 = scan.gap1
        var gap2 = scan.gap2
        var e1 = scan.e1
        var e2 = scan.e2
        var one = Vec(1)
        var nothing = Vec(0)
        var which = Vec(S(k))
        var plo = Int(self.lo[p])
        var j = max(low, plo)
        var last = min(high, Int(self.hi[p]))
        while j <= last:
            var at = j - low
            var pat = j - plo
            if j + V <= last + 1:
                var from_h = ph.unsafe_load[width=V](pat)
                var open1 = from_h - gap1
                var extend1 = pd1.unsafe_load[width=V](pat) - e1
                var cand1 = _floor(max(open1, extend1))
                var cur1 = d1.unsafe_load[width=V](at)
                var better1 = cand1.gt(cur1)
                d1.unsafe_store(at, better1.select(cand1, cur1))
                x1.unsafe_store(at, better1.select(extend1.gt(open1).select(one, nothing), x1.unsafe_load[width=V](at)))
                pick_d1.unsafe_store(at, better1.select(which, pick_d1.unsafe_load[width=V](at)))
                if convex:
                    var open2 = from_h - gap2
                    var extend2 = pd2.unsafe_load[width=V](pat) - e2
                    var cand2 = _floor(max(open2, extend2))
                    var cur2 = d2.unsafe_load[width=V](at)
                    var better2 = cand2.gt(cur2)
                    d2.unsafe_store(at, better2.select(cand2, cur2))
                    x2.unsafe_store(
                        at,
                        better2.select(extend2.gt(open2).select(one, nothing), x2.unsafe_load[width=V](at)),
                    )
                    pick_d2.unsafe_store(at, better2.select(which, pick_d2.unsafe_load[width=V](at)))
                j += V
                continue
            var from_h = ph[unsafe_offset=pat]
            var open1 = from_h - gap1
            var extend1 = pd1[unsafe_offset=pat] - e1
            var cand1 = _floor(max(open1, extend1))
            if cand1 > d1[unsafe_offset=at]:
                d1[unsafe_offset=at] = cand1
                x1[unsafe_offset=at] = S(1) if extend1 > open1 else S(0)
                pick_d1[unsafe_offset=at] = S(k)
            if convex:
                var open2 = from_h - gap2
                var extend2 = pd2[unsafe_offset=pat] - e2
                var cand2 = _floor(max(open2, extend2))
                if cand2 > d2[unsafe_offset=at]:
                    d2[unsafe_offset=at] = cand2
                    x2[unsafe_offset=at] = S(1) if extend2 > open2 else S(0)
                    pick_d2[unsafe_offset=at] = S(k)
            j += 1

    def _merge_pred_diagonal[
        dt: DType
    ](
        self,
        p: Int,
        k: Int,
        low: Int,
        high: Int,
        letters: ImmPointer[Scalar[dt], _],
        prow: ImmPointer[Scalar[dt], _],
        row: MutPointer[Scalar[dt], _],
        flags: MutPointer[Scalar[dt], _],
        lanes: Int,
    ):
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime Vec = SIMD[dt, V]
        var ph = prow.unsafe_offset(V)
        var h = row.unsafe_offset(V)
        var pick_h = flags.unsafe_offset(2 * lanes)
        var which = Vec(S(k))
        var plo = Int(self.lo[p])
        var j = max(low, plo + 1, 1)
        var last = min(high, Int(self.hi[p]) + 1)
        while j <= last:
            var at = j - low
            var pat = j - 1 - plo
            if j + V <= last + 1:
                var cand = _floor(ph.unsafe_load[width=V](pat) + letters.unsafe_load[width=V](j))
                var cur = h.unsafe_load[width=V](at)
                var better = cand.gt(cur)
                h.unsafe_store(at, better.select(cand, cur))
                pick_h.unsafe_store(at, better.select(which, pick_h.unsafe_load[width=V](at)))
                j += V
                continue
            var cand = _floor(ph[unsafe_offset=pat] + letters[unsafe_offset=j])
            if cand > h[unsafe_offset=at]:
                h[unsafe_offset=at] = cand
                pick_h[unsafe_offset=at] = S(k)
            j += 1

    @staticmethod
    def _merge_reduce[
        dt: DType
    ](
        span: Int,
        convex: Bool,
        row: MutPointer[Scalar[dt], _],
        stride: Int,
        flags: MutPointer[Scalar[dt], _],
        lanes: Int,
    ):
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime Vec = SIMD[dt, V]
        var h = row.unsafe_offset(V)
        var d1 = row.unsafe_offset(stride + V)
        var d2 = row.unsafe_offset(2 * stride + V)
        var x1 = flags
        var x2 = flags.unsafe_offset(lanes)
        var source_of = flags.unsafe_offset(5 * lanes)
        var at = 0
        while at < span:
            var value = h.unsafe_load[width=V](at)
            var source = Vec(0)
            var deleted1 = d1.unsafe_load[width=V](at)
            var take1 = deleted1.gt(value)
            value = take1.select(deleted1, value)
            source = take1.select(Vec(S(_DELETION1)), source)
            if convex:
                var deleted2 = d2.unsafe_load[width=V](at)
                var take2 = deleted2.gt(value)
                value = take2.select(deleted2, value)
                source = take2.select(Vec(S(_DELETION2)), source)
            h.unsafe_store(at, value)
            source_of.unsafe_store(at, source | (x1.unsafe_load[width=V](at) << 3) | (x2.unsafe_load[width=V](at) << 4))
            at += V

    def _keep_choices[dt: DType](mut self, row: Int, span: Int):
        """The predecessor each cell of `row`'s H, D1 and D2 came from, out of `aux` (as `_merge` left it) into
        `choices`, three a cell from `choice_at[row]`."""
        if not self.record_choices:
            return
        comptime V = simd_width_of[dt]()
        var lanes = span + V
        var flags = self.aux.unsafe_ptr().unsafe_bitcast[Scalar[dt]]()
        var pick_h = flags.unsafe_offset(2 * lanes)
        var pick_d1 = flags.unsafe_offset(3 * lanes)
        var pick_d2 = flags.unsafe_offset(4 * lanes)
        if len(self.preds) <= 4:
            var cbase = len(self.choices8)
            self.choice_at[row] = -((cbase << 1) | 1)
            self.choices8.resize(unsafe_uninit_length=cbase + span)
            var c = self.choices8.unsafe_ptr().unsafe_offset(cbase)
            for at in range(span):
                c[unsafe_offset=at] = (
                    UInt8(pick_h[unsafe_offset=at])
                    | (UInt8(pick_d1[unsafe_offset=at]) << 2)
                    | (UInt8(pick_d2[unsafe_offset=at]) << 4)
                )
        else:
            var cbase = len(self.choices16)
            self.choice_at[row] = -((cbase + 1) << 1)
            self.choices16.resize(unsafe_uninit_length=cbase + 3 * span)
            var c = self.choices16.unsafe_ptr().unsafe_offset(cbase)
            for at in range(span):
                c[unsafe_offset=3 * at] = UInt16(pick_h[unsafe_offset=at])
                c[unsafe_offset=3 * at + 1] = UInt16(pick_d1[unsafe_offset=at])
                c[unsafe_offset=3 * at + 2] = UInt16(pick_d2[unsafe_offset=at])

    def _claim_slow(mut self, row: Int, bytes: Int, mut fast_slot: Int) -> Int:
        if fast_slot >= 0:
            self._release_slot(fast_slot)
            fast_slot = -1
        return self._claim(row, bytes)

    def _reset[dt: DType](mut self, n: Int, query: Span[UInt8, _], scoring: Scoring):
        """The workspace's arrays sized to `n` rows and `query` (whatever an earlier alignment left is overwritten
        before use), every pool slot free, and the query's profile: what letter j - 1 scores against A, C, G, T or
        N, at [code * width + j]."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime Vec = SIMD[dt, V]
        comptime BYTES = size_of[S]()
        var m = len(query)
        var width = m + 1
        self.profile.resize(unsafe_uninit_length=BYTES * (5 * width + V))
        var profile = self.profile.unsafe_ptr().unsafe_bitcast[S]().unsafe_origin_cast[MutUntrackedOrigin]()
        var mm = S(-Int(scoring.mismatch))
        var mt = S(Int(scoring.match_score))
        var v_mm = Vec(mm)
        var v_mt = Vec(mt)
        var p0 = profile
        var p1 = profile.unsafe_offset(width)
        var p2 = profile.unsafe_offset(2 * width)
        var p3 = profile.unsafe_offset(3 * width)
        var p4 = profile.unsafe_offset(4 * width)
        p0[unsafe_offset=0] = mm
        p1[unsafe_offset=0] = mm
        p2[unsafe_offset=0] = mm
        p3[unsafe_offset=0] = mm
        p4[unsafe_offset=0] = mm
        var q_ptr = query.unsafe_ptr()
        var j = 0
        while j + V <= m:
            var lower = q_ptr.unsafe_load[width=V](j) | UInt8(0x20)
            p0.unsafe_store(j + 1, lower.eq(UInt8(0x61)).select(v_mt, v_mm))
            p1.unsafe_store(j + 1, lower.eq(UInt8(0x63)).select(v_mt, v_mm))
            p2.unsafe_store(j + 1, lower.eq(UInt8(0x67)).select(v_mt, v_mm))
            p3.unsafe_store(j + 1, lower.eq(UInt8(0x74)).select(v_mt, v_mm))
            p4.unsafe_store(j + 1, v_mm)
            j += V
        while j < m:
            var lower = q_ptr[unsafe_offset=j] | UInt8(0x20)
            p0[unsafe_offset=j + 1] = mt if lower == 0x61 else mm
            p1[unsafe_offset=j + 1] = mt if lower == 0x63 else mm
            p2[unsafe_offset=j + 1] = mt if lower == 0x67 else mm
            p3[unsafe_offset=j + 1] = mt if lower == 0x74 else mm
            p4[unsafe_offset=j + 1] = mm
            j += 1
        p4.unsafe_store(width, v_mm)
        self.lo.resize(unsafe_uninit_length=n + 1)
        self.hi.resize(unsafe_uninit_length=n + 1)
        self.trace_at.resize(unsafe_uninit_length=n + 1)
        self.choice_at.resize(unsafe_uninit_length=n + 1)
        self.left_best.resize(unsafe_uninit_length=n + 1)
        self.right_best.resize(unsafe_uninit_length=n + 1)
        self.left_best[0] = 0
        self.right_best[0] = 0
        self.lo[0] = 0
        self.trace_at[0] = 0
        self.choice_at[0] = 0
        self.slot_of.resize(unsafe_uninit_length=n + 1)
        self.waiting.resize(unsafe_uninit_length=n + 1)
        self.waiting[0] = 0
        self.reach_of.resize(unsafe_uninit_length=n + 1)
        self.base_of.resize(unsafe_uninit_length=n + 1)
        self.base_of[0] = 0
        self.trace.clear()
        self.choices8.clear()
        self.choices16.clear()
        self.pred_rows.clear()
        self.pred_at.resize(unsafe_uninit_length=n + 2)
        self.pred_at[0] = 0
        self.free.clear()
        var fmask = self.free_mask
        while fmask != 0:
            var b = Int(count_trailing_zeros(fmask))
            self.free_buckets[b].clear()
            fmask &= fmask - 1
        self.free_mask = 0
        self.slot_off.clear()
        self.slot_cap.clear()
        self.arena_used = 0
        self.live = 0

    def _link_rows(mut self, graph: Graph, nodes: List[Int], left: Int, row_of: List[Int]):
        """Each row's predecessor rows, heaviest edge first (`pred_rows` from `pred_at`); row 0, the left end, waits
        for those it feeds."""
        var n = len(nodes)
        if self.pred_rows.capacity() < n:
            self.pred_rows.reserve(n + (n >> 3) + 16)
        var pr_ptr = self.pred_rows.unsafe_ptr()
        var pr_cap = self.pred_rows.capacity()
        var pr_len = 0
        var pred_at_p = self.pred_at.unsafe_ptr()
        var nodes_p = nodes.unsafe_ptr()
        var first_in_p = graph.first_in.unsafe_ptr()
        var in_deg_p = graph.in_degree.unsafe_ptr()
        var edge_from_p = graph.edge_from.unsafe_ptr()
        var edge_weight_p = graph.edge_weight.unsafe_ptr()
        var next_in_p = graph.next_in.unsafe_ptr()
        var row_of_p = row_of.unsafe_ptr()
        var wait0 = self.waiting[0]
        for r in range(1, n + 1):
            pred_at_p[unsafe_offset=r] = pr_len
            var node = nodes_p[unsafe_offset=r - 1]
            var deg = Int(in_deg_p[unsafe_offset=node])
            if deg == 1:
                var e = Int(first_in_p[unsafe_offset=node])
                var p = Int(edge_from_p[unsafe_offset=e])
                var pr: Int
                if p == left:
                    pr = 0
                else:
                    var rp = row_of_p[unsafe_offset=p]
                    pr = 0 if rp < 0 else rp
                pr_ptr[unsafe_offset=pr_len] = pr
                pr_len += 1
                if pr == 0:
                    wait0 += 1
                continue
            if deg == 0:
                pr_ptr[unsafe_offset=pr_len] = 0
                pr_len += 1
                wait0 += 1
                continue
            if pr_len + deg + (n - r) > pr_cap:
                self.pred_rows.resize(unsafe_uninit_length=pr_len)
                self.pred_rows.reserve(max(pr_cap * 2, pr_len + deg + (n - r)))
                pr_ptr = self.pred_rows.unsafe_ptr()
                pr_cap = self.pred_rows.capacity()
            self.keys.clear()
            var e = Int(first_in_p[unsafe_offset=node])
            while e >= 0:
                var p = Int(edge_from_p[unsafe_offset=e])
                if p == left or row_of_p[unsafe_offset=p] >= 0:
                    self.keys.append((UInt64((1 << 31) - Int(edge_weight_p[unsafe_offset=e])) << 32) | UInt64(e))
                e = Int(next_in_p[unsafe_offset=e])
            var nkeys = len(self.keys)
            if nkeys == 0:
                pr_ptr[unsafe_offset=pr_len] = 0
                pr_len += 1
                wait0 += 1
                continue
            var keys_p = self.keys.unsafe_ptr()
            for a in range(1, nkeys):
                var key = keys_p[unsafe_offset=a]
                var b = a
                while b > 0 and keys_p[unsafe_offset=b - 1] > key:
                    keys_p[unsafe_offset=b] = keys_p[unsafe_offset=b - 1]
                    b -= 1
                keys_p[unsafe_offset=b] = key
            for a in range(nkeys):
                var p = Int(edge_from_p[unsafe_offset=Int(keys_p[unsafe_offset=a] & 0xFFFFFFFF)])
                var pr = 0 if p == left else row_of_p[unsafe_offset=p]
                pr_ptr[unsafe_offset=pr_len] = pr
                pr_len += 1
                if pr == 0:
                    wait0 += 1
        pred_at_p[unsafe_offset=n + 1] = pr_len
        self.pred_rows.resize(unsafe_uninit_length=pr_len)
        self.waiting[0] = wait0

    @inline(.always)
    def _band(self, banded: Bool, mode: Int, w: Int, m: Int, diagonal: Int) -> Tuple[Int, Int]:
        """The query positions [low, high] of the row whose predecessors are `preds`: the cells some predecessor
        reaches, cut, when `banded`, to `w` either side of the predecessors' best cells and of `diagonal` (where the
        node's remaining path puts it)."""
        var low = m + 1
        var high = -1
        for p in self.preds:
            low = min(low, Int(self.lo[p]))
            high = max(high, Int(self.hi[p]) + 1)
        high = min(high, m)
        # Only cells some predecessor reaches: [low, high] as they stand.
        var reach_low = low
        var reach_high = high
        if banded:
            if mode == SUFFIX:
                low = max(low, diagonal - w)
                high = min(high, diagonal + w)
            else:
                var left = m + 1
                var right = 0
                for p in self.preds:
                    left = min(left, Int(self.left_best[p]) + 1)
                    right = max(right, Int(self.right_best[p]) + 1)
                if mode == PREFIX:
                    low = max(low, left - w)
                    high = min(high, right + w)
                else:
                    low = max(low, min(left, diagonal) - w)
                    high = min(high, max(right, diagonal) + w)
        low = clamp(low, reach_low, reach_high)
        high = max(min(high, reach_high), low)
        return (low, high)

    @staticmethod
    @inline(.always)
    def _cap_bucket(bytes: Int) -> Int:
        var x = UInt64(bytes - 1) if bytes > 256 else UInt64(255)
        return min(31, 56 - Int(count_leading_zeros(x)))

    @inline(.always)
    def _release_slot(mut self, slot: Int):
        var b = Self._cap_bucket(self.slot_cap[slot])
        self.free_buckets[b].append(slot)
        self.free_mask |= UInt64(1) << UInt64(b)

    @inline(.always)
    def _claim(mut self, row: Int, bytes: Int) -> Int:
        """An arena slot of `bytes` (64-byte aligned, uninitialized) for `row`'s scores via O(1) size-class buckets."""
        var need_b = Self._cap_bucket(bytes)
        var avail = self.free_mask >> UInt64(need_b)
        if avail != 0:
            var b = need_b + Int(count_trailing_zeros(avail))
            var slot = self.free_buckets[b].pop()
            if len(self.free_buckets[b]) == 0:
                self.free_mask &= ~(UInt64(1) << UInt64(b))
            self.slot_of[row] = Int32(slot)
            return slot
        var off = (self.arena_used + 63) & ~63
        var cap = 256 << need_b
        while cap < bytes:
            cap <<= 1
        self.arena_used = off + cap
        if self.arena_used > len(self.arena):
            self.arena.resize(unsafe_uninit_length=self.arena_used)
        self.live = self.arena_used
        var slot: Int
        if self.free_mask != 0:
            var b = Int(count_trailing_zeros(self.free_mask))
            slot = self.free_buckets[b].pop()
            if len(self.free_buckets[b]) == 0:
                self.free_mask &= ~(UInt64(1) << UInt64(b))
            self.slot_off[slot] = off
            self.slot_cap[slot] = cap
        else:
            slot = len(self.slot_off)
            self.slot_off.append(off)
            self.slot_cap.append(cap)
        self.slot_of[row] = Int32(slot)
        return slot

    @inline(.always)
    def _traceback_loop[
        check_min: Bool
    ](
        self,
        nodes: List[Int],
        mut aligned: List[Int],
        mut r: Int,
        mut j: Int,
        mut state: UInt8,
        r_min: Int,
    ) -> Bool:
        """Walks traceback tables using raw pointers; returns False on `_START`."""
        var trace_p = self.trace.unsafe_ptr()
        var trace_at_p = self.trace_at.unsafe_ptr()
        var lo_p = self.lo.unsafe_ptr()
        var nodes_p = nodes.unsafe_ptr()
        var aligned_p = aligned.unsafe_ptr()
        var pred_rows_p = self.pred_rows.unsafe_ptr()
        var pred_at_p = self.pred_at.unsafe_ptr()
        var choice_at_p = self.choice_at.unsafe_ptr()
        var choices8_p = self.choices8.unsafe_ptr()
        var choices16_p = self.choices16.unsafe_ptr()
        while (r >= r_min if check_min else r > 0) and j > 0:
            if state == 0:
                var r_stop = max((r_min - 1) if check_min else 0, r - j)
                while r > r_stop:
                    var tb = trace_at_p[unsafe_offset=r]
                    if (trace_p[unsafe_offset=tb + j] & 7) != 0:
                        break
                    var prev_r = r - 1
                    if choice_at_p[unsafe_offset=r] != prev_r:
                        break
                    aligned_p[unsafe_offset=j - 1] = nodes_p[unsafe_offset=prev_r]
                    r = prev_r
                    j -= 1
                if (r < r_min if check_min else r <= 0) or j <= 0:
                    break
                var tb = trace_at_p[unsafe_offset=r]
                var source = trace_p[unsafe_offset=tb + j] & 7
                if source == _START:
                    return False
                if source == _DIAGONAL:
                    var cat = choice_at_p[unsafe_offset=r]
                    aligned_p[unsafe_offset=j - 1] = nodes_p[unsafe_offset=r - 1]
                    if cat >= 0:
                        r = cat
                    else:
                        var at = j - Int(lo_p[unsafe_offset=r])
                        var raw = -cat
                        var which: Int
                        if (raw & 1) != 0:
                            which = Int(choices8_p[unsafe_offset=(raw >> 1) + at]) & 3
                        else:
                            which = Int(choices16_p[unsafe_offset=((raw >> 1) - 1) + 3 * at])
                        r = pred_rows_p[unsafe_offset=pred_at_p[unsafe_offset=r] + which]
                    j -= 1
                else:
                    state = source
            elif state == _DELETION1 or state == _DELETION2:
                var tb = trace_at_p[unsafe_offset=r]
                var byte = trace_p[unsafe_offset=tb + j]
                var first = state == _DELETION1
                var extends = (byte & (_D1_EXTENDS if first else _D2_EXTENDS)) != 0
                var cat = choice_at_p[unsafe_offset=r]
                if cat >= 0:
                    r = cat
                else:
                    var at = j - Int(lo_p[unsafe_offset=r])
                    var raw = -cat
                    var kind = 1 if first else 2
                    var which: Int
                    if (raw & 1) != 0:
                        which = (Int(choices8_p[unsafe_offset=(raw >> 1) + at]) >> (2 * kind)) & 3
                    else:
                        which = Int(choices16_p[unsafe_offset=((raw >> 1) - 1) + 3 * at + kind])
                    r = pred_rows_p[unsafe_offset=pred_at_p[unsafe_offset=r] + which]
                if not extends:
                    state = 0
            else:
                var first = state == _INSERTION1
                debug_assert(j > Int(lo_p[unsafe_offset=r]), "insertion state cannot enter cell 0")
                var tb = trace_at_p[unsafe_offset=r]
                var extends = (
                    trace_p[unsafe_offset=tb + j - 1]
                    & (_F1_EXTENDS if first else _F2_EXTENDS)
                ) != 0
                j -= 1
                if not extends:
                    state = 0
        return True

    def _traceback(self, nodes: List[Int], m: Int, best_row: Int, best_col: Int, scoring: Scoring) -> List[Int]:
        """Walks the traceback tables from `(best_row, best_col)` back to the alignment's start."""
        var aligned = List[Int](length=m, fill=-1)
        var r = best_row
        var j = best_col
        var state = UInt8(0)
        _ = self._traceback_loop[False](nodes, aligned, r, j, state, 1)
        return aligned^


def align_between(
    graph: Graph,
    topology: Topology,
    nodes: List[Int],
    left: Int,
    right: Int,
    query: Span[UInt8, _],
    scoring: Scoring,
    mut row_of: List[Int],
    mode: Int = GLOBAL,
    band_b: Int = 10,
    band_f: Float64 = 0.01,
) raises -> GraphAlignment:
    """`Workspace.align` through a workspace of its own."""
    var workspace = Workspace()
    return workspace.align(graph, topology, nodes, left, right, query, scoring, row_of, mode, band_b, band_f)
