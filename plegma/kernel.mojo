"""Aligning a sequence to the whole graph: banded dynamic programming over the graph's nodes in topological order.

Scores are maximized, as abPOA's: a match earns `match`, a mismatch costs `mismatch`, a gap of `k` letters costs
the less of `open1 + extend1 k` and `open2 + extend2 k` (convex; `open2` 0 makes it affine, `open1` 0 linear).
Each node's row covers only its band of query positions: abPOA's adaptive band, `b + f m` letters either side of
the predecessors' best cells and of the diagonal the node's remaining path (along the heaviest edges) leaves.

Memory follows the band and the graph's width, not the graph times the query. A row's scores live only until its
last successor is computed; what the traceback needs is one byte per cell (where each cell's score came from), and
at nodes with several predecessors three more (which predecessor each move came from).
"""

from std.math import clamp, iota
from std.sys import simd_width_of, size_of

from .alphabet import encode_base
from .graph import Graph
from .kernel_simd import (
    _End,
    _drop,
    _fill,
    _first_equal,
    _floor,
    _heaviest_first,
    _last,
    _last_equal,
    _moved,
    _neg,
    _predecessor,
    _prefix_max,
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


comptime REBASE = 1024
"""A row of 16-bit scores moves to a base of its own when its best passes this, up or down."""
comptime REBASED_SPAN = 1025
"""The widest row 16-bit lanes take with bases (a band of 512 a side): a reachable cell then stays a few thousand
from its row's best, far from the floor (insertions along the row cost some 2 a letter, deletions across the band
some 3 a row)."""


@inline(.always)
def _banded(mode: Int) -> Bool:
    """Whether `mode` runs in the adaptive band: those that use every query letter."""
    return mode == GLOBAL or mode == PREFIX or mode == SUFFIX


def _fits_16_bits(scoring: Scoring, m: Int, n: Int) -> Bool:
    """Whether every score an alignment of `m` letters to `n` nodes can reach fits 16-bit lanes: a cell is
    never below deleting every node and inserting every letter, never above matching every letter, and the gap
    scan adds at most the extension cost of the whole query to that, a mismatch at most its penalty below it (the
    profile holds -mismatch itself). The floor stays above half the sentinel, below which a score counts as
    unreached."""
    var low = -Int(scoring.gap(n)) - Int(scoring.gap(m)) - Int(scoring.mismatch)
    var high = Int(scoring.match_score) * m + Int(max(scoring.extend1, scoring.extend2)) * (m + 1)
    return low > Int(_neg[.int16]()) // 2 + 500 and high < 30000


def _rebased_span_fits(scoring: Scoring, span: Int) -> Bool:
    """Whether a banded row of `span` cells kept relative to a base of its own fits 16-bit lanes under
    `scoring`: a reachable cell is within a gap across the row (and a step's mismatch) of the row's best, which is
    within `REBASE` of the base, and `e_index1`/`letters_on` stay below 16-bit limits."""
    var spread = Int(scoring.gap(span)) + Int(scoring.mismatch) + Int(scoring.match_score)
    var index_peak = Int(max(max(scoring.extend1, scoring.extend2), scoring.match_score)) * span
    return (
        span <= REBASED_SPAN
        and spread + 2 * REBASE < Int(-_neg[.int16]()) // 2 - 500
        and index_peak < 30000 - REBASE - Int(scoring.match_score)
    )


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


struct _RowScan[dt: DType, V: Int]:
    """A row's cells finished a vector at a time, left to right (`step`): the insertions along the row, the move
    each cell takes, and the row's best cell and, for an alignment that may stop early, its reach."""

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
    var convex: Bool
    var local: Bool
    var stopping: Bool
    var ends: Self.Vec
    """The row's cell count: the last vector's lanes past it do not count."""
    var cell: Self.Vec
    """Each lane's cell, and that times each extension and the match score."""
    var e_index1: Self.Vec
    var e_index2: Self.Vec
    var letters_on: Self.Vec
    var carry1: Self.Vec
    """The insertion scans' running maxima, carried from one vector into the next."""
    var carry2: Self.Vec
    var best: Self.Vec
    """Per lane, the best score of the row's cells."""
    var reach: Self.Vec
    """Per lane, the best of its reached cells' scores less a match for every letter up to them (`stopping`)."""

    def __init__(out self, scoring: Scoring, local: Bool, stopping: Bool):
        self.e1 = Self.S(Int(scoring.extend1))
        self.e2 = Self.S(Int(scoring.extend2))
        self.gap1 = Self.S(Int(scoring.open1 + scoring.extend1))
        self.gap2 = Self.S(Int(scoring.open2 + scoring.extend2))
        self.opened1 = Self.S(Int(scoring.open1))
        self.opened2 = Self.S(Int(scoring.open2))
        self.per_letter = Self.S(Int(scoring.match_score))
        self.convex = scoring.convex()
        self.local = local
        self.stopping = stopping
        self.ends = Self.Vec(0)
        self.cell = Self.Vec(0)
        self.e_index1 = Self.Vec(0)
        self.e_index2 = Self.Vec(0)
        self.letters_on = Self.Vec(0)
        self.carry1 = Self.Vec(Self.NEG)
        self.carry2 = Self.Vec(Self.NEG)
        self.best = Self.Vec(Self.NEG)
        self.reach = Self.Vec(Self.NEG)

    @inline(.always)
    def begin(mut self, span: Int):
        """Before a row of `span` cells."""
        var lane = iota[Self.dt, Self.V]()
        self.ends = Self.Vec(Self.S(span))
        self.cell = lane
        self.e_index1 = Self.Vec(self.e1) * lane
        self.e_index2 = Self.Vec(self.e2) * lane
        self.letters_on = Self.Vec(self.per_letter) * lane
        self.carry1 = Self.Vec(Self.NEG)
        self.carry2 = Self.Vec(Self.NEG)
        self.best = Self.Vec(Self.NEG)
        self.reach = Self.Vec(Self.NEG)

    @inline(.always)
    def step(mut self, here: Self.Vec, packed: Self.Vec, first: Bool) -> Tuple[Self.Vec, Self.Vec]:
        """The row's next vector of cells: `here` their scores by the diagonal or a deletion, `packed` that move
        and the deletions' flags; `first` for the row's first vector, whose first cell no insertion enters. Each
        cell's score with the insertions along the row, and its traceback byte."""
        comptime NEG = Self.NEG
        var one = Self.Vec(1)
        var nothing = Self.Vec(0)
        var reach1 = max(_prefix_max(here + self.e_index1), self.carry1)
        var inserted1 = _floor(reach1 - self.opened1 - self.e_index1)
        if first:
            inserted1 = self.cell.eq(0).select(Self.Vec(NEG), inserted1)
        var extends1 = (inserted1 - self.e1).gt(here - self.gap1).select(one, nothing)
        self.carry1 = _last(reach1)
        var inserted2 = Self.Vec(NEG)
        var extends2 = nothing
        if self.convex:
            var reach2 = max(_prefix_max(here + self.e_index2), self.carry2)
            inserted2 = _floor(reach2 - self.opened2 - self.e_index2)
            if first:
                inserted2 = self.cell.eq(0).select(Self.Vec(NEG), inserted2)
            extends2 = (inserted2 - self.e2).gt(here - self.gap2).select(one, nothing)
            self.carry2 = _last(reach2)
        var value = here
        var source = packed & Self.Vec(Self.S(7))
        var take1 = inserted1.gt(value) | (inserted1.eq(value) & source.eq(Self.Vec(Self.S(_DELETION2))))
        value = take1.select(inserted1, value)
        source = take1.select(Self.Vec(Self.S(_INSERTION1)), source)
        var take2 = inserted2.gt(value)
        value = take2.select(inserted2, value)
        source = take2.select(Self.Vec(Self.S(_INSERTION2)), source)
        if self.local:
            var below = value.lt(Self.Vec(0))
            value = below.select(Self.Vec(0), value)
            source = below.select(Self.Vec(Self.S(_START)), source)
        var byte = source | (packed & Self.Vec(Self.S(~7))) | (extends1 << 5) | (extends2 << 6)
        var inside = self.cell.lt(self.ends)
        self.best = max(self.best, inside.select(value, Self.Vec(NEG)))
        if self.stopping:
            var reachable = inside & value.gt(Self.Vec(NEG))
            var shifted = max(value, Self.Vec(NEG) + self.letters_on) - self.letters_on
            self.reach = max(self.reach, reachable.select(shifted, Self.Vec(NEG)))
        self.cell += Self.S(Self.V)
        self.e_index1 += self.e1 * Self.S(Self.V)
        self.e_index2 += self.e2 * Self.S(Self.V)
        self.letters_on += self.per_letter * Self.S(Self.V)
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
        self.aux = List[UInt8]()
        self.pred_rows = List[Int]()
        self.pred_at = List[Int]()
        self.preds = List[Int]()
        self.keys = List[UInt64]()
        self.base_of = List[Int32]()
        self.reach_of = List[Int]()
        self.shifted = List[UInt8]()
        self.open = List[Int]()
        self.live = 0

    def trim(mut self, max_bytes: Int = 8 * 1024 * 1024):
        """Releases oversized workspace buffers back to zero after outlier alignments."""
        if self.arena.capacity() > max_bytes:
            self.arena = List[UInt8]()
            self.slot_off = List[Int]()
            self.slot_cap = List[Int]()
            self.free = List[Int]()
            self.arena_used = 0
            self.live = 0
        if self.trace.capacity() > max_bytes:
            self.trace = List[UInt8]()
        if self.choices8.capacity() > max_bytes:
            self.choices8 = List[UInt8]()
        if self.choices16.capacity() * 2 > max_bytes:
            self.choices16 = List[UInt16]()
        if self.aux.capacity() > max_bytes // 2:
            self.aux = List[UInt8]()
        if self.profile.capacity() > max_bytes // 2:
            self.profile = List[UInt8]()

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
    ) raises -> GraphAlignment:
        """`align_to_graph` over `nodes` alone (in topological order): those strictly between node `left` and node
        `right` (`SOURCE` and `SINK` for the graph's ends), the alignment leaving `left` and, globally, reaching
        `right`. The band reaches `b + f m` letters either side, at most `band_max` (none when negative). `row_of`
        is scratch, as long as the graph, every entry -1, and left so. In 16-bit lanes (twice
        as many a vector) when every score the alignment can reach fits them (on shasta2's local assemblies the
        same alignments as 32-bit lanes and 2% faster, narrow rows too)."""
        var m = len(query)
        var banded = band_b >= 0 and _banded(mode)
        var reach = _reach(band_b, band_f, band_max, m) if banded else m + 1
        # 16-bit lanes when every score fits them, or, banded, when the band is narrow enough that a row's scores
        # kept relative to a base of its own fit them however long the alignment (`REBASED_SPAN`).
        var found: GraphAlignment
        var fits_16 = _fits_16_bits(scoring, m, len(nodes))
        if fits_16 or (banded and _rebased_fits(scoring, reach)):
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
                band_b,
                band_f,
                band_max,
                banded and not fits_16,
            )
            if found.cells < 0:
                found = self._align[.int32](
                    graph, topology, nodes, left, right, query, scoring, row_of, mode, band_b, band_f, band_max
                )
        else:
            found = self._align[.int32](
                graph, topology, nodes, left, right, query, scoring, row_of, mode, band_b, band_f, band_max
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
                    2 * band_b + 10,
                    2 * band_f,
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
        for r in range(n):
            row_of[nodes[r]] = r + 1
        var m = len(query)
        var width = m + 1
        var banded = band_b >= 0 and _banded(mode)
        var w = _reach(band_b, band_f, band_max, m) if banded else width
        var local = mode == LOCAL
        var free_start = mode == SUFFIX

        self._reset[dt](n, query, scoring)
        var profile = self.profile.unsafe_ptr().unsafe_bitcast[S]().unsafe_origin_cast[MutUntrackedOrigin]()

        # Row 0 is the left end before every source; row r is node order[r - 1].
        var peak = 0

        var base_remaining = topology.remaining[right] + 1 if right >= 0 else 0
        self._link_rows(graph, nodes, left, row_of)
        var direct = self._init_start_row[dt](graph, left, right, m, w, n, banded, free_start, local, scoring)
        # A read free at its end may end before any node, its every letter left free: when there is none to align
        # to, and, anchored at the left alone, when that end reaches the right one directly (it then scored below 0).
        var empty_free = (n == 0 and (mode == PREFIX or mode == EXTENSION)) or (direct and mode == PREFIX)
        var end = _End(0 if (local or empty_free) else Int(NEG), local or empty_free)
        if mode == PREFIX and Int(self.hi[0]) == m:
            # Every letter inserted before the first node is an end too (an empty read's only one: it was charged a
            # node's deletion).
            var start_row = self._row_ptr[dt](Int(self.slot_of[0]))
            end.offer(Int(start_row[unsafe_offset=V + m]), 0, 0, m, Int(NEG))
        var cells = Int(self.hi[0]) + 1
        var rebasing = rebase and dt == .int16
        # PREFIX: the alignment may end at any node, so rows go on past the read's end. Each row's bound, its cells'
        # scores plus a match for every query letter left (`reach_of`, absolute): once no row still feeding others
        # can reach past the best end, nothing after can beat it, and the rows stop (`open`: those rows).
        var stopping = mode == PREFIX
        self.open.clear()
        if stopping:
            self._init_stopping[dt](m, scoring.match_score)
        var scan = _RowScan[dt, V](scoring, local, stopping)
        for r in range(1, n + 1):
            var node = nodes[r - 1]
            var ends_here = self._load_row_preds(graph, r, node, right, row_of)
            var band = self._band(banded, mode, w, m, m - max(0, topology.remaining[node] - base_remaining))
            var low = band[0]
            var high = band[1]
            self.lo[r] = Int32(low)
            self.hi[r] = Int32(high)
            var span = high - low + 1
            cells += span
            if rebasing and not _rebased_span_fits(scoring, span + V):
                # A row past what bases keep within 16 bits: the alignment again in 32-bit lanes.
                Self._clear_row_of(nodes, row_of)
                return GraphAlignment(List[Int](), 0, -1, 0)
            # The row's base: its predecessors' highest (a lower one's scores are moved to it as they are read).
            var base_r = Int(self.base_of[self.preds[0]])
            for p in self.preds:
                base_r = max(base_r, Int(self.base_of[p]))

            # A row is H, D1, D2, each over the band with `V` sentinel cells either side, so loads may run a
            # cell past a predecessor's band.
            var stride = span + 2 * V
            var slot = self._claim(r, BYTES * 3 * stride)
            var row = self._row_ptr[dt](slot)
            var h = row.unsafe_offset(V)
            var d1 = row.unsafe_offset(stride + V)
            var d2 = row.unsafe_offset(2 * stride + V)
            var letters = profile.unsafe_offset(Int(encode_base(graph.bases[node])) * width)
            var zero = S(clamp(-base_r, Int(NEG), 30000))
            var tbase = len(self.trace)
            self.trace_at[r] = tbase
            self.trace.resize(unsafe_uninit_length=tbase + span + V)
            var bytes = self.trace.unsafe_ptr().unsafe_offset(tbase).unsafe_origin_cast[MutUntrackedOrigin]()
            scan.begin(span)
            if len(self.preds) > 1:
                self._multi_pred_row[dt](
                    r, row, stride, low, high, span, base_r, letters, free_start, zero, scan, bytes
                )
            else:
                self._single_pred_row[dt](row, stride, low, span, self.preds[0], letters, free_start, zero, scan, bytes)
            var row_best = scan.best.reduce_max()
            # The last vector ran into the right padding: back to sentinels for the successors.
            _fill[dt](h.unsafe_offset(span), V)
            _fill[dt](d1.unsafe_offset(span), V)
            _fill[dt](d2.unsafe_offset(span), V)
            self.trace.resize(unsafe_uninit_length=tbase + span)
            var lb = low + _first_equal[dt](h, span, row_best)
            var rb = low + _last_equal[dt](h, span, row_best)
            self.left_best[r] = Int32(lb)
            self.right_best[r] = Int32(rb)
            Self._offer_row_end[dt](mode, r, low, high, m, base_r, ends_here, row_best, lb, rb, h, end)
            # A row whose best has moved far from its base moves to a new one (its scores less that best).
            var shift = Self._rebase_row[dt](row_best, h, d1, d2, span) if rebasing else 0
            self.base_of[r] = Int32(base_r + shift)
            peak = max(
                peak,
                self.arena_used
                + self.trace.capacity()
                + self.choices8.capacity()
                + 2 * self.choices16.capacity()
                + self.aux.capacity(),
            )
            self._release(r, stopping)
            if stopping:
                var top = self._update_stopping[dt](r, low, m, base_r, scoring.match_score, scan.reach)
                if end.reached and top <= end.score:
                    break

        if mode == GLOBAL or mode == SUFFIX:
            if direct and self.slot_of[0] >= 0 and Int(self.hi[0]) == m:
                var start_row = self._row_ptr[dt](Int(self.slot_of[0]))
                end.offer(Int(start_row[unsafe_offset=V + m]), 0, 0, m, Int(NEG))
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

        var aligned = self._traceback(nodes, m, end.row, end.col, scoring)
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
        _fill[dt](first_row, 3 * first_stride)
        for j in range(hi0 + 1):
            first_row[unsafe_offset=V + j] = S(0) if local or free_start else max(S(-Int(scoring.gap(j))), NEG)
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
    def _load_row_preds(mut self, graph: Graph, r: Int, node: Int, right: Int, row_of: List[Int]) -> Bool:
        """Loads row `r`'s predecessors into `self.preds`, counts live successors, and returns whether `r` ends here."""
        self.choice_at[r] = -1
        self.preds.clear()
        for k in range(self.pred_at[r], self.pred_at[r + 1]):
            self.preds.append(self.pred_rows[k])
        var ends_here = False
        self.waiting[r] = 0
        var e = Int(graph.first_out[node])
        while e >= 0:
            var s = Int(graph.edge_to[e])
            if row_of[s] >= 0:
                self.waiting[r] += 1
            ends_here = ends_here or s == right
            e = Int(graph.next_out[e])
        if right == SINK:
            # A sink of the nodes aligned to: none of its successors among them (the graph's own sinks when
            # aligning to all of it).
            ends_here = self.waiting[r] == 0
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
    ):
        """Offers row `r`'s eligible end position(s) to `end` according to `mode`."""
        comptime NEG = _neg[dt]()
        if mode == LOCAL or mode == EXTENSION:
            end.offer(Int(row_best), base_r, r, row_left, Int(NEG))
        elif mode == PREFIX:
            # Every query letter used, at any node; at a sink, the letters left free.
            if high == m:
                end.offer(Int(h[unsafe_offset=m - low]), base_r, r, m, Int(NEG))
            if ends_here:
                end.offer(Int(row_best), base_r, r, row_right, Int(NEG))
        elif ends_here and high == m:
            end.offer(Int(h[unsafe_offset=m - low]), base_r, r, m, Int(NEG))

    @staticmethod
    @inline(.always)
    def _rebase_row[
        dt: DType
    ](
        row_best: Scalar[dt],
        h: MutPointer[Scalar[dt], _],
        d1: MutPointer[Scalar[dt], _],
        d2: MutPointer[Scalar[dt], _],
        span: Int,
    ) -> Int:
        """Rebases `h`, `d1`, `d2` by `row_best` when it moves beyond `REBASE`, returning the applied shift."""
        comptime S = Scalar[dt]
        comptime NEG = _neg[dt]()
        if Int(row_best) >= Int(NEG) // 2 and (Int(row_best) > REBASE or Int(row_best) < -REBASE):
            var shift = Int(row_best)
            _rebased[dt](h, span, S(shift))
            _rebased[dt](d1, span, S(shift))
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
        for k in range(len(nodes)):
            row_of[nodes[k]] = -1

    @inline(.always)
    def _multi_pred_row[
        dt: DType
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
        mut scan: _RowScan[dt, simd_width_of[dt]()],
        bytes: MutPointer[UInt8, _],
    ):
        """Merges multiple predecessors, applies free-start, runs the horizontal insertion scan, and saves choices."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        var h = row.unsafe_offset(V)
        self._merge[dt](row, stride, low, high, base_r, letters, scan)
        var flags = self.aux.unsafe_ptr().unsafe_bitcast[S]().unsafe_origin_cast[MutUntrackedOrigin]()
        var source_of = flags.unsafe_offset(5 * (span + V))
        if free_start and low == 0 and h[unsafe_offset=0] < zero:
            # The alignment may start at this node: the graph before it skipped free.
            h[unsafe_offset=0] = zero
            source_of[unsafe_offset=0] = (source_of[unsafe_offset=0] & S(~7)) | S(_START)
        var at = 0
        while at < span:
            var here = h.unsafe_load[width=V](at)
            var packed = source_of.unsafe_load[width=V](at)
            var done = scan.step(here, packed, at == 0)
            h.unsafe_store(at, done[0])
            bytes.unsafe_store(at, done[1].cast[.uint8]())
            at += V
        self._keep_choices[dt](r, span)

    def _single_pred_row[
        dt: DType
    ](
        self,
        row: MutPointer[Scalar[dt], _],
        stride: Int,
        low: Int,
        span: Int,
        p: Int,
        letters: ImmPointer[Scalar[dt], _],
        free_start: Bool,
        zero: Scalar[dt],
        mut scan: _RowScan[dt, simd_width_of[dt]()],
        bytes: MutPointer[UInt8, _],
    ):
        """Fused diagonal/deletions + insertion scan for a row with one predecessor `p` (~90% of nodes), keeping
        `here` and `packed` in SIMD registers with zero `self.aux` traffic."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime Vec = SIMD[dt, V]
        comptime NEG = _neg[dt]()
        var h = row.unsafe_offset(V)
        var d1 = row.unsafe_offset(stride + V)
        var d2 = row.unsafe_offset(2 * stride + V)
        var one = Vec(1)
        var nothing = Vec(0)
        var gap1 = scan.gap1
        var gap2 = scan.gap2
        var e1 = scan.e1
        var e2 = scan.e2
        var convex = scan.convex
        for third in range(3):
            _fill[dt](row.unsafe_offset(third * stride), V)
        var pstride = Int(self.hi[p]) - Int(self.lo[p]) + 1 + 2 * V
        var prow = self.arena.unsafe_ptr().unsafe_offset(self.slot_off[Int(self.slot_of[p])]).unsafe_bitcast[S]()
        var ph = prow.unsafe_offset(V)
        var pd1 = prow.unsafe_offset(pstride + V)
        var pd2 = prow.unsafe_offset(2 * pstride + V)
        var shift = low - Int(self.lo[p])
        var at = 0
        while at < span:
            var pat = at + shift
            var from_h = ph.unsafe_load[width=V](pat)
            var open1 = from_h - gap1
            var extend1 = pd1.unsafe_load[width=V](pat) - e1
            var deleted1 = _floor(max(open1, extend1))
            var here = _floor(ph.unsafe_load[width=V](pat - 1) + letters.unsafe_load[width=V](low + at))
            var take_d1 = deleted1.gt(here)
            var source = take_d1.select(Vec(S(_DELETION1)), Vec(0))
            here = take_d1.select(deleted1, here)
            d1.unsafe_store(at, deleted1)
            var dflags = extend1.gt(open1).select(one, nothing) << 3
            if convex:
                var open2 = from_h - gap2
                var extend2 = pd2.unsafe_load[width=V](pat) - e2
                var deleted2 = _floor(max(open2, extend2))
                var take_d2 = deleted2.gt(here)
                source = take_d2.select(Vec(S(_DELETION2)), source)
                here = take_d2.select(deleted2, here)
                d2.unsafe_store(at, deleted2)
                dflags = dflags | (extend2.gt(open2).select(one, nothing) << 4)
            else:
                d2.unsafe_store(at, Vec(NEG))
            var packed = source | dflags
            if at == 0 and free_start and low == 0 and here[0] < zero:
                here[0] = zero
                packed[0] = (packed[0] & S(~7)) | S(_START)
            var done = scan.step(here, packed, at == 0)
            h.unsafe_store(at, done[0])
            bytes.unsafe_store(at, done[1].cast[.uint8]())
            at += V

    def _merge[
        dt: DType
    ](
        mut self,
        row: MutPointer[Scalar[dt], _],
        stride: Int,
        low: Int,
        high: Int,
        base_r: Int,
        letters: ImmPointer[Scalar[dt], _],
        scan: _RowScan[dt, simd_width_of[dt]()],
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
            self._merge_pred_deletions[dt](p, k, low, high, scan, prow, pstride, row, stride, flags, lanes)
            self._merge_pred_diagonal[dt](p, k, low, high, letters, prow, row, flags, lanes)
        Self._merge_reduce[dt](span, scan.convex, row, stride, flags, lanes)

    def _merge_pred_deletions[
        dt: DType
    ](
        self,
        p: Int,
        k: Int,
        low: Int,
        high: Int,
        scan: _RowScan[dt, simd_width_of[dt]()],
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
        var convex = scan.convex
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
        comptime V = simd_width_of[dt]()
        var lanes = span + V
        var flags = self.aux.unsafe_ptr().unsafe_bitcast[Scalar[dt]]()
        var pick_h = flags.unsafe_offset(2 * lanes)
        var pick_d1 = flags.unsafe_offset(3 * lanes)
        var pick_d2 = flags.unsafe_offset(4 * lanes)
        if len(self.preds) <= 4:
            var cbase = len(self.choices8)
            self.choice_at[row] = cbase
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
            self.choice_at[row] = -(cbase + 2)
            self.choices16.resize(unsafe_uninit_length=cbase + 3 * span)
            var c = self.choices16.unsafe_ptr().unsafe_offset(cbase)
            for at in range(span):
                c[unsafe_offset=3 * at] = UInt16(pick_h[unsafe_offset=at])
                c[unsafe_offset=3 * at + 1] = UInt16(pick_d1[unsafe_offset=at])
                c[unsafe_offset=3 * at + 2] = UInt16(pick_d2[unsafe_offset=at])

    @inline(.always)
    def _release(mut self, row: Int, stopping: Bool):
        """After `row`: the rows no successor still needs (its predecessors it was the last to read, itself if it
        feeds none) give their memory back, and, `stopping`, leave the `open` rows."""
        for p in self.preds:
            self.waiting[p] -= 1
            if self.waiting[p] == 0:
                self.free.append(Int(self.slot_of[p]))
                self.slot_of[p] = -1
                if stopping:
                    _drop(self.open, p)
        if self.waiting[row] == 0:
            self.free.append(Int(self.slot_of[row]))
            self.slot_of[row] = -1

    def _reset[dt: DType](mut self, n: Int, query: Span[UInt8, _], scoring: Scoring):
        """The workspace's arrays sized to `n` rows and `query` (whatever an earlier alignment left is overwritten
        before use), every pool slot free, and the query's profile: what letter j - 1 scores against A, C, G, T or
        N, at [code * width + j]."""
        comptime V = simd_width_of[dt]()
        comptime S = Scalar[dt]
        comptime Vec = SIMD[dt, V]
        comptime BYTES = size_of[S]()
        var width = len(query) + 1
        self.profile.resize(BYTES * (5 * width + V), 0)
        var profile = self.profile.unsafe_ptr().unsafe_bitcast[S]().unsafe_origin_cast[MutUntrackedOrigin]()
        var k = 0
        while k + V <= 5 * width + V:
            profile.unsafe_store(k, Vec(S(-Int(scoring.mismatch))))
            k += V
        while k < 5 * width + V:
            profile[unsafe_offset=k] = S(-Int(scoring.mismatch))
            k += 1
        for j in range(1, width):
            var code = Int(encode_base(query[j - 1]))
            if code < 4:
                profile[unsafe_offset=code * width + j] = S(Int(scoring.match_score))
        self.lo.resize(n + 1, 0)
        self.hi.resize(n + 1, 0)
        self.trace_at.resize(n + 1, 0)
        self.choice_at.resize(n + 1, -1)
        self.left_best.resize(n + 1, 0)
        self.right_best.resize(n + 1, 0)
        self.left_best[0] = 0
        self.right_best[0] = 0
        self.lo[0] = 0
        self.slot_of.resize(n + 1, -1)
        self.waiting.resize(n + 1, 0)
        self.waiting[0] = 0
        self.reach_of.resize(n + 1, 0)
        self.base_of.resize(n + 1, 0)
        self.base_of[0] = 0
        self.trace.clear()
        self.choices8.clear()
        self.choices16.clear()
        self.pred_rows.clear()
        self.pred_at.resize(n + 2, 0)
        self.free.clear()
        self.slot_off.clear()
        self.slot_cap.clear()
        self.arena_used = 0
        self.live = 0

    def _link_rows(mut self, graph: Graph, nodes: List[Int], left: Int, row_of: List[Int]):
        """Each row's predecessor rows, heaviest edge first (`pred_rows` from `pred_at`); row 0, the left end, waits
        for those it feeds."""
        var n = len(nodes)
        for r in range(1, n + 1):
            self.pred_at[r] = len(self.pred_rows)
            _heaviest_first(graph, nodes[r - 1], left, row_of, self.pred_rows, self.keys)
            for k in range(self.pred_at[r], len(self.pred_rows)):
                if self.pred_rows[k] == 0:
                    self.waiting[0] += 1
        self.pred_at[n + 1] = len(self.pred_rows)

    @inline(.always)
    def _band(self, banded: Bool, mode: Int, w: Int, m: Int, diagonal: Int) -> Tuple[Int, Int]:
        """The query positions [low, high] of the row whose predecessors are `preds`: the cells some predecessor
        reaches, cut, when `banded`, to `w` either side of the predecessors' best cells and of `diagonal` (where the
        node's remaining path puts it)."""
        var low = m + 1
        var high = -1
        var left = m + 1
        var right = 0
        for p in self.preds:
            low = min(low, Int(self.lo[p]))
            high = max(high, Int(self.hi[p]) + 1)
            left = min(left, Int(self.left_best[p]) + 1)
            right = max(right, Int(self.right_best[p]) + 1)
        high = min(high, m)
        # Only cells some predecessor reaches: [low, high] as they stand.
        var reach_low = low
        var reach_high = high
        if banded:
            match mode:
                case == PREFIX:
                    # No end to reach: the band follows the best cells.
                    low = max(low, left - w)
                    high = min(high, right + w)
                case == SUFFIX:
                    # Anchored at the end alone: the diagonal the node's remaining path leaves, nothing else. With a
                    # free start the best cells are chance matches of the read's beginning anywhere before its place,
                    # and following them spread the band over the whole read (a 14 kb read against 37,000 nodes: 290
                    # million cells, not 11 million).
                    low = max(low, diagonal - w)
                    high = min(high, diagonal + w)
                case _:
                    low = max(low, min(left, diagonal) - w)
                    high = min(high, max(right, diagonal) + w)
        low = clamp(low, reach_low, reach_high)
        high = max(min(high, reach_high), low)
        return (low, high)

    @inline(.always)
    def _claim(mut self, row: Int, bytes: Int) -> Int:
        """An arena slot of `bytes` (64-byte aligned, uninitialized) for `row`'s scores."""
        var n_free = len(self.free)
        var best_idx = -1
        var best_cap = Int.max
        for i in range(n_free):
            var s = self.free[i]
            var c = self.slot_cap[s]
            if c >= bytes and c < best_cap:
                best_cap = c
                best_idx = i
        if best_idx >= 0:
            var slot = self.free[best_idx]
            self.free[best_idx] = self.free[n_free - 1]
            _ = self.free.pop()
            self.slot_of[row] = Int32(slot)
            return slot
        var off = (self.arena_used + 63) & ~63
        var cap = 256
        while cap < bytes:
            cap <<= 1
        self.arena_used = off + cap
        if self.arena_used > len(self.arena):
            self.arena.resize(unsafe_uninit_length=self.arena_used)
        self.live = self.arena_used
        var slot: Int
        if n_free > 0:
            slot = self.free.pop()
            self.slot_off[slot] = off
            self.slot_cap[slot] = cap
        else:
            slot = len(self.slot_off)
            self.slot_off.append(off)
            self.slot_cap.append(cap)
        self.slot_of[row] = Int32(slot)
        return slot

    def _traceback(self, nodes: List[Int], m: Int, best_row: Int, best_col: Int, scoring: Scoring) -> List[Int]:
        """Walks the traceback tables from `(best_row, best_col)` back to the alignment's start."""
        var aligned = List[Int](length=m, fill=-1)
        var r = best_row
        var j = best_col
        var state = UInt8(0)
        while r > 0 and j > 0:
            var at = j - Int(self.lo[r])
            var byte = self.trace[self.trace_at[r] + at]
            var node = nodes[r - 1]
            if state == 0:
                var source = byte & 7
                if source == _START:
                    break
                if source == _DIAGONAL:
                    aligned[j - 1] = node
                    r = _predecessor(
                        self.pred_rows, self.pred_at, self.choices8, self.choices16, self.choice_at, r, at, 0
                    )
                    j -= 1
                else:
                    state = source
            elif state == _DELETION1 or state == _DELETION2:
                var first = state == _DELETION1
                var extends = (byte & (_D1_EXTENDS if first else _D2_EXTENDS)) != 0
                r = _predecessor(
                    self.pred_rows,
                    self.pred_at,
                    self.choices8,
                    self.choices16,
                    self.choice_at,
                    r,
                    at,
                    1 if first else 2,
                )
                if not extends:
                    state = 0
            else:
                var first = state == _INSERTION1
                debug_assert(at > 0, "insertion state cannot enter cell 0")
                var extends = (self.trace[self.trace_at[r] + at - 1] & (_F1_EXTENDS if first else _F2_EXTENDS)) != 0
                j -= 1
                if not extends:
                    state = 0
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
