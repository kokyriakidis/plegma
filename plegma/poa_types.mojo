"""Core types, options, reusable scratch workspace, and anchor-bound / ordering helpers for `plegma.poa`."""

from std.math import isfinite

from karan import Aligner

from .graph import Graph
from .kernel import (
    EXTENSION,
    GLOBAL,
    LOCAL,
    PREFIX,
    SINK,
    SOURCE,
    SUFFIX,
    GraphAlignment,
    Scoring,
    Topology,
    Workspace,
)
from .order import _before, guide_order_subset
from .pinned import WindowScratch, align_pinned

comptime INPUT_ORDER = 0
comptime GUIDE_ORDER = 1
comptime LONGEST_FIRST = 2

comptime ANCHOR_SPREAD = 16
"""A one-sided assembly's anchored end is voted on over this many nodes (`Graph._spread_vote`)."""
comptime BAND_MAX = 64
"""The adaptive band's reach at most, either side."""
comptime _BATCH_WARMUP = 4
"""Sequential warmup reads before snapshot mini-batch parallel alignment (`batch_size > 1`)."""


struct PoaOptions(Copyable, Movable):
    """How `poa` aligns: the kernel's `mode` (`GLOBAL`, `LOCAL` or `EXTENSION` for spanning reads), its `scoring`
    and band, the spanning reads' `order`, whether each read is pinned to the consensus (`seeded`), whether a read
    scoring poorly is tried reverse-complemented (`strand`, spanning reads only), `min_cover` for one-directional
    trimming, `threads` for parallel stages (1: caller's thread only), and `batch_size` for snapshot mini-batch
    parallel POA (1: strict sequential read-by-read POA; > 1: deterministic snapshot batches)."""

    var mode: Int
    var scoring: Scoring
    var band_b: Int
    var band_f: Float64
    var band_max: Int
    var order: Int
    var seeded: Bool
    var strand: Bool
    var min_cover: Int
    var threads: Int
    var batch_size: Int

    def __init__(out self):
        self.mode = GLOBAL
        self.scoring = Scoring()
        self.band_b = 10
        self.band_f = 0.01
        self.band_max = BAND_MAX
        self.order = GUIDE_ORDER
        self.seeded = True
        self.strand = False
        self.min_cover = 5
        self.threads = 1
        self.batch_size = 1

    def check(self) raises:
        """Raises on options `poa` cannot run with, naming the value."""
        if self.mode != GLOBAL and self.mode != LOCAL and self.mode != EXTENSION:
            raise Error(t"mode {self.mode}: 0 (global), 1 (local) or 2 (extension)")
        var s = self.scoring
        if s.match_score < 0 or s.mismatch < 0 or s.open1 < 0 or s.open2 < 0 or s.extend1 <= 0 or s.extend2 < 0:
            raise Error("scoring: match, mismatch and gap opens must be 0 or more, the first gap extension more than 0")
        if s.convex() and s.extend1 < s.extend2:
            raise Error("scoring: gap_extend1 must be at least gap_extend2 for two-piece gaps")
        if not isfinite(self.band_f) or self.band_f < 0:
            raise Error(t"band_f {self.band_f}: must be 0 or more")
        if self.order != INPUT_ORDER and self.order != GUIDE_ORDER and self.order != LONGEST_FIRST:
            raise Error(t"order {self.order}: INPUT_ORDER, GUIDE_ORDER or LONGEST_FIRST")
        if self.min_cover < 1:
            raise Error(t"min_cover {self.min_cover}: must be 1 or more")
        if self.threads < 1:
            raise Error(t"threads {self.threads}: must be 1 or more")
        if self.batch_size < 1:
            raise Error(t"batch_size {self.batch_size}: must be 1 or more")


struct Poa(Movable):
    """What `poa` made: the graph, output path indices `shown`, `spanning`, `consensus`, `foreign`, `reversed`,
    and `anchors` as built."""

    var graph: Graph
    var shown: List[Int]
    var spanning: List[Int]
    var consensus: List[List[UInt8]]
    var foreign: List[Int]
    var reversed: List[Int]
    var anchors: List[Int]

    def __init__(out self, var graph: Graph, var shown: List[Int], var spanning: List[Int]):
        self.graph = graph^
        self.shown = shown^
        self.spanning = spanning^
        self.consensus = List[List[UInt8]]()
        self.foreign = List[Int]()
        self.reversed = List[Int]()
        self.anchors = List[Int]()

    def parts(
        deinit self,
        mut graph: Graph,
        mut shown: List[Int],
        mut spanning: List[Int],
        mut consensus: List[List[UInt8]],
        mut foreign: List[Int],
    ):
        """The graph, `shown`, `spanning`, `consensus` and `foreign`, taken apart into those."""
        graph = self.graph^
        shown = self.shown^
        spanning = self.spanning^
        consensus = self.consensus^
        foreign = self.foreign^


struct PoaScratch(Movable):
    """Reusable scratch buffers for `poa`: kernel workspace, topology buffers, pinned-window scratch, and
    one-sided reachability buffers."""

    var row_of: List[Int]
    var scratch: WindowScratch
    var workspace: Workspace
    var topology: Topology
    var topo_in: List[Int32]
    var topo_ready: List[Int]
    var topo_full: List[Int]
    var allowed: List[Bool]
    var bfs_work: List[Int]
    var allowed_mode: Int
    var worker_aligners: List[Aligner]

    def __init__(out self):
        self.row_of = List[Int]()
        self.scratch = WindowScratch()
        self.workspace = Workspace()
        self.topology = Topology()
        self.topo_in = List[Int32]()
        self.topo_ready = List[Int]()
        self.topo_full = List[Int]()
        self.allowed = List[Bool]()
        self.bfs_work = List[Int]()
        self.allowed_mode = -1
        self.worker_aligners = List[Aligner]()

    def trim(mut self, max_bytes: Int = 6 * 1024 * 1024):
        """Releases oversized POA workspace and worker buffers after outlier loci."""
        self.workspace.trim(max_bytes)
        self.scratch.trim(max_bytes)
        self.worker_aligners = List[Aligner]()

    def trim_buffers(mut self, max_bytes: Int = 6 * 1024 * 1024):
        """Cheaply releases only oversized POA workspace and worker buffers."""
        self.workspace.trim(max_bytes)
        self.scratch.trim_buffers(max_bytes)

    def order_of(mut self, graph: Graph) raises -> ref[self.topology.order] List[Int]:
        self.topology.compute_order_only(graph, self.topo_in)
        return self.topology.order

    def _ensure_full_topology(
        mut self, graph: Graph, need_rank: Bool, mut topo_ver: Int, mut weight_ver: Int
    ) raises:
        """Recomputes full-graph topology incrementally within one growing graph: skips Kahn's sort when
        `graph.topology_version` is unchanged and skips `recompute_remaining` when `graph.weight_version` is also
        unchanged."""
        if (
            topo_ver == graph.topology_version
            and len(self.topology.order) == len(graph)
            and (not need_rank or len(self.topology.rank) == len(graph))
        ):
            if weight_ver != graph.weight_version:
                self.topology.recompute_remaining(graph)
                weight_ver = graph.weight_version
            return
        if need_rank:
            self.topology.compute(graph, self.topo_in, self.topo_ready)
        else:
            self.topology.compute_unranked(graph, self.topo_in)
        topo_ver = graph.topology_version
        weight_ver = graph.weight_version

    def align(
        mut self,
        graph: Graph,
        seq: List[UInt8],
        options: PoaOptions,
        mode: Int,
        anchors: List[Int] = List[Int](),
        read_id: Int = -1,
    ) raises -> GraphAlignment:
        """`seq` aligned to `graph` in `mode`, reusing all internal topology and workspace buffers."""
        var topo_ver = -1
        var weight_ver = -1
        return self._align_tracked(graph, seq, options, mode, anchors, read_id, topo_ver, weight_ver)

    def _align_tracked(
        mut self,
        graph: Graph,
        seq: List[UInt8],
        options: PoaOptions,
        mode: Int,
        anchors: List[Int],
        read_id: Int,
        mut topo_ver: Int,
        mut weight_ver: Int,
    ) raises -> GraphAlignment:
        self.row_of.resize(len(graph), -1)
        if len(anchors) > 0 and (mode == PREFIX or mode == SUFFIX):
            var cache_hit = (
                not options.seeded
                and topo_ver == graph.topology_version
                and weight_ver == graph.weight_version
                and self.allowed_mode == mode
                and len(self.allowed) == len(graph)
            )
            if not cache_hit:
                _between_into(graph, anchors, mode, self.allowed, self.bfs_work)
            if options.seeded:
                self._ensure_full_topology(graph, True, topo_ver, weight_ver)
                var found = align_pinned(
                    graph,
                    self.topology,
                    seq,
                    options.scoring,
                    options.band_b,
                    options.band_f,
                    self.row_of,
                    self.scratch,
                    self.workspace,
                    mode,
                    options.threads,
                    read_id,
                    band_max=options.band_max,
                )
                _past_anchor(found, self.allowed)
                return found^
            else:
                if not cache_hit:
                    self.topology.compute_allowed_unranked(graph, self.allowed, self.topo_in)
                    topo_ver = graph.topology_version
                    weight_ver = graph.weight_version
                    self.allowed_mode = mode
                return self.workspace.align(
                    graph,
                    self.topology,
                    self.topology.order,
                    SOURCE,
                    SINK,
                    Span(seq),
                    options.scoring,
                    self.row_of,
                    mode,
                    options.band_b,
                    options.band_f,
                    options.band_max,
                )
        var use_pinned = options.seeded and (mode == GLOBAL or mode == PREFIX or mode == SUFFIX)
        self._ensure_full_topology(graph, use_pinned, topo_ver, weight_ver)
        if use_pinned:
            return align_pinned(
                graph,
                self.topology,
                seq,
                options.scoring,
                options.band_b,
                options.band_f,
                self.row_of,
                self.scratch,
                self.workspace,
                mode,
                options.threads,
                read_id,
                band_max=options.band_max,
            )
        return self.workspace.align(
            graph,
            self.topology,
            self.topology.order,
            SOURCE,
            SINK,
            Span(seq),
            options.scoring,
            self.row_of,
            mode,
            options.band_b,
            options.band_f,
            options.band_max,
        )


def _between_into(graph: Graph, anchors: List[Int], mode: Int, mut allowed: List[Bool], mut work: List[Int]):
    """Writes into `allowed` the nodes a read anchored at one end may align to, reusing `allowed` and `work`."""
    var n = len(graph)
    allowed.resize(n, False)
    for i in range(n):
        allowed[i] = False
    work.clear()
    for p in anchors:
        ref path = graph.paths[p]
        if len(path) == 0:
            continue
        var node = Int(path[len(path) - 1]) if mode == SUFFIX else Int(path[0])
        if not allowed[node]:
            allowed[node] = True
            work.append(node)
    while len(work) > 0:
        var node = work.pop()
        var e = Int(graph.first_in[node]) if mode == SUFFIX else Int(graph.first_out[node])
        while e >= 0:
            var other = Int(graph.edge_from[e]) if mode == SUFFIX else Int(graph.edge_to[e])
            if not allowed[other]:
                allowed[other] = True
                work.append(other)
            e = Int(graph.next_in[e]) if mode == SUFFIX else Int(graph.next_out[e])


def _past_anchor(mut found: GraphAlignment, allowed: List[Bool]):
    for i in range(len(found.nodes)):
        var node = found.nodes[i]
        if node >= 0 and not allowed[node]:
            found.nodes[i] = -1


def _ordered(seqs: List[List[UInt8]], reads: List[Int], order: Int, threads: Int = 1) raises -> List[Int]:
    """`reads` in input order, abPOA's guide order or longest first."""
    if order == GUIDE_ORDER and len(reads) > 1:
        return guide_order_subset(seqs, reads, threads=threads)
    if order == LONGEST_FIRST:
        return _longest_first(seqs, reads)
    return reads.copy()


def _longest_first(seqs: List[List[UInt8]], reads: List[Int]) -> List[Int]:
    """`reads` longest first, then in letter order (`order._before`; identical ones keep their order, being
    interchangeable), so the order, and the consensus built in it, is the same for any input order."""
    var out = List[Int](capacity=len(reads))
    for r in reads:  # insertion: stable, and a region's one-sided reads are few
        var at = len(out)
        out.append(r)
        while at > 0 and _before(seqs[r], seqs[out[at - 1]]):
            out[at] = out[at - 1]
            at -= 1
        out[at] = r
    return out^


def _listed(reads: List[Int]) -> String:
    var out = String()
    for k in range(len(reads)):
        out.write("," if k > 0 else "", reads[k])
    return out^


def _letters(graph: Graph, path: List[Int]) -> List[UInt8]:
    var out = List[UInt8](capacity=len(path))
    for node in path:
        out.append(graph.bases[node])
    return out^
