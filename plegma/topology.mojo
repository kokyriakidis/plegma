"""Graph topological order and heaviest remaining path lengths (`Topology`), with reusable in-place computation."""

from std.memory import unsafe_memset

from .graph import Graph


def _fill_rank(mut rank: List[Int], full_order: List[Int]):
    var n = len(full_order)
    rank.resize(unsafe_uninit_length=n)
    var ord_ptr = full_order.unsafe_ptr()
    var rank_ptr = rank.unsafe_ptr()
    for r in range(n):
        rank_ptr[unsafe_offset=ord_ptr[unsafe_offset=r]] = r


struct Topology(Movable):
    """The graph's nodes in topological order, each node's rank, and the length of its remaining path along
    the heaviest out-edges (abPOA's band diagonal); or the same over a part of the graph (`allowed`)."""

    var order: List[Int]
    var rank: List[Int]
    var remaining: List[Int]

    def __init__(out self):
        self.order = List[Int]()
        self.rank = List[Int]()
        self.remaining = List[Int]()

    def compute_order_only(mut self, graph: Graph, mut incoming: List[Int32]) raises:
        """Recomputes topological `order` in-place without populating `rank` or `remaining`."""
        self.rank.clear()
        graph.topo_order_into(self.order, incoming)

    def compute_order(mut self, graph: Graph, mut incoming: List[Int32], mut ready: List[Int]) raises:
        """Recomputes topological `order` and `rank` in-place without computing `remaining`."""
        graph.topo_order_into(self.order, incoming)
        _fill_rank(self.rank, self.order)

    def compute_unranked(mut self, graph: Graph, mut incoming: List[Int32]) raises:
        """Recomputes topological `order` and `remaining` in-place without populating `rank`."""
        self.rank.clear()
        graph.topo_order_into(self.order, incoming)
        self.recompute_remaining(graph)

    def compute(mut self, graph: Graph, mut incoming: List[Int32], mut ready: List[Int]) raises:
        """Recomputes topological order, rank, and remaining path lengths in-place."""
        self.compute_order(graph, incoming, ready)
        self.recompute_remaining(graph)

    def recompute_remaining(mut self, graph: Graph):
        """Recomputes heaviest remaining path lengths in-place, reusing the existing full `self.order`."""
        var n = len(self.order)
        debug_assert(n == len(graph), "recompute_remaining requires a full topological order")
        self.remaining.resize(unsafe_uninit_length=n)
        var ord_ptr = self.order.unsafe_ptr()
        var rem_ptr = self.remaining.unsafe_ptr()
        var first_out_ptr = graph.first_out.unsafe_ptr()
        var edge_to_ptr = graph.edge_to.unsafe_ptr()
        var edge_weight_ptr = graph.edge_weight.unsafe_ptr()
        var next_out_ptr = graph.next_out.unsafe_ptr()
        var r = n - 1
        while r >= 0:
            var node = ord_ptr[unsafe_offset=r]
            var e = Int(first_out_ptr[unsafe_offset=node])
            if e < 0:
                rem_ptr[unsafe_offset=node] = 0
            else:
                var next_e = Int(next_out_ptr[unsafe_offset=e])
                var rem = rem_ptr[unsafe_offset=Int(edge_to_ptr[unsafe_offset=e])] + 1
                if next_e >= 0:
                    var best_weight = edge_weight_ptr[unsafe_offset=e]
                    e = next_e
                    while e >= 0:
                        var s = Int(edge_to_ptr[unsafe_offset=e])
                        var weight = edge_weight_ptr[unsafe_offset=e]
                        var cand = rem_ptr[unsafe_offset=s] + 1
                        if weight > best_weight or (weight == best_weight and cand > rem):
                            best_weight = weight
                            rem = cand
                        e = Int(next_out_ptr[unsafe_offset=e])
                rem_ptr[unsafe_offset=node] = rem
            r -= 1

    def _compute_remaining_allowed(mut self, graph: Graph, allowed: List[Bool]):
        var ord_ptr = self.order.unsafe_ptr()
        var allow_ptr = allowed.unsafe_ptr()
        var rem_ptr = self.remaining.unsafe_ptr()
        var first_out_ptr = graph.first_out.unsafe_ptr()
        var edge_to_ptr = graph.edge_to.unsafe_ptr()
        var edge_weight_ptr = graph.edge_weight.unsafe_ptr()
        var next_out_ptr = graph.next_out.unsafe_ptr()
        var r = len(self.order) - 1
        while r >= 0:
            var node = ord_ptr[unsafe_offset=r]
            var rem = 0
            var best_weight = Int32(-1)
            var e = Int(first_out_ptr[unsafe_offset=node])
            while e >= 0:
                var s = Int(edge_to_ptr[unsafe_offset=e])
                if allow_ptr[unsafe_offset=s]:
                    var weight = edge_weight_ptr[unsafe_offset=e]
                    var cand = rem_ptr[unsafe_offset=s] + 1
                    if weight > best_weight or (weight == best_weight and cand > rem):
                        best_weight = weight
                        rem = cand
                e = Int(next_out_ptr[unsafe_offset=e])
            rem_ptr[unsafe_offset=node] = rem
            r -= 1

    def compute_allowed_unranked(
        mut self,
        graph: Graph,
        allowed: List[Bool],
        mut incoming: List[Int32],
    ) raises:
        """Recomputes topological order and remaining path lengths over `allowed` nodes without `rank`."""
        debug_assert(len(allowed) == len(graph), "compute_allowed_unranked requires a full node mask")
        self.rank.clear()
        graph.topo_order_into(self.order, incoming)
        var n = len(self.order)
        var ord_ptr = self.order.unsafe_ptr()
        var allow_ptr = allowed.unsafe_ptr()
        var i = 0
        while i < n and allow_ptr[unsafe_offset=ord_ptr[unsafe_offset=i]]:
            i += 1
        if i == n:
            self.recompute_remaining(graph)
            return
        var out_len = i
        i += 1
        while i < n:
            var node = ord_ptr[unsafe_offset=i]
            if allow_ptr[unsafe_offset=node]:
                ord_ptr[unsafe_offset=out_len] = node
                out_len += 1
            i += 1
        self.order.shrink(out_len)
        self.remaining.resize(unsafe_uninit_length=n)
        self._compute_remaining_allowed(graph, allowed)

    def compute_allowed(
        mut self,
        graph: Graph,
        allowed: List[Bool],
        mut incoming: List[Int32],
        mut ready: List[Int],
        mut full: List[Int],
    ) raises:
        """Recomputes topological order over `allowed` nodes in-place."""
        debug_assert(len(allowed) == len(graph), "compute_allowed requires a full node mask")
        graph.topo_order_into(full, incoming)
        _fill_rank(self.rank, full)
        var n = len(full)
        self.order.resize(unsafe_uninit_length=n)
        var full_ptr = full.unsafe_ptr()
        var allow_ptr = allowed.unsafe_ptr()
        var ord_ptr = self.order.unsafe_ptr()
        var out_len = 0
        for i in range(n):
            var node = full_ptr[unsafe_offset=i]
            if allow_ptr[unsafe_offset=node]:
                ord_ptr[unsafe_offset=out_len] = node
                out_len += 1
        self.order.shrink(out_len)
        self.remaining.resize(unsafe_uninit_length=n)
        if out_len == n:
            self.recompute_remaining(graph)
            return
        if n > 0:
            unsafe_memset(self.remaining.unsafe_ptr(), 0, n)
        self._compute_remaining_allowed(graph, allowed)

    def __init__(out self, graph: Graph) raises:
        self.order = List[Int]()
        self.rank = List[Int]()
        self.remaining = List[Int]()
        var incoming = List[Int32]()
        var ready = List[Int]()
        self.compute(graph, incoming, ready)

    def __init__(out self, graph: Graph, allowed: List[Bool]) raises:
        """Over the nodes `allowed` alone: they in topological order (`order`), and each one's remaining path
        through them alone; every node's rank in the whole graph."""
        self.order = List[Int]()
        self.rank = List[Int]()
        self.remaining = List[Int]()
        var incoming = List[Int32]()
        var ready = List[Int]()
        var full = List[Int]()
        self.compute_allowed(graph, allowed, incoming, ready, full)
