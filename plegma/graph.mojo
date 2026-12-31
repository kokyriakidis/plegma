"""The partial order graph: one node per letter, nodes aligned to each other grouped into columns, and every
sequence's path through it kept.

A sequence joins by its letters' nodes (`fuse_nodes`, the nodes a graph alignment pairs them with): a letter lands
on its node, or on the node of that letter in the node's column (made if missing); an inserted letter on a node of its
own column. An MSA's rows make a graph directly (`from_msa`).
"""


from std.sys import simd_width_of

from .cigar import GAP


struct Graph(Movable, Sized):
    """Nodes (`bases`, `columns`), weighted edges and the paths of the sequences added so far, in flat arrays:
    a node costs a few 32-bit fields, an edge five.

    Walk a node's out-edges with `var e = graph.first_out[node]`, `while e >= 0`, `e = graph.next_out[e]`
    (in insertion order; `edge_to[e]`, `edge_weight[e]`), its in-edges likewise through `first_in`, `next_in`
    and `edge_from`; a column's nodes through `column_first` and `column_next`."""

    var bases: List[UInt8]
    """Each node's letter, as the sequence spelled it."""
    var columns: List[Int32]
    """Each node's column."""
    var column_first: List[Int32]
    var column_next: List[Int32]
    """The next node in the node's column (-1: the last)."""
    var first_out: List[Int32]
    var last_out: List[Int32]
    var first_in: List[Int32]
    var last_in: List[Int32]
    var out_degree: List[Int32]
    var in_degree: List[Int32]
    var edge_from: List[Int32]
    var edge_to: List[Int32]
    var edge_weight: List[Int32]
    """How many paths take each edge."""
    var next_out: List[Int32]
    var next_in: List[Int32]
    var paths: List[List[Int32]]
    var names: List[String]
    var topology_version: Int
    """Incremented whenever a new node or a new edge is added."""
    var weight_version: Int
    """Incremented whenever any edge is added or incremented."""

    def __init__(out self):
        self.bases = List[UInt8]()
        self.columns = List[Int32]()
        self.column_first = List[Int32]()
        self.column_next = List[Int32]()
        self.first_out = List[Int32]()
        self.last_out = List[Int32]()
        self.first_in = List[Int32]()
        self.last_in = List[Int32]()
        self.out_degree = List[Int32]()
        self.in_degree = List[Int32]()
        self.edge_from = List[Int32]()
        self.edge_to = List[Int32]()
        self.edge_weight = List[Int32]()
        self.next_out = List[Int32]()
        self.next_in = List[Int32]()
        self.paths = List[List[Int32]]()
        self.names = List[String]()
        self.topology_version = 0
        self.weight_version = 0

    def __len__(self) -> Int:
        """The number of nodes."""
        return len(self.bases)

    def column_count(self) -> Int:
        return len(self.column_first)

    def successors(self, node: Int) -> List[Int]:
        """`node`'s successors, in the order their edges were made (a copy: walk `first_out` in hot loops)."""
        var out = List[Int](capacity=Int(self.out_degree[node]))
        var e = Int(self.first_out[node])
        while e >= 0:
            out.append(Int(self.edge_to[e]))
            e = Int(self.next_out[e])
        return out^

    def predecessors(self, node: Int) -> List[Int]:
        """`node`'s predecessors, in the order their edges were made (a copy)."""
        var out = List[Int](capacity=Int(self.in_degree[node]))
        var e = Int(self.first_in[node])
        while e >= 0:
            out.append(Int(self.edge_from[e]))
            e = Int(self.next_in[e])
        return out^

    def _node(mut self, base: UInt8, column: Int) -> Int:
        var node = len(self.bases)
        self.bases.append(base)
        var at = column
        if at < 0:
            at = len(self.column_first)
            self.column_first.append(-1)
        self.columns.append(Int32(at))
        # Appended at the column's head: a column holds at most one node per letter.
        self.column_next.append(self.column_first[at])
        self.column_first[at] = Int32(node)
        self.first_out.append(-1)
        self.last_out.append(-1)
        self.first_in.append(-1)
        self.last_in.append(-1)
        self.out_degree.append(0)
        self.in_degree.append(0)
        return node

    def edge(self, before: Int, after: Int) -> Int:
        """The edge from `before` to `after`, or -1."""
        var e = Int(self.first_out[before])
        while e >= 0:
            if Int(self.edge_to[e]) == after:
                return e
            e = Int(self.next_out[e])
        return -1

    @inline(.always)
    def _append_edge(mut self, before: Int, after: Int):
        var e = Int32(len(self.edge_to))
        self.edge_from.append(Int32(before))
        self.edge_to.append(Int32(after))
        self.edge_weight.append(1)
        self.next_out.append(-1)
        self.next_in.append(-1)
        if self.last_out[before] >= 0:
            self.next_out[Int(self.last_out[before])] = e
        else:
            self.first_out[before] = e
        self.last_out[before] = e
        if self.last_in[after] >= 0:
            self.next_in[Int(self.last_in[after])] = e
        else:
            self.first_in[after] = e
        self.last_in[after] = e
        self.out_degree[before] += 1
        self.in_degree[after] += 1

    @inline(.always)
    def _link(mut self, before: Int, after: Int) -> Bool:
        var e = Int(self.first_out[before])
        while e >= 0:
            if Int(self.edge_to[e]) == after:
                self.edge_weight[e] += 1
                return False
            e = Int(self.next_out[e])
        self._append_edge(before, after)
        return True

    def _on_path(mut self, mut path: List[Int32], node: Int, mut new_edge: Bool):
        if len(path) > 0:
            if self._link(Int(path[len(path) - 1]), node):
                new_edge = True
        path.append(Int32(node))

    def _reserve_nodes(mut self, extra: Int):
        var target = len(self.bases) + extra
        self.bases.reserve(target)
        self.columns.reserve(target)
        self.column_first.reserve(len(self.column_first) + extra)
        self.column_next.reserve(target)
        self.first_out.reserve(target)
        self.last_out.reserve(target)
        self.first_in.reserve(target)
        self.last_in.reserve(target)
        self.out_degree.reserve(target)
        self.in_degree.reserve(target)

    def _reserve_edges(mut self, extra: Int):
        var target = len(self.edge_to) + extra
        self.edge_from.reserve(target)
        self.edge_to.reserve(target)
        self.edge_weight.reserve(target)
        self.next_out.reserve(target)
        self.next_in.reserve(target)

    def add(mut self, name: String, sequence: Span[UInt8, _]) -> Int:
        """Adds `sequence` as a path of new nodes, each its own column; returns the path's index."""
        var n = len(sequence)
        if n > 0:
            self._reserve_nodes(n)
            if n > 1:
                self._reserve_edges(n - 1)
        var path = List[Int32](capacity=n)
        var prev = -1
        for c in sequence:
            var node = self._node(c, -1)
            if prev >= 0:
                self._append_edge(prev, node)
            path.append(Int32(node))
            prev = node
        if n > 0:
            self.topology_version += 1
            if n > 1:
                self.weight_version += 1
        self.paths.append(path^)
        self.names.append(name)
        return len(self.paths) - 1

    def _lands(mut self, node: Int, base: UInt8) -> Int:
        """The node a letter aligned to `node` lands on: `node` itself, or the node of that letter in its
        column, made if missing."""
        if self.bases[node] == base:
            return node
        var column = Int(self.columns[node])
        var m = Int(self.column_first[column])
        while m >= 0:
            if self.bases[m] == base:
                return m
            m = Int(self.column_next[m])
        return self._node(base, column)

    def fuse_nodes(mut self, name: String, sequence: Span[UInt8, _], aligned: List[Int]) -> Int:
        """Adds `sequence`, its letter `j` aligned to node `aligned[j]` (-1: inserted); returns the new path's
        index."""
        var before_nodes = len(self.bases)
        var topo_changed = False
        var path = List[Int32](capacity=len(sequence))
        for j in range(len(sequence)):
            var node = aligned[j]
            self._on_path(
                path, self._lands(node, sequence[j]) if node >= 0 else self._node(sequence[j], -1), topo_changed
            )
        if topo_changed or len(self.bases) != before_nodes:
            self.topology_version += 1
        if len(sequence) > 1:
            self.weight_version += 1
        self.paths.append(path^)
        self.names.append(name)
        return len(self.paths) - 1

    def add_twin_path(mut self, name: String, twin_path: Int) -> Int:
        """Adds a sequence identical to an existing path `twin_path`: increments its edges and appends its node list."""
        var n = len(self.paths[twin_path])
        var topo_changed = False
        var path = List[Int32](capacity=n)
        for j in range(n):
            var node = Int(self.paths[twin_path][j])
            if j > 0 and self._link(Int(path[j - 1]), node):
                topo_changed = True
            path.append(Int32(node))
        if topo_changed:
            self.topology_version += 1
        if n > 1:
            self.weight_version += 1
        self.paths.append(path^)
        self.names.append(name)
        return len(self.paths) - 1

    def topo_order_into(self, mut order: List[Int], mut incoming: List[Int32]) raises:
        """Writes the graph's nodes in Kahn's FIFO topological order into `order`, reusing `incoming`."""
        var count = len(self.bases)
        if count == 0:
            order.clear()
            return
        incoming.resize(unsafe_uninit_length=count)
        order.resize(unsafe_uninit_length=count)
        var in_deg_ptr = self.in_degree.unsafe_ptr()
        var inc_ptr = incoming.unsafe_ptr()
        var ord_ptr = order.unsafe_ptr()
        comptime W = simd_width_of[DType.int32]()
        var tail = 0
        var i = 0
        while i + W <= count:
            var v = in_deg_ptr.unsafe_load[width=W](i)
            var ne1 = v.ne(1)
            if ne1.reduce_or():
                for lane in range(W):
                    if ne1[lane]:
                        var d = v[lane]
                        var idx = i + lane
                        inc_ptr[unsafe_offset=idx] = d
                        if d == 0:
                            ord_ptr[unsafe_offset=tail] = idx
                            tail += 1
            i += W
        while i < count:
            var d = in_deg_ptr[unsafe_offset=i]
            if d != 1:
                inc_ptr[unsafe_offset=i] = d
                if d == 0:
                    ord_ptr[unsafe_offset=tail] = i
                    tail += 1
            i += 1
        var first_out_ptr = self.first_out.unsafe_ptr()
        var edge_to_ptr = self.edge_to.unsafe_ptr()
        var next_out_ptr = self.next_out.unsafe_ptr()
        var head = 0
        while head < tail:
            var node = ord_ptr[unsafe_offset=head]
            head += 1
            var e = Int(first_out_ptr[unsafe_offset=node])
            while e >= 0:
                var s = Int(edge_to_ptr[unsafe_offset=e])
                if in_deg_ptr[unsafe_offset=s] == 1:
                    ord_ptr[unsafe_offset=tail] = s
                    tail += 1
                else:
                    var rem = inc_ptr[unsafe_offset=s] - 1
                    inc_ptr[unsafe_offset=s] = rem
                    if rem == 0:
                        ord_ptr[unsafe_offset=tail] = s
                        tail += 1
                e = Int(next_out_ptr[unsafe_offset=e])
        if tail != count:
            order.shrink(tail)
            raise Error(t"the nodes form a cycle: {count - tail} of {count} unplaced")

    def node_order_into(self, mut rank: List[Int], mut incoming: List[Int32], mut ready: List[Int]) raises:
        """Writes each node's topological rank into `rank`, reusing `incoming` and `ready`."""
        self.topo_order_into(ready, incoming)
        var count = len(ready)
        rank.resize(unsafe_uninit_length=count)
        var ready_ptr = ready.unsafe_ptr()
        var rank_ptr = rank.unsafe_ptr()
        for i in range(count):
            rank_ptr[unsafe_offset=ready_ptr[unsafe_offset=i]] = i

    def node_order(self) raises -> List[Int]:
        """Each node's rank in a topological order of the nodes (Kahn's, FIFO among ready sources)."""
        var rank = List[Int]()
        var incoming = List[Int32]()
        var ready = List[Int]()
        self.node_order_into(rank, incoming, ready)
        return rank^

    @staticmethod
    def from_msa(names: List[String], rows: List[String], skip: Int = -1) raises -> Graph:
        """The graph of an MSA's rows (all but row `skip`): in each column, one node per letter there, the rows'
        paths through them. Raises on rows of different lengths, or fewer names than rows."""
        var graph = Graph()
        if len(rows) == 0:
            return graph^
        if len(names) < len(rows):
            raise Error(t"an MSA of {len(rows)} rows and {len(names)} names")
        var width = rows[0].byte_length()
        for r in range(len(rows)):
            if rows[r].byte_length() != width:
                raise Error(t"MSA row {names[r]} has {rows[r].byte_length()} columns, the first {width}")
        var at = List[Int](length=256, fill=-1)
        var touched = List[Int](capacity=8)
        for c in range(width):
            var column = graph.column_count()
            graph.column_first.append(-1)
            for b in touched:
                at[b] = -1
            touched.clear()
            for r in range(len(rows)):
                if r == skip:
                    continue
                var letter = rows[r].as_bytes()[c]
                if letter != GAP and at[Int(letter)] < 0:
                    at[Int(letter)] = graph._node(letter, column)
                    touched.append(Int(letter))
        for r in range(len(rows)):
            if r == skip:
                continue
            var path = List[Int32]()
            var bytes = rows[r].as_bytes()
            for c in range(width):
                if bytes[c] == GAP:
                    continue
                var landed = Int(graph.column_first[c])
                while landed >= 0 and graph.bases[landed] != bytes[c]:
                    landed = Int(graph.column_next[landed])
                var dummy = False
                graph._on_path(path, landed, dummy)
            graph.paths.append(path^)
            graph.names.append(names[r])
        if len(graph.bases) > 0:
            graph.topology_version += 1
        if len(graph.edge_to) > 0:
            graph.weight_version += 1
        return graph^

    def heaviest_path(self, order: List[Int]) -> List[Int]:
        """abPOA's heaviest bundle over every path: from a virtual source to a virtual sink, each node followed by its
        heaviest out-edge (an edge weighing the paths that take it), the sink's edge weighing the paths that end there
        (so the consensus stops where most sequences do), ties to the heavier rest of the path. `order` holds the
        nodes in topological order."""
        var count = len(self.bases)
        var starts = List[Int](length=count, fill=0)
        var ends = List[Int](length=count, fill=0)
        for path in self.paths:
            if len(path) > 0:
                starts[Int(path[0])] += 1
                ends[Int(path[len(path) - 1])] += 1
        return self._bundle(order, starts, ends, self.edge_weight)

    def heaviest_path_into(
        self,
        order: List[Int],
        mut starts: List[Int],
        mut ends: List[Int],
        mut score: List[Int],
        mut next: List[Int],
        mut out: List[Int],
    ):
        """As `heaviest_path(order)`, writing the path into `out` and reusing `starts`, `ends`, `score`, `next`."""
        var count = len(self.bases)
        starts.resize(count, 0)
        ends.resize(count, 0)
        score.resize(count, 0)
        next.resize(count, -1)
        for i in range(count):
            starts[i] = 0
            ends[i] = 0
            score[i] = 0  # a node outside a partial `order` keeps no score or link from an earlier call
            next[i] = -1
        for path in self.paths:
            if len(path) > 0:
                starts[Int(path[0])] += 1
                ends[Int(path[len(path) - 1])] += 1
        for k in reversed(range(len(order))):
            var node = order[k]
            var best_weight = ends[node] if ends[node] > 0 else -1
            var best_score = 0
            var choice = -1
            var e = Int(self.first_out[node])
            while e >= 0:
                var s = Int(self.edge_to[e])
                var w = Int(self.edge_weight[e])
                if w > 0 and (w > best_weight or (w == best_weight and score[s] >= best_score)):
                    best_weight = w
                    best_score = score[s]
                    choice = s
                e = Int(self.next_out[e])
            next[node] = choice
            score[node] = max(best_weight, 0) + (score[choice] if choice >= 0 else 0)
        var at = -1
        for node in order:
            if starts[node] > 0 and (
                at < 0 or starts[node] > starts[at] or (starts[node] == starts[at] and score[node] > score[at])
            ):
                at = node
        out.clear()
        while at >= 0:
            out.append(at)
            at = next[at]

    def _count_member_weights(
        self, members: List[Int], mut starts: List[Int], mut ends: List[Int], mut weight: List[Int32]
    ) -> Int:
        """The paths `members` counted into `starts`, `ends` and the edges' `weight`; how many have no node."""
        var empty = 0
        for p in members:
            ref path = self.paths[p]
            if len(path) == 0:
                empty += 1
                continue
            starts[Int(path[0])] += 1
            ends[Int(path[len(path) - 1])] += 1
            for k in range(len(path) - 1):
                weight[self.edge(Int(path[k]), Int(path[k + 1]))] += 1
        return empty

    def heaviest_path(self, order: List[Int], members: List[Int], spread: Int = 0) -> List[Int]:
        """`heaviest_path` with only the paths `members` weighing the edges, starts and ends. No node when most
        members have none: a sequence of no letter is a path from the source straight to the sink, and where most are
        that, no sequence is fewer edits from them all. With `spread`, the start voted on over that many nodes along
        the walk (`_spread_vote`), and a member of no node says nothing (reads fixed at one end)."""
        var count = len(self.bases)
        var starts = List[Int](length=count, fill=0)
        var ends = List[Int](length=count, fill=0)
        var weight = List[Int32](length=len(self.edge_to), fill=0)
        var empty = self._count_member_weights(members, starts, ends, weight)
        if spread == 0 and 2 * empty > len(members):
            return List[Int]()
        return self._bundle(order, starts, ends, weight, spread=spread)

    def heaviest_path_spanning(self, order: List[Int], spanning: List[Int], bounded: Bool = True) -> List[Int]:
        """`heaviest_path` from where the paths `spanning` start to where they end, every path weighing the edges:
        the reads anchored at one end only add their votes inside without ending the consensus where they stop.
        `bounded`: never past the last of the paths `spanning` end at, however many reads go on (a read fixed at one
        anchor may run past the other: a local assembler cuts it to the gap's estimated length and a margin);
        otherwise the reads going on past their ends carry the walk on (an assembly from one anchor alone). Where the
        votes tie, the paths `spanning` break the tie: a read on both anchors is the surer of a local assembly (a read
        fixed at one may be a paralog's, sharing that anchor alone); so every edge weighs its paths times one more than
        there are paths, plus its paths of `spanning`. No node when most of the paths `spanning` have none."""
        var count = len(self.bases)
        var num_paths = len(self.paths)
        var starts = List[Int](length=count, fill=0)
        var ends = List[Int](length=count, fill=0)
        var empty = 0
        var scale = num_paths + 1
        for p in spanning:
            ref path = self.paths[p]
            if len(path) > 0:
                starts[Int(path[0])] += 1
                ends[Int(path[len(path) - 1])] += scale + 1
            else:
                empty += 1
        if 2 * empty > len(spanning):
            return List[Int]()
        var use_complement = len(spanning) * 2 > num_paths
        var mask: UInt64 = 0
        var is_spanning = List[Bool]()
        if use_complement:
            if num_paths <= 64:
                for p in spanning:
                    if p < 0 or p >= num_paths:
                        use_complement = False
                        break
                    var bit = UInt64(1) << UInt64(p)
                    if (mask & bit) != 0:
                        use_complement = False
                        break
                    mask |= bit
            else:
                is_spanning.resize(num_paths, False)
                for p in spanning:
                    if p < 0 or p >= num_paths or is_spanning[p]:
                        use_complement = False
                        break
                    is_spanning[p] = True
        # 64 bits: the paths squared pass 32 bits at some 46,000 paths.
        var num_edges = len(self.edge_weight)
        var weight = List[Int64](unsafe_uninit_length=num_edges)
        var weight_scale = Int64(scale + 1) if use_complement else Int64(scale)
        var ew_ptr = self.edge_weight.unsafe_ptr()
        var w_ptr = weight.unsafe_ptr()
        for e in range(num_edges):
            w_ptr[unsafe_offset=e] = Int64(ew_ptr[unsafe_offset=e]) * weight_scale
        if use_complement:
            if len(spanning) < num_paths:
                if num_paths <= 64:
                    for p in range(num_paths):
                        if (mask & (UInt64(1) << UInt64(p))) != 0:
                            continue
                        ref path = self.paths[p]
                        for k in range(len(path) - 1):
                            w_ptr[unsafe_offset=self.edge(Int(path[k]), Int(path[k + 1]))] -= 1
                else:
                    for p in range(num_paths):
                        if is_spanning[p]:
                            continue
                        ref path = self.paths[p]
                        for k in range(len(path) - 1):
                            w_ptr[unsafe_offset=self.edge(Int(path[k]), Int(path[k + 1]))] -= 1
        else:
            for p in spanning:
                ref path = self.paths[p]
                for k in range(len(path) - 1):
                    w_ptr[unsafe_offset=self.edge(Int(path[k]), Int(path[k + 1]))] += 1
        return self._bundle(order, starts, ends, weight, bounded)

    def heaviest_path_backward(self, order: List[Int], members: List[Int], spread: Int = 0) -> List[Int]:
        """`heaviest_path` over the paths `members` walked from the end: from a virtual sink to a virtual source,
        each node preceded by its heaviest in-edge, the source's edge weighing the members that start there (so the
        consensus starts where most of them do). For reads anchored at the graph's end alone; with `spread`, the end
        voted on over that many nodes along the walk (`_spread_vote`)."""
        var count = len(self.bases)
        var starts = List[Int](length=count, fill=0)
        var ends = List[Int](length=count, fill=0)
        var weight = List[Int32](length=len(self.edge_to), fill=0)
        _ = self._count_member_weights(members, starts, ends, weight)
        var score = List[Int](length=count, fill=0)
        var before = List[Int](length=count, fill=-1)
        for node in order:
            var best_weight = starts[node] if starts[node] > 0 else -1
            var best_score = 0
            var choice = -1
            var e = Int(self.first_in[node])
            while e >= 0:
                var p = Int(self.edge_from[e])
                var w = Int(weight[e])
                if w > 0 and (w > best_weight or (w == best_weight and score[p] >= best_score)):
                    best_weight = w
                    best_score = score[p]
                    choice = p
                e = Int(self.next_in[e])
            before[node] = choice
            score[node] = max(best_weight, 0) + (score[choice] if choice >= 0 else 0)
        var at = -1
        if spread > 0:
            at = _spread_vote(order, ends, score, before, spread, True)
        else:
            for k in reversed(range(len(order))):
                var node = order[k]
                if ends[node] > 0 and (
                    at < 0 or ends[node] > ends[at] or (ends[node] == ends[at] and score[node] > score[at])
                ):
                    at = node
        var path = List[Int]()
        while at >= 0:
            path.append(at)
            at = before[at]
        path.reverse()
        return path^

    def _bundle[
        dt: DType
    ](
        self,
        order: List[Int],
        starts: List[Int],
        ends: List[Int],
        weight: List[Scalar[dt]],
        bounded: Bool = False,
        spread: Int = 0,
    ) -> List[Int]:
        var count = len(self.bases)
        var score = List[Int](length=count, fill=0)
        var next = List[Int](length=count, fill=-1)
        # `bounded`: only nodes an end can still be reached from (all of them otherwise).
        var reaches = List[Bool](length=count, fill=not bounded)
        for k in reversed(range(len(order))):
            var node = order[k]
            var best_weight = ends[node] if ends[node] > 0 else -1
            var best_score = 0
            var choice = -1
            if ends[node] > 0:
                reaches[node] = True
            var e = Int(self.first_out[node])
            while e >= 0:
                var s = Int(self.edge_to[e])
                var w = Int(weight[e])
                if reaches[s]:
                    reaches[node] = True
                else:
                    w = 0
                if w > 0 and (w > best_weight or (w == best_weight and score[s] >= best_score)):
                    best_weight = w
                    best_score = score[s]
                    choice = s
                e = Int(self.next_out[e])
            next[node] = choice
            score[node] = max(best_weight, 0) + (score[choice] if choice >= 0 else 0)
        var at = -1
        if spread > 0:
            at = _spread_vote(order, starts, score, next, spread, False)
        else:
            for node in order:
                if starts[node] > 0 and (
                    at < 0 or starts[node] > starts[at] or (starts[node] == starts[at] and score[node] > score[at])
                ):
                    at = node
        var path = List[Int]()
        while at >= 0:
            path.append(at)
            at = next[at]
        return path^

    def column_order(self) raises -> List[Int]:
        """Each column's place left to right: a topological order of the columns (Kahn's), of those ready the one made
        first, so where no path orders two columns they keep the order they were made in (`from_msa`'s, an MSA's)."""
        var count = self.column_count()
        var incoming = List[Int32](length=count, fill=0)
        for e in range(len(self.edge_to)):
            incoming[Int(self.columns[Int(self.edge_to[e])])] += 1
        var ready = List[Int]()  # a min-heap of column ids
        for c in range(count):
            if incoming[c] == 0:
                _heap_push(ready, c)
        var place = List[Int](length=count, fill=-1)
        var next = 0
        while len(ready) > 0:
            var c = _heap_pop(ready)
            place[c] = next
            next += 1
            var m = Int(self.column_first[c])
            while m >= 0:
                var e = Int(self.first_out[m])
                while e >= 0:
                    var b = Int(self.columns[Int(self.edge_to[e])])
                    incoming[b] -= 1
                    if incoming[b] == 0:
                        _heap_push(ready, b)
                    e = Int(self.next_out[e])
                m = Int(self.column_next[m])
        if next != count:
            raise Error(t"the columns form a cycle: {count - next} of {count} unplaced")
        return place^

    def msa(self) raises -> List[String]:
        """Every path as a row of one length, `-` in the columns it skips."""
        var place = self.column_order()
        var rows = List[String]()
        for path in self.paths:
            var row = List[UInt8](length=self.column_count(), fill=GAP)
            for node in path:
                row[place[Int(self.columns[Int(node)])]] = self.bases[Int(node)]
            rows.append(String(unsafe_from_utf8=row))
        return rows^


def _heap_push(mut heap: List[Int], value: Int):
    """`value` into the binary min-heap `heap`."""
    heap.append(value)
    var at = len(heap) - 1
    while at > 0 and heap[(at - 1) // 2] > heap[at]:
        heap.swap_elements(at, (at - 1) // 2)
        at = (at - 1) // 2


def _heap_pop(mut heap: List[Int]) -> Int:
    """The least value of the non-empty binary min-heap `heap`, taken out."""
    var least = heap[0]
    var last = heap.pop()
    if len(heap) > 0:
        heap[0] = last
        var at = 0
        while True:
            var low = at
            for child in [2 * at + 1, 2 * at + 2]:
                if child < len(heap) and heap[child] < heap[low]:
                    low = child
            if low == at:
                break
            heap.swap_elements(at, low)
            at = low
    return least


def _spread_vote(
    order: List[Int], votes: List[Int], score: List[Int], step: List[Int], spread: Int, backward: Bool
) -> Int:
    """Where a heaviest walk starts (or, `backward`, ends) when the reads' own starts (`votes`, per node) spread over
    a few nodes: each node a read starts at heads a run of `spread` nodes along the walk (`step`: each node's next,
    or its previous `backward`), the run holding the most starts wins (of two as many, the heavier walk, `score`),
    and the walk starts at its median start. Node by node, a few reads sharing one start outvoted many whose
    anchored ends differ by a letter or a few (where they were cut, or their errors there)."""
    var best = -1
    var best_votes = 0
    var count = len(order)
    for idx in range(count):
        var node = order[count - 1 - idx] if backward else order[idx]
        if votes[node] == 0:
            continue
        var total = 0
        var at = node
        var k = 0
        while at >= 0 and k < spread:
            total += votes[at]
            at = step[at]
            k += 1
        if best < 0 or total > best_votes or (total == best_votes and score[node] > score[best]):
            best = node
            best_votes = total
    if best < 0:
        return -1
    var seen = 0
    var at = best
    while at >= 0:
        seen += votes[at]
        if 2 * seen >= best_votes:
            return at
        at = step[at]
    return best
