"""What polishing aligns: each read aligned to the consensus (`_Realigned`, `_Paths`: karan at unit costs, a read
anchored at one end as it is anchored, `past_the_end`), its forward and backward edit distance matrices in a
band around that alignment (`_Bands`, `_forward_column`, `_backward_column`), reusable scratch buffers
(`PolishScratch`), the consensus cut into segments outside tandem repeats (`RepeatMask`, `_segments`), and the
repeat periods a whole unit is edited by (`_periods`)."""

from std.atomic import Atomic
from std.math import iota
from std.memory import stack_allocation, unsafe_memset
from std.sys import simd_width_of

from karan import Aligner, Alignment, Costs, Mode, Ties
from karan.common import spread, thread_count

from .alphabet import base_code, encode_base
from .kernel import INSIDE, LEFT, RIGHT

comptime BAND = 24
"""Read letters either side of a sequence's alignment path that its forward and backward matrices span, and so the
longest repeat unit polishing edits whole (`MAX_PERIOD`)."""
comptime SEGMENT = 64
"""Consensus letters a segment spans at least."""
comptime APART = 64
"""Edits one round takes in a segment are at least this many letters apart."""
comptime REPEAT_K = 12
comptime REPEAT_DISTANCE = 500
"""No segment boundary within a k-mer of a tandem repeat (a 12-mer recurring within 500 letters)."""
comptime INF = Int32(1 << 28)
comptime SLOTS = 9
"""Per consensus position: insert A, C, G or T before it, delete it, substitute A, C, G or T for it."""
comptime OUTLIER = 0.3
"""A sequence more than this share edits (over the longer of the two spans its alignment covers) takes no part in
polishing."""
comptime MIN_OUTLIER_SPAN = 20
"""Minimum span floor for outlier filtering so 1-6 bp variants or empty reads on tiny windows are never dropped."""
comptime SHORT_INDEL_OUTLIER_SPAN = 50
"""Maximum aligned span for retaining `BOTH`-anchored reads whose edits are nearly pure length differences (STRs)."""
comptime SHORT_INDEL_MAX_EXCESS = 1
"""Maximum non-length edits (`cost - abs(r_span - q_span)`) allowed by the short-window pure-indel outlier guard."""
comptime MAX_KEEP_ALL_SPAN = 200
"""Maximum initial consensus length for keeping a majority of BOTH-anchored reads that exceed `OUTLIER`; prevents
disabling outlier filtering on multi-kb noisy repeat arrays."""
comptime TIE_RUN = 4
"""Runs of one letter at least this long take the longer length of a tie (`_lengthen_ties`)."""
comptime MAX_PERIOD = BAND
"""Repeat units up to this long are deleted or copied whole."""


@inline(.always)
def _code(letter: UInt8) -> Int:
    """A, C, G and T as 0..3 (upper or lower case); 4 for anything else."""
    return base_code(letter)


struct _Realigned(Movable):
    """The sequences' alignments to one consensus, as `_Paths.fill` found them. A fill against the same consensus
    takes them as they are (an alignment depends on its two sequences alone), and a sequence with the letters and
    anchor of one before it takes that one's (`same_as`): the likelihood rounds mostly start on the consensus the
    edit rounds end on, and the runs on theirs, two thirds of the letters polishing aligned."""

    var consensus: List[UInt8]
    var found: List[Optional[Alignment]]
    """Per sequence, its alignment to `consensus`, once found."""
    var same_as: List[Int]
    """Per sequence, the first member with its letters and anchor (itself if none before it)."""

    def __init__(out self, var same_as: List[Int]):
        self.consensus = List[UInt8]()
        self.found = List[Optional[Alignment]]()
        self.same_as = same_as^

    def on(mut self, consensus: List[UInt8]):
        """The alignments kept to `consensus`: those to another forgotten."""
        if len(self.found) == len(self.same_as) and self.consensus == consensus:
            return
        self.consensus = consensus.copy()
        self.found = List[Optional[Alignment]](length=len(self.same_as), fill=None)


@inline(.always)
def _lcp(a: ImmPointer[UInt8, _], b: ImmPointer[UInt8, _], n: Int) -> Int:
    """Longest common prefix of `a[0:n]` and `b[0:n]` using portable SIMD compares."""
    comptime W = simd_width_of[DType.uint8]()
    var i = 0
    while i + W <= n:
        var diff = a.unsafe_offset(i).unsafe_load[width=W]().ne(b.unsafe_offset(i).unsafe_load[width=W]())
        if diff.reduce_or():
            while a[unsafe_offset=i] == b[unsafe_offset=i]:
                i += 1
            return i
        i += W
    while i < n and a[unsafe_offset=i] == b[unsafe_offset=i]:
        i += 1
    return i


@inline(.always)
def _lcs(a: ImmPointer[UInt8, _], a_end: Int, b: ImmPointer[UInt8, _], b_end: Int, max_len: Int) -> Int:
    """Longest common suffix of `a[a_end - max_len : a_end]` and `b[b_end - max_len : b_end]`."""
    comptime W = simd_width_of[DType.uint8]()
    var q = 0
    while q + W <= max_len:
        var va = a.unsafe_offset(a_end - q - W).unsafe_load[width=W]()
        var vb = b.unsafe_offset(b_end - q - W).unsafe_load[width=W]()
        if va.ne(vb).reduce_or():
            while a[unsafe_offset=a_end - 1 - q] == b[unsafe_offset=b_end - 1 - q]:
                q += 1
            return q
        q += W
    while q < max_len and a[unsafe_offset=a_end - 1 - q] == b[unsafe_offset=b_end - 1 - q]:
        q += 1
    return q


@inline(.always)
def _eq_bytes(a: ImmPointer[UInt8, _], b: ImmPointer[UInt8, _], n: Int) -> Bool:
    """Whether `a[0:n]` and `b[0:n]` are byte-identical."""
    comptime W = simd_width_of[DType.uint8]()
    var i = 0
    while i + W <= n:
        if a.unsafe_offset(i).unsafe_load[width=W]().ne(b.unsafe_offset(i).unsafe_load[width=W]()).reduce_or():
            return False
        i += W
    while i < n:
        if a[unsafe_offset=i] != b[unsafe_offset=i]:
            return False
        i += 1
    return True


@inline(.always)
def _write_cigar_run(buf: MutPointer[UInt8, _], mut pos: Int, length: Int, op: UInt8):
    if length <= 0:
        return
    var digits = 1
    var power = 10
    while power <= length:
        digits += 1
        power *= 10
    var rest = length
    for place in range(digits - 1, -1, -1):
        buf[unsafe_offset=pos + place] = UInt8(ord("0") + rest % 10)
        rest //= 10
    buf[unsafe_offset=pos + digits] = op
    pos += digits + 1


@inline(.always)
def _cigar_run(length: Int, op: UInt8) -> String:
    if length <= 0:
        return String()
    var buf = stack_allocation[48, UInt8]()
    var pos = 0
    _write_cigar_run(buf, pos, length, op)
    return String(StringSpan(unsafe_from_utf8=Span(unsafe_ptr=buf, length=pos)))


@inline(.always)
def _cigar_1edit(left_eq: Int, op: UInt8, right_eq: Int) -> String:
    var buf = stack_allocation[48, UInt8]()
    var pos = 0
    _write_cigar_run(buf, pos, left_eq, UInt8(ord("=")))
    buf[unsafe_offset=pos] = UInt8(ord("1"))
    buf[unsafe_offset=pos + 1] = op
    pos += 2
    _write_cigar_run(buf, pos, right_eq, UInt8(ord("=")))
    return String(StringSpan(unsafe_from_utf8=Span(unsafe_ptr=buf, length=pos)))


def _try_align_edit_left(reference: List[UInt8], query: List[UInt8], mode: Mode) -> Optional[Alignment]:
    """O(n) exact-match (`cost == 0`) and 1-edit (`cost == 1`) fast path for `Costs.edit(), mode, ties=Ties.LEFT`
    on `GLOBAL`, `PREFIX`, and `SUFFIX` (returns `None` when `cost >= 2` or for other modes)."""
    var m = len(reference)
    var n = len(query)
    var rp = reference.unsafe_ptr()
    var qp = query.unsafe_ptr()

    if mode == Mode.GLOBAL:
        if m == 0:
            return Alignment(n, -n, _cigar_run(n, UInt8(ord("I"))), 0, 0, 0, n)
        if n == 0:
            return Alignment(m, -m, _cigar_run(m, UInt8(ord("D"))), 0, m, 0, 0)
        var diff = m - n
        if diff == 0:
            var p = _lcp(rp, qp, m)
            if p == m:
                return Alignment(0, 0, _cigar_run(m, UInt8(ord("="))), 0, m, 0, m)
            if _eq_bytes(rp.unsafe_offset(p + 1), qp.unsafe_offset(p + 1), m - p - 1):
                return Alignment(1, -1, _cigar_1edit(p, UInt8(ord("X")), m - p - 1), 0, m, 0, m)
        elif diff == 1:
            var p = _lcp(rp, qp, n)
            if _eq_bytes(rp.unsafe_offset(p + 1), qp.unsafe_offset(p), n - p):
                var d = p
                while d > 0 and rp[unsafe_offset=d - 1] == rp[unsafe_offset=d]:
                    d -= 1
                return Alignment(1, -1, _cigar_1edit(d, UInt8(ord("D")), n - d), 0, m, 0, n)
        elif diff == -1:
            var p = _lcp(rp, qp, m)
            if _eq_bytes(rp.unsafe_offset(p), qp.unsafe_offset(p + 1), m - p):
                var d = p
                while d > 0 and qp[unsafe_offset=d - 1] == qp[unsafe_offset=d]:
                    d -= 1
                return Alignment(1, -1, _cigar_1edit(d, UInt8(ord("I")), m - d), 0, m, 0, n)
        return None

    if mode == Mode.PREFIX:
        if n == 0:
            return Alignment(0, 0, String(), 0, 0, 0, 0)
        if m == 0:
            return Alignment(n, -n, _cigar_run(n, UInt8(ord("I"))), 0, 0, 0, n)
        if m >= n:
            var p = _lcp(rp, qp, n)
            if p == n:
                return Alignment(0, 0, _cigar_run(n, UInt8(ord("="))), 0, n, 0, n)
            # Ties.LEFT chooses the largest reference_end among equal-cost prefixes: n + 1, then n, then n - 1.
            if m > n and _eq_bytes(rp.unsafe_offset(p + 1), qp.unsafe_offset(p), n - p):
                var d = p
                while d > 0 and rp[unsafe_offset=d - 1] == rp[unsafe_offset=d]:
                    d -= 1
                return Alignment(1, -1, _cigar_1edit(d, UInt8(ord("D")), n - d), 0, n + 1, 0, n)
            if _eq_bytes(rp.unsafe_offset(p + 1), qp.unsafe_offset(p + 1), n - p - 1):
                return Alignment(1, -1, _cigar_1edit(p, UInt8(ord("X")), n - p - 1), 0, n, 0, n)
            if _eq_bytes(rp.unsafe_offset(p), qp.unsafe_offset(p + 1), n - 1 - p):
                var d = p
                while d > 0 and qp[unsafe_offset=d - 1] == qp[unsafe_offset=d]:
                    d -= 1
                return Alignment(1, -1, _cigar_1edit(d, UInt8(ord("I")), n - 1 - d), 0, n - 1, 0, n)
        elif m == n - 1:
            var p = _lcp(rp, qp, m)
            if _eq_bytes(rp.unsafe_offset(p), qp.unsafe_offset(p + 1), m - p):
                var d = p
                while d > 0 and qp[unsafe_offset=d - 1] == qp[unsafe_offset=d]:
                    d -= 1
                return Alignment(1, -1, _cigar_1edit(d, UInt8(ord("I")), m - d), 0, m, 0, n)
        return None

    if mode == Mode.SUFFIX:
        if n == 0:
            return Alignment(0, 0, String(), m, m, 0, 0)
        if m == 0:
            return Alignment(n, -n, _cigar_run(n, UInt8(ord("I"))), 0, 0, 0, n)
        if m >= n:
            var q = _lcs(rp, m, qp, n, n)
            if q == n:
                return Alignment(0, 0, _cigar_run(n, UInt8(ord("="))), m - n, m, 0, n)
            # Ties.LEFT chooses the largest reference_start (shortest suffix) among equal-cost suffixes:
            # length n - 1, then n, then n + 1. Because q is maximal, the resulting indel position is already leftmost.
            if _eq_bytes(rp.unsafe_offset(m - n + 1), qp, n - 1 - q):
                return Alignment(1, -1, _cigar_1edit(n - 1 - q, UInt8(ord("I")), q), m - n + 1, m, 0, n)
            if _eq_bytes(rp.unsafe_offset(m - n), qp, n - 1 - q):
                return Alignment(1, -1, _cigar_1edit(n - 1 - q, UInt8(ord("X")), q), m - n, m, 0, n)
            if m > n and _eq_bytes(rp.unsafe_offset(m - n - 1), qp, n - q):
                return Alignment(1, -1, _cigar_1edit(n - q, UInt8(ord("D")), q), m - n - 1, m, 0, n)
        elif m == n - 1:
            var q = _lcs(rp, m, qp, n, m)
            if _eq_bytes(rp, qp, m - q):
                return Alignment(1, -1, _cigar_1edit(m - q, UInt8(ord("I")), q), 0, m, 0, n)
        return None

    return None


def _align_edit_left(mut aligner: Aligner, reference: List[UInt8], query: List[UInt8], mode: Mode) raises -> Alignment:
    """`aligner.align(Span(reference), Span(query), Costs.edit(), mode, ties=Ties.LEFT)` with O(n) 0/1-edit fast path."""
    var fast = _try_align_edit_left(reference, query, mode)
    if fast:
        return fast.take()
    return aligner.align(Span(reference), Span(query), Costs.edit(), mode, ties=Ties.LEFT)


def _flip_past_the_end(turned: Alignment) -> Alignment:
    """Swaps reference/query spans and I/D CIGAR ops for an alignment of `seq` against `consensus`."""
    var cigar = List[UInt8](capacity=turned.cigar.byte_length())
    comptime INSERTED = UInt8(ord("I"))
    comptime DELETED = UInt8(ord("D"))
    for c in turned.cigar.as_bytes():
        cigar.append(DELETED if c == INSERTED else (INSERTED if c == DELETED else c))
    return Alignment(
        turned.cost,
        turned.score,
        String(unsafe_from_utf8=cigar),
        turned.query_start,
        turned.query_end,
        turned.reference_start,
        turned.reference_end,
    )


def _align_one(mut aligner: Aligner, consensus: List[UInt8], seq: List[UInt8], anchor: Int) raises -> Alignment:
    """Aligns one read to `consensus` at unit costs according to its `anchor`: whole (`BOTH`), from its start
    (`LEFT`), to its end (`RIGHT`), or anywhere inside it (`INSIDE`), as `placement._mode` places it."""
    var mode = Mode.GLOBAL
    match anchor:
        case == LEFT:
            mode = Mode.PREFIX
        case == RIGHT:
            mode = Mode.SUFFIX
        case == INSIDE:
            mode = Mode.INFIX
        case _:
            pass
    if anchor == LEFT or anchor == RIGHT:
        var m = len(consensus)
        var n = len(seq)
        if m < n:
            var overhang = _try_align_edit_left(seq, consensus, mode)
            if overhang:
                var turned = overhang.take()
                if turned.cost < n - m:
                    return _flip_past_the_end(turned)
                # Here m == n - 1 and turned.cost == 1: direct wins ties (cost 1), overhang wins if direct >= 2.
                var direct = _try_align_edit_left(consensus, seq, mode)
                if direct:
                    return direct.take()
                return _flip_past_the_end(turned)
            var direct = _try_align_edit_left(consensus, seq, mode)
            if direct:
                return direct.take()
        else:
            var direct = _try_align_edit_left(consensus, seq, mode)
            if direct:
                # For m >= n, cost <= 1 cannot be strictly beaten by past_the_end (cost 0 requires consensus == seq).
                return direct.take()
    else:
        var direct = _try_align_edit_left(consensus, seq, mode)
        if direct:
            return direct.take()
    var aligned = aligner.align(Span(consensus), Span(seq), Costs.edit(), mode, ties=Ties.LEFT)
    # Every consensus letter the read lacks costs the other way at least one: tried only where that could still win.
    if (anchor == LEFT or anchor == RIGHT) and len(consensus) - len(seq) < aligned.cost:
        var other = past_the_end(aligner, consensus, seq, anchor == LEFT)
        if other.cost < aligned.cost:
            aligned = other^
    return aligned^


struct _Paths(Movable):
    """Every sequence's alignment to the consensus: at consensus boundary i (before letter i), sequence k's path
    enters at read offset `enter[k * stride + i]` and leaves at `leave[k * stride + i]`, the letters between
    inserted before letter i."""

    var enter: List[Int32]
    var leave: List[Int32]
    var discord: List[Int32]
    """Per consensus boundary i: how many sequences insert before letter i, or delete or substitute it."""
    var cover: List[Int32]
    """Per consensus boundary i: how many sequences' alignments span it (a read anchored at one end spans a part)."""
    var span_start: List[Int]
    var span_end: List[Int]
    """Per sequence: the consensus boundaries its alignment spans, span_start ..= span_end."""
    var spanned: Int
    """The consensus letters the sequences' alignments span, summed."""
    var total: Int
    var stride: Int
    var matched: Int
    var substituted: Int
    var inserted: Int
    var deleted: Int
    """The alignments' letters of each kind, summed over the sequences."""
    var copying: Int
    """Inserted letters the same as a consensus letter beside them."""
    var copying_del: Int
    """Deleted consensus letters the same as a consensus letter beside them."""
    var worker_aligners: List[Aligner]
    var uniq_first: List[Int]
    var uniq_k: List[Int]
    var uniq_weight: List[Int]
    var member_to_uniq: List[Int]
    var seen_uniq: List[Int]
    var missing: List[Int]
    var align_order: List[UInt64]
    var align_results: List[Optional[Alignment]]
    var align_failed: List[Bool]
    var w_discord: List[Int32]
    var w_cover: List[Int32]
    var w_stats: List[Int]

    def __init__(out self):
        self.enter = List[Int32]()
        self.leave = List[Int32]()
        self.discord = List[Int32]()
        self.cover = List[Int32]()
        self.span_start = List[Int]()
        self.span_end = List[Int]()
        self.spanned = 0
        self.total = 0
        self.stride = 0
        self.matched = 0
        self.substituted = 0
        self.inserted = 0
        self.deleted = 0
        self.copying = 0
        self.copying_del = 0
        self.worker_aligners = List[Aligner]()
        self.uniq_first = List[Int]()
        self.uniq_k = List[Int]()
        self.uniq_weight = List[Int]()
        self.member_to_uniq = List[Int]()
        self.seen_uniq = List[Int]()
        self.missing = List[Int]()
        self.align_order = List[UInt64]()
        self.align_results = List[Optional[Alignment]]()
        self.align_failed = List[Bool]()
        self.w_discord = List[Int32]()
        self.w_cover = List[Int32]()
        self.w_stats = List[Int]()

    def fill(
        mut self,
        mut aligner: Aligner,
        mut realigned: _Realigned,
        consensus: List[UInt8],
        sequences: List[List[UInt8]],
        members: List[Int],
        anchors: List[Int],
        weights: List[Int] = List[Int](),
        threads: Int = 1,
    ) raises:
        """Every member aligned to the consensus: whole (`anchors` empty, or `BOTH`), or, a read anchored at one end,
        against a prefix (`LEFT`) or a suffix (`RIGHT`) of it. A path outside its alignment's span stays at its
        read's start before it and its end after it. The alignments come from `realigned` where it holds them."""
        realigned.on(consensus)
        var length = len(consensus)
        self.stride = length + 1
        var count = len(members)
        self.enter.resize(count * self.stride, 0)
        self.leave.resize(count * self.stride, 0)
        self.discord.resize(self.stride, 0)
        self.cover.resize(self.stride, 0)
        self.span_start.resize(count, 0)
        self.span_end.resize(count, 0)
        self.spanned = 0
        for i in range(self.stride):
            self.discord[i] = 0
            self.cover[i] = 0
        self.total = 0
        self.matched = 0
        self.substituted = 0
        self.inserted = 0
        self.deleted = 0
        self.copying = 0
        self.copying_del = 0

        self._collect_unique_members(realigned, sequences, members, weights)
        self._align_missing(aligner, realigned, consensus, sequences, anchors, threads)
        self._unpack(realigned, consensus, sequences, threads)
        self._copy_duplicate_paths(count)

    def _collect_unique_members(
        mut self,
        realigned: _Realigned,
        sequences: List[List[UInt8]],
        members: List[Int],
        weights: List[Int],
    ):
        """Deduplicates `members` by `realigned.same_as`, accumulating weights and listing uncached alignments."""
        var count = len(members)
        self.uniq_first.clear()
        self.uniq_k.clear()
        self.uniq_weight.clear()
        self.member_to_uniq.resize(count, 0)
        self.seen_uniq.resize(len(sequences), -1)
        for i in range(len(sequences)):
            self.seen_uniq[i] = -1
        self.missing.clear()
        for k in range(count):
            var w = weights[k] if len(weights) > 0 else 1
            var first = realigned.same_as[members[k]]
            var u = self.seen_uniq[first]
            if u < 0:
                u = len(self.uniq_first)
                self.seen_uniq[first] = u
                self.uniq_first.append(first)
                self.uniq_k.append(k)
                self.uniq_weight.append(w)
                if not realigned.found[first]:
                    self.missing.append(first)
            else:
                self.uniq_weight[u] += w
            self.member_to_uniq[k] = u

    def _copy_duplicate_paths(mut self, count: Int):
        """Copies unpacked path rows to any duplicate members sharing the same alignment."""
        if len(self.uniq_first) >= count:
            return
        var stride = self.stride
        var enter_p = self.enter.unsafe_ptr()
        var leave_p = self.leave.unsafe_ptr()
        for k in range(count):
            var src_k = self.uniq_k[self.member_to_uniq[k]]
            if src_k == k:
                continue
            self.span_start[k] = self.span_start[src_k]
            self.span_end[k] = self.span_end[src_k]
            var dst = k * stride
            var src = src_k * stride
            for b in range(stride):
                enter_p[unsafe_offset=dst + b] = enter_p[unsafe_offset=src + b]
                leave_p[unsafe_offset=dst + b] = leave_p[unsafe_offset=src + b]

    def _prepare_align_order(mut self, sequences: List[List[UInt8]], n_missing: Int):
        """Sorts missing alignment indices longest-first and resets worker output slots."""
        self.align_order.clear()
        self.align_order.reserve(n_missing)
        for idx in range(n_missing):
            self.align_order.append((UInt64(len(sequences[self.missing[idx]])) << 32) | UInt64(idx))
        sort(self.align_order)
        self.align_order.reverse()
        self.align_results.resize(n_missing, None)
        self.align_failed.resize(n_missing, False)
        for idx in range(n_missing):
            self.align_results[idx] = None
            self.align_failed[idx] = False

    def _align_missing(
        mut self,
        mut aligner: Aligner,
        mut realigned: _Realigned,
        consensus: List[UInt8],
        sequences: List[List[UInt8]],
        anchors: List[Int],
        threads: Int,
    ) raises:
        """The alignments to `consensus` of the `missing` sequences, into `realigned`: the longest first across the
        workers when there are two or more, a worker's failure redone here (which raises as it would have)."""
        var n_missing = len(self.missing)
        var align_workers = thread_count(threads, n_missing)
        if align_workers > 1 and n_missing >= 2:
            while len(self.worker_aligners) < align_workers:
                self.worker_aligners.append(Aligner(warm=False))
            self._prepare_align_order(sequences, n_missing)
            var aligners_p = self.worker_aligners.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
            var results_p = self.align_results.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
            var failed_p = self.align_failed.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
            var taken = Atomic[Int64](0)
            ref order = self.align_order
            ref missing = self.missing

            def align_missing(
                slot: Int,
            ) {
                mut taken,
                imm order,
                imm missing,
                imm consensus,
                imm sequences,
                imm anchors,
                imm aligners_p,
                imm results_p,
                imm failed_p,
            }:
                ref local_aligner = aligners_p[unsafe_offset=slot]
                while True:
                    var pos = Int(taken.fetch_add(1))
                    if pos >= len(order):
                        return
                    var idx = Int(order[pos] & 0xFFFFFFFF)
                    var r = missing[idx]
                    var anchor = anchors[r] if len(anchors) > 0 else 0
                    try:
                        results_p[unsafe_offset=idx] = _align_one(local_aligner, consensus, sequences[r], anchor)
                    except:
                        failed_p[unsafe_offset=idx] = True

            spread(align_missing, align_workers, align_workers)
            for idx in range(n_missing):
                var r = self.missing[idx]
                if self.align_failed[idx]:
                    var anchor = anchors[r] if len(anchors) > 0 else 0
                    realigned.found[r] = _align_one(aligner, consensus, sequences[r], anchor)
                else:
                    realigned.found[r] = self.align_results[idx].take()
        else:
            for r in self.missing:
                var anchor = anchors[r] if len(anchors) > 0 else 0
                realigned.found[r] = _align_one(aligner, consensus, sequences[r], anchor)

    def _reduce_unpack_stats(mut self, unpack_workers: Int, blocks: Int, stride: Int):
        """Sums per-worker discord/cover blocks (when parallel) and alignment totals into `self`."""
        for slot in range(unpack_workers):
            var dbase = slot * stride
            if blocks > 0:
                for b in range(stride):
                    self.discord[b] += self.w_discord[dbase + b]
                    self.cover[b] += self.w_cover[dbase + b]
            var sb = slot * 8
            self.total += self.w_stats[sb]
            self.spanned += self.w_stats[sb + 1]
            self.matched += self.w_stats[sb + 2]
            self.substituted += self.w_stats[sb + 3]
            self.inserted += self.w_stats[sb + 4]
            self.deleted += self.w_stats[sb + 5]
            self.copying += self.w_stats[sb + 6]
            self.copying_del += self.w_stats[sb + 7]
        var running = Int32(0)
        for b in range(stride):
            running += self.cover[b]
            self.cover[b] = running

    def _unpack(
        mut self,
        realigned: _Realigned,
        consensus: List[UInt8],
        sequences: List[List[UInt8]],
        threads: Int,
    ):
        """Each distinct member's alignment (its sequence `uniq_first[u]`, its row `uniq_k[u]`, standing for
        `uniq_weight[u]` members) walked once into its row of `enter` and `leave`, its span, and the tallies
        (`discord`, `cover` and the totals), across the workers on large inputs."""
        var length = len(consensus)
        var n_uniq = len(self.uniq_first)
        var unpack_workers = thread_count(threads, n_uniq)
        var stride = self.stride
        if n_uniq < 8 or length < 128:
            unpack_workers = 1  # too little to spread; one worker runs on the caller's thread
        # One worker tallies straight into `discord` and `cover`; several each into a block of its own, summed after.
        var blocks = unpack_workers if unpack_workers > 1 else 0
        self.w_discord.resize(blocks * stride, 0)
        self.w_cover.resize(blocks * stride, 0)
        if blocks * stride > 0:
            unsafe_memset(self.w_discord.unsafe_ptr(), 0, blocks * stride)
            unsafe_memset(self.w_cover.unsafe_ptr(), 0, blocks * stride)
        self.w_stats.resize(unpack_workers * 8, 0)
        if unpack_workers * 8 > 0:
            unsafe_memset(self.w_stats.unsafe_ptr(), 0, unpack_workers * 8)
        var enter_p = self.enter.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var leave_p = self.leave.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var ss_p = self.span_start.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var se_p = self.span_end.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var wd_p = self.discord.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var wc_p = self.cover.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        if blocks > 0:
            wd_p = self.w_discord.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
            wc_p = self.w_cover.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var ws_p = self.w_stats.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var taken = Atomic[Int64](0)
        ref uniq_first = self.uniq_first
        ref uniq_k = self.uniq_k
        ref uniq_weight = self.uniq_weight

        def unpack_worker(
            slot: Int,
        ) {
            mut taken,
            imm n_uniq,
            imm uniq_first,
            imm uniq_k,
            imm uniq_weight,
            imm realigned,
            imm sequences,
            imm consensus,
            imm length,
            imm stride,
            imm enter_p,
            imm leave_p,
            imm ss_p,
            imm se_p,
            imm wd_p,
            imm wc_p,
            imm ws_p,
        }:
            var dbase = slot * stride
            var s_total = 0
            var s_spanned = 0
            var s_matched = 0
            var s_substituted = 0
            var s_inserted = 0
            var s_deleted = 0
            var s_copying = 0
            var s_copying_del = 0
            while True:
                var u = Int(taken.fetch_add(1))
                if u >= n_uniq:
                    break
                var first = uniq_first[u]
                var k = uniq_k[u]
                var w = uniq_weight[u]
                _unpack_one_alignment(
                    realigned.found[first].value(),
                    sequences[first],
                    consensus,
                    length,
                    stride,
                    k,
                    w,
                    dbase,
                    enter_p,
                    leave_p,
                    ss_p,
                    se_p,
                    wd_p,
                    wc_p,
                    s_total,
                    s_spanned,
                    s_matched,
                    s_substituted,
                    s_inserted,
                    s_deleted,
                    s_copying,
                    s_copying_del,
                )
            var sb = slot * 8
            ws_p[unsafe_offset=sb] = s_total
            ws_p[unsafe_offset=sb + 1] = s_spanned
            ws_p[unsafe_offset=sb + 2] = s_matched
            ws_p[unsafe_offset=sb + 3] = s_substituted
            ws_p[unsafe_offset=sb + 4] = s_inserted
            ws_p[unsafe_offset=sb + 5] = s_deleted
            ws_p[unsafe_offset=sb + 6] = s_copying
            ws_p[unsafe_offset=sb + 7] = s_copying_del

        spread(unpack_worker, unpack_workers, unpack_workers)
        self._reduce_unpack_stats(unpack_workers, blocks, stride)


def _unpack_one_alignment(
    found: Alignment,
    seq: List[UInt8],
    consensus: List[UInt8],
    length: Int,
    stride: Int,
    k: Int,
    w: Int,
    dbase: Int,
    enter_p: MutPointer[Int32, _],
    leave_p: MutPointer[Int32, _],
    ss_p: MutPointer[Int, _],
    se_p: MutPointer[Int, _],
    wd_p: MutPointer[Int32, _],
    wc_p: MutPointer[Int32, _],
    mut s_total: Int,
    mut s_spanned: Int,
    mut s_matched: Int,
    mut s_substituted: Int,
    mut s_inserted: Int,
    mut s_deleted: Int,
    mut s_copying: Int,
    mut s_copying_del: Int,
):
    """Walks one alignment's CIGAR into row `k` of `enter`/`leave`, its span, discord/cover tallies, and stats."""
    s_total += w * found.cost
    var base = k * stride
    var i = found.reference_start
    var j = found.query_start
    ss_p[unsafe_offset=k] = i
    se_p[unsafe_offset=k] = found.reference_end
    s_spanned += w * (found.reference_end - found.reference_start)
    var j_i32 = Int32(j)
    var j_v = SIMD[DType.int32, LANES](j_i32)
    var b = 0
    while b + LANES <= i + 1:
        enter_p.unsafe_store(base + b, j_v)
        leave_p.unsafe_store(base + b, j_v)
        b += LANES
    while b <= i:
        enter_p[unsafe_offset=base + b] = j_i32
        leave_p[unsafe_offset=base + b] = j_i32
        b += 1
    var cigar_bytes = found.cigar.as_bytes()
    var run_n = 0
    for ci in range(len(cigar_bytes)):
        var ch = cigar_bytes[ci]
        if ch >= 48 and ch <= 57:
            run_n = run_n * 10 + Int(ch - 48)
            continue
        var n = run_n if run_n > 0 else 1
        run_n = 0
        if ch == 73:  # 'I'
            s_inserted += w * n
            for _ in range(n):
                if (i > 0 and seq[j] == consensus[i - 1]) or (i < length and seq[j] == consensus[i]):
                    s_copying += w
                wd_p[unsafe_offset=dbase + i] += Int32(w)
                j += 1
        elif ch == 68:  # 'D'
            s_deleted += w * n
            for _ in range(n):
                if (i > 0 and consensus[i] == consensus[i - 1]) or (
                    i + 1 < length and consensus[i] == consensus[i + 1]
                ):
                    s_copying_del += w
                leave_p[unsafe_offset=base + i] = Int32(j)
                wd_p[unsafe_offset=dbase + i] += Int32(w)
                i += 1
                enter_p[unsafe_offset=base + i] = Int32(j)
        elif ch == 61 or ch == 77:  # '=' or 'M'
            s_matched += w * n
            var lane_u = iota[DType.int32, LANES]()
            var rem = n
            while rem >= LANES:
                var lv = SIMD[DType.int32, LANES](Int32(j)) + lane_u
                leave_p.unsafe_store(base + i, lv)
                enter_p.unsafe_store(base + i + 1, lv + 1)
                i += LANES
                j += LANES
                rem -= LANES
            for _ in range(rem):
                leave_p[unsafe_offset=base + i] = Int32(j)
                j += 1
                i += 1
                enter_p[unsafe_offset=base + i] = Int32(j)
        elif ch == 88:  # 'X'
            s_substituted += w * n
            for _ in range(n):
                leave_p[unsafe_offset=base + i] = Int32(j)
                wd_p[unsafe_offset=dbase + i] += Int32(w)
                j += 1
                i += 1
                enter_p[unsafe_offset=base + i] = Int32(j)
    var je_i32 = Int32(j)
    var je_v = SIMD[DType.int32, LANES](je_i32)
    leave_p[unsafe_offset=base + i] = je_i32
    var sb = i + 1
    while sb + LANES <= stride:
        enter_p.unsafe_store(base + sb, je_v)
        leave_p.unsafe_store(base + sb, je_v)
        sb += LANES
    while sb < stride:
        enter_p[unsafe_offset=base + sb] = je_i32
        leave_p[unsafe_offset=base + sb] = je_i32
        sb += 1
    var w_i32 = Int32(w)
    wc_p[unsafe_offset=dbase + found.reference_start] += w_i32
    if i + 1 < stride:
        wc_p[unsafe_offset=dbase + i + 1] -= w_i32


struct _SegmentEdits(Copyable, Movable):
    """The edits a polishing round takes: each replaces the consensus letters `starts[t] ..< ends[t]` by `texts[t]`."""

    var starts: List[Int]
    var ends: List[Int]
    var texts: List[List[UInt8]]

    def __init__(out self):
        self.starts = List[Int]()
        self.ends = List[Int]()
        self.texts = List[List[UInt8]]()

    def add(mut self, start: Int, end: Int, text: List[UInt8]):
        self.starts.append(start)
        self.ends.append(end)
        self.texts.append(text.copy())


def _applied(current: List[UInt8], edits: _SegmentEdits, mut marks: List[Int]) -> List[UInt8]:
    """`current` with `edits` made (they do not overlap), and in `marks` where each edit's text starts in it."""
    var length = len(current)
    var order = List[UInt64]()
    for t in range(len(edits.starts)):
        order.append((UInt64(edits.starts[t]) << 32) | UInt64(t))
    sort(order)
    var next = List[UInt8](capacity=length + len(order) * MAX_PERIOD)
    var at = 0
    for key in order:
        var t = Int(key & 0xFFFFFFFF)
        for q in range(at, edits.starts[t]):
            next.append(current[q])
        marks.append(len(next))
        next.extend(edits.texts[t].copy())
        at = edits.ends[t]
    for q in range(at, length):
        next.append(current[q])
    return next^


struct _Bands(Movable):
    """One sequence's band in a segment: column c (consensus boundary s + c) spans read offsets `low[c]..=high[c]`,
    its cells from `start[c]` in a flat matrix."""

    var low: List[Int]
    var high: List[Int]
    var start: List[Int]

    def __init__(out self):
        self.low = List[Int]()
        self.high = List[Int]()
        self.start = List[Int]()

    def fill(mut self, paths: _Paths, k: Int, s: Int, e: Int, first: Int, last: Int):
        var columns = e - s + 1
        self.low.resize(columns, 0)
        self.high.resize(columns, 0)
        self.start.resize(columns + 1, 0)
        var base = k * paths.stride
        self.start[0] = 0
        for c in range(columns):
            self.low[c] = max(first, Int(paths.enter[base + s + c]) - BAND)
            self.high[c] = min(last, Int(paths.leave[base + s + c]) + BAND)
            self.start[c + 1] = self.start[c] + self.high[c] - self.low[c] + 1

    @inline(.always)
    def at(self, matrix: List[Int32], c: Int, j: Int) -> Int32:
        """Column c's cell at read offset j, INF outside the band."""
        if j < self.low[c] or j > self.high[c]:
            return INF
        return matrix[self.start[c] + j - self.low[c]]

    @inline(.always)
    def at_float(self, matrix: List[Float64], c: Int, j: Int) -> Float64:
        """Column c's probability at read offset j, 0 outside the band."""
        if j < self.low[c] or j > self.high[c]:
            return 0.0
        return matrix[self.start[c] + j - self.low[c]]


struct _EditWorker(Movable):
    """Per-worker reusable DP scratch for parallel edit-distance polishing."""

    var bands: _Bands
    var forward: List[Int32]
    var backward: List[Int32]
    var copied: List[Int32]
    var ahead: List[Int32]
    var gains: List[Int32]
    var periods: List[Int]
    var block_at: List[Int]
    var block_period: List[Int]
    var block_copy: List[Bool]
    var block_gain: List[Int32]
    var seq_codes: List[UInt8]

    def __init__(out self):
        self.bands = _Bands()
        self.forward = List[Int32]()
        self.backward = List[Int32]()
        self.copied = List[Int32]()
        self.ahead = List[Int32]()
        self.gains = List[Int32]()
        self.periods = List[Int]()
        self.block_at = List[Int]()
        self.block_period = List[Int]()
        self.block_copy = List[Bool]()
        self.block_gain = List[Int32]()
        self.seq_codes = List[UInt8]()


struct _LikelyWorker(Movable):
    """Per-worker reusable DP scratch for parallel likelihood polishing."""

    var bands: _Bands
    var forward: List[Float64]
    var slotted: List[Float64]
    var backward: List[Float64]
    var forward_scale: List[Float64]
    var backward_scale: List[Float64]
    var copied: List[Float64]
    var ahead: List[Float64]
    var gains: List[Float64]
    var periods: List[Int]
    var block_at: List[Int]
    var block_period: List[Int]
    var block_copy: List[Bool]
    var block_gain: List[Float64]
    var active_cols: List[Int]
    var u_gains: List[Float64]
    var u_blocks: List[Float64]
    var seq_codes: List[UInt8]

    def __init__(out self):
        self.bands = _Bands()
        self.forward = List[Float64]()
        self.slotted = List[Float64]()
        self.backward = List[Float64]()
        self.forward_scale = List[Float64]()
        self.backward_scale = List[Float64]()
        self.copied = List[Float64]()
        self.ahead = List[Float64]()
        self.gains = List[Float64]()
        self.periods = List[Int]()
        self.block_at = List[Int]()
        self.block_period = List[Int]()
        self.block_copy = List[Bool]()
        self.block_gain = List[Float64]()
        self.active_cols = List[Int]()
        self.u_gains = List[Float64]()
        self.u_blocks = List[Float64]()
        self.seq_codes = List[UInt8]()


struct PolishScratch(Movable):
    """Reusable workspace buffers for `polish`, `_lengthen_ties`, `_likely`, and `_runs` across calls."""

    var paths: _Paths
    var gains: List[Int32]
    var site: List[Bool]
    var periods: List[Int]
    var block_gain: List[Int32]
    var likely_gains: List[Float64]
    var likely_block_gain: List[Float64]
    var lengths: List[Int]
    var on: List[Int]
    var which: List[Int]
    var hl_scores: List[Float64]
    var hl_cnt: List[Int]
    var edit_workers: List[_EditWorker]
    var likely_workers: List[_LikelyWorker]
    var rm_keys: List[UInt64]
    var rm_pos: List[Int32]
    var rm_stamp: List[Int32]
    var rm_gen: Int32
    var rm_marked: List[UInt8]

    def __init__(out self):
        self.paths = _Paths()
        self.gains = List[Int32]()
        self.site = List[Bool]()
        self.periods = List[Int]()
        self.block_gain = List[Int32]()
        self.likely_gains = List[Float64]()
        self.likely_block_gain = List[Float64]()
        self.lengths = List[Int]()
        self.on = List[Int]()
        self.which = List[Int]()
        self.hl_scores = List[Float64]()
        self.hl_cnt = List[Int]()
        self.edit_workers = List[_EditWorker]()
        self.likely_workers = List[_LikelyWorker]()
        self.rm_keys = List[UInt64]()
        self.rm_pos = List[Int32]()
        self.rm_stamp = List[Int32]()
        self.rm_gen = 0
        self.rm_marked = List[UInt8]()

    def trim_buffers(mut self, max_bytes: Int = 8 * 1024 * 1024):
        """Releases oversized polishing DP, repeat-mask, and path-cache buffers when aggregate capacity exceeds
        `max_bytes`."""
        var path_bytes = (
            self.paths.enter.capacity()
            + self.paths.leave.capacity()
            + self.paths.discord.capacity()
            + self.paths.cover.capacity()
            + self.paths.w_discord.capacity()
            + self.paths.w_cover.capacity()
        ) * 4
        var edit_bytes = 0
        for i in range(len(self.edit_workers)):
            edit_bytes += (
                self.edit_workers[i].forward.capacity()
                + self.edit_workers[i].backward.capacity()
                + self.edit_workers[i].copied.capacity()
                + self.edit_workers[i].ahead.capacity()
                + self.edit_workers[i].gains.capacity()
                + self.edit_workers[i].block_gain.capacity()
            ) * 4
        var likely_bytes = 0
        for i in range(len(self.likely_workers)):
            likely_bytes += (
                self.likely_workers[i].forward.capacity()
                + self.likely_workers[i].slotted.capacity()
                + self.likely_workers[i].backward.capacity()
                + self.likely_workers[i].copied.capacity()
                + self.likely_workers[i].ahead.capacity()
                + self.likely_workers[i].gains.capacity()
                + self.likely_workers[i].u_gains.capacity()
            ) * 8
        var gain_bytes = self.gains.capacity() * 4 + self.likely_gains.capacity() * 8
        var rm_bytes = (
            self.rm_keys.capacity() * 8
            + (self.rm_pos.capacity() + self.rm_stamp.capacity()) * 4
            + self.rm_marked.capacity()
        )
        var total = path_bytes + edit_bytes + likely_bytes + gain_bytes + rm_bytes
        if total <= max_bytes:
            return
        var per_buf = max_bytes // 4
        if path_bytes > per_buf:
            self.paths.enter = List[Int32]()
            self.paths.leave = List[Int32]()
            self.paths.discord = List[Int32]()
            self.paths.cover = List[Int32]()
            self.paths.w_discord = List[Int32]()
            self.paths.w_cover = List[Int32]()
            self.paths.align_results = List[Optional[Alignment]]()
        for i in range(len(self.edit_workers)):
            var wb = (
                self.edit_workers[i].forward.capacity()
                + self.edit_workers[i].backward.capacity()
                + self.edit_workers[i].copied.capacity()
                + self.edit_workers[i].ahead.capacity()
                + self.edit_workers[i].gains.capacity()
                + self.edit_workers[i].block_gain.capacity()
            ) * 4
            if wb > per_buf:
                self.edit_workers[i] = _EditWorker()
        for i in range(len(self.likely_workers)):
            var wb = (
                self.likely_workers[i].forward.capacity()
                + self.likely_workers[i].slotted.capacity()
                + self.likely_workers[i].backward.capacity()
                + self.likely_workers[i].copied.capacity()
                + self.likely_workers[i].ahead.capacity()
                + self.likely_workers[i].gains.capacity()
                + self.likely_workers[i].u_gains.capacity()
            ) * 8
            if wb > per_buf:
                self.likely_workers[i] = _LikelyWorker()
        if self.gains.capacity() * 4 > per_buf:
            self.gains = List[Int32]()
        if self.likely_gains.capacity() * 8 > per_buf:
            self.likely_gains = List[Float64]()
        if rm_bytes > per_buf:
            self.rm_keys = List[UInt64]()
            self.rm_pos = List[Int32]()
            self.rm_stamp = List[Int32]()
            self.rm_gen = 0
            self.rm_marked = List[UInt8]()

    def trim(mut self, max_bytes: Int = 8 * 1024 * 1024):
        """Releases oversized polishing DP and path-cache buffers after outlier loci."""
        self.trim_buffers(max_bytes)
        self.paths.worker_aligners = List[Aligner]()
        self.edit_workers = List[_EditWorker]()
        self.likely_workers = List[_LikelyWorker]()


def _segment_blocks(
    current: List[UInt8],
    s: Int,
    top: Int,
    site: List[Bool],
    mut periods: List[Int],
    mut block_at: List[Int],
    mut block_period: List[Int],
    mut block_copy: List[Bool],
):
    """Collects repeat-unit copy/delete candidate block descriptors at polymorphic sites inside `s ..< top`."""
    block_at.clear()
    block_period.clear()
    block_copy.clear()
    for i in range(s, top):
        if site[i]:
            _periods(current, i, s, periods)
            for p in periods:
                for copy in range(2):
                    block_at.append(i)
                    block_period.append(p)
                    block_copy.append(copy == 1)


def _longest_first_indices(bounds: List[Int], active: List[Int]) -> List[UInt64]:
    """Packed `(seg_len << 32) | active_idx` keys sorted longest-segment first for balanced scheduling."""
    var n_active = len(active)
    var order = List[UInt64](capacity=n_active)
    for idx in range(n_active):
        var g = active[idx]
        order.append((UInt64(bounds[g + 1] - bounds[g]) << 32) | UInt64(idx))
    sort(order)
    order.reverse()
    return order^


def _edit_span(
    s: Int,
    n_gains: Int,
    x: Int,
    block_at: List[Int],
    block_period: List[Int],
    block_copy: List[Bool],
) -> Tuple[Int, Int]:
    """The consensus `(start, end)` span replaced by encoded candidate index `x` in segment starting at `s`."""
    if x < n_gains:
        var slot = x % SLOTS
        var start = s + x // SLOTS
        var end = start if slot < 4 else start + 1
        return (start, end)
    var b = x - n_gains
    var i = block_at[b]
    if block_copy[b]:
        return (i, i)
    return (i - block_period[b], i)


def _decode_edit(
    current: List[UInt8],
    s: Int,
    n_gains: Int,
    x: Int,
    block_at: List[Int],
    block_period: List[Int],
    block_copy: List[Bool],
    mut start: Int,
    mut end: Int,
    mut text: List[UInt8],
):
    """Decodes edit index `x` in segment starting at `s` into `(start, end, text)`."""
    comptime LETTERS = "ACGT"
    text.clear()
    if x < n_gains:
        var slot = x % SLOTS
        start = s + x // SLOTS
        end = start if slot < 4 else start + 1
        if slot < 4:
            text.append(LETTERS.as_bytes()[slot])
        elif slot > 4:
            text.append(LETTERS.as_bytes()[slot - 5])
        return
    var b = x - n_gains
    var i = block_at[b]
    var p = block_period[b]
    if block_copy[b]:
        start = i
        end = i
        for t in range(i - p, i):
            text.append(current[t])
    else:
        start = i - p
        end = i


def _mark_dirty(length: Int, marks: List[Int]) -> List[Bool]:
    """Rebuilds `dirty` flags around applied edit start positions `marks`."""
    var dirty = List[Bool](length=length + 1, fill=False)
    for m in marks:
        for q in range(max(0, m - 2 * SEGMENT), min(length + 1, m + 2 * SEGMENT)):
            dirty[q] = True
    return dirty^


def _active_segments(
    bounds: List[Int],
    site: List[Bool],
    dirty: List[Bool],
    length: Int,
    paths: _Paths,
    count: Int,
    skip_partial: Bool,
) -> List[Int]:
    """Segments holding both a site and a dirty boundary (optionally excluding partial-overlap segments)."""
    var active = List[Int]()
    for g in range(len(bounds) - 1):
        var s = bounds[g]
        var e = bounds[g + 1]
        var top = e + 1 if e == length else e
        var any_site = False
        var any_dirty = False
        for i in range(s, top):
            any_site = any_site or site[i]
            any_dirty = any_dirty or dirty[i]
        if not any_site or not any_dirty:
            continue
        if skip_partial:
            var partial = False
            for k in range(count):
                var overlaps = paths.span_end[k] > s and paths.span_start[k] < e
                partial = partial or (overlaps and (paths.span_start[k] > s or paths.span_end[k] < e))
            if partial:
                continue
        active.append(g)
    return active^


@inline(.always)
def _use_flat_tasks(threads: Int, n_active: Int, u_count: Int) -> Bool:
    """Whether active segments are few enough that flattening `(segment, read)` tasks exposes more parallelism."""
    return threads > 1 and n_active >= 1 and n_active < 2 * threads and n_active * u_count >= 4


struct RepeatMask(Movable):
    """The stretches of a sequence inside tandem repeats: a k-mer start is masked when the same k-mer starts
    again within `distance` letters. An anchor any of whose k-mers is masked sits in a repeat, where an exact
    match, unique or not, may pair different copies."""

    var k: Int
    var masked_before: List[Int32]
    """How many masked k-mer starts precede each position."""

    def __init__(out self):
        self.k = 0
        self.masked_before = List[Int32]()

    def __init__(out self, sequence: ImmSpan[UInt8, _], k: Int, distance: Int):
        self.k = 0
        self.masked_before = List[Int32]()
        var keys = List[UInt64]()
        var pos = List[Int32]()
        var stamp = List[Int32]()
        var gen = Int32(0)
        var marked = List[UInt8]()
        self.fill(sequence, k, distance, keys, pos, stamp, gen, marked)

    def fill(
        mut self,
        sequence: ImmSpan[UInt8, _],
        k: Int,
        distance: Int,
        mut keys: List[UInt64],
        mut pos: List[Int32],
        mut stamp: List[Int32],
        mut gen: Int32,
        mut marked: List[UInt8],
    ):
        self.k = k
        var n = len(sequence)
        self.masked_before.resize(n + 1, 0)
        self.masked_before[0] = 0
        if k <= 0 or k >= 32 or n < k:
            for i in range(n):
                self.masked_before[i + 1] = 0
            return
        marked.resize(n, 0)
        for i in range(n):
            marked[i] = 0
        var cap = 64
        while cap < 2 * n:
            cap <<= 1
        if len(keys) < cap:
            keys.resize(cap, 0)
            pos.resize(cap, 0)
            stamp.resize(cap, 0)
            gen = 0
        var table_cap = cap
        var table_mask = UInt64(table_cap - 1)
        gen += 1
        if gen == 0 or gen >= Int32.max - 1:
            for i in range(table_cap):
                stamp[i] = 0
            gen = 1
        var kp = keys.unsafe_ptr()
        var pp = pos.unsafe_ptr()
        var sp = stamp.unsafe_ptr()
        var mp = marked.unsafe_ptr()
        var mask = (UInt64(1) << UInt64(2 * k)) - 1
        var key = UInt64(0)
        var valid = 0
        for i in range(n):
            var code = encode_base(sequence[i])
            valid = valid + 1 if code < 4 else 0
            key = ((key << 2) | UInt64(code & 3)) & mask
            if valid < k:
                continue
            var start = i - k + 1
            var slot = Int(((key * 11400714819323198485) >> 32) & table_mask)
            while True:
                if sp[unsafe_offset=slot] != gen:
                    sp[unsafe_offset=slot] = gen
                    kp[unsafe_offset=slot] = key
                    pp[unsafe_offset=slot] = Int32(start)
                    break
                if kp[unsafe_offset=slot] == key:
                    var prev = Int(pp[unsafe_offset=slot])
                    if start - prev <= distance:
                        mp[unsafe_offset=start] = 1
                        mp[unsafe_offset=prev] = 1
                    pp[unsafe_offset=slot] = Int32(start)
                    break
                slot = (slot + 1) & (table_cap - 1)
        var mb = self.masked_before.unsafe_ptr()
        var acc = Int32(0)
        for i in range(n):
            acc += Int32(mp[unsafe_offset=i])
            mb[unsafe_offset=i + 1] = acc

    def covers(self, start: Int, end: Int) -> Bool:
        """Whether any k-mer of `start ..< end` is masked."""
        if self.k <= 0 or end - start < self.k:
            return False
        return self.masked_before[end - self.k + 1] > self.masked_before[start]


def _segments(consensus: List[UInt8], discord: List[Int32], mask: RepeatMask) -> List[Int]:
    """Segment boundaries 0 = b0 < b1 < ... = len: each at least SEGMENT letters on from the last and outside
    tandem repeats, where the fewest sequences disagree nearby among the next 32 such positions."""
    var length = len(consensus)
    var out: List[Int] = [0]
    var s = 0
    while s < length:
        var e = length
        if s + 2 * SEGMENT < length:
            var best = -1
            var best_discord = Int.max
            var seen = 0
            var p = s + SEGMENT
            while p < length - SEGMENT and seen < 32:
                if not mask.covers(max(0, p - REPEAT_K), min(length, p + REPEAT_K)):
                    var near = 0
                    for q in range(max(0, p - 4), min(length + 1, p + 5)):
                        near += Int(discord[q])
                    if near < best_discord:
                        best = p
                        best_discord = near
                    seen += 1
                p += 1
            if best >= 0:
                e = best
        out.append(e)
        s = e
    return out^


def _periods(consensus: List[UInt8], i: Int, s: Int, mut out: List[Int]):
    """The two shortest periods p (2..MAX_PERIOD) the consensus repeats with at boundary i: the p letters before
    it, inside the segment from s, and the p after it differ at most at p / 6 places."""
    out.clear()
    for p in range(2, MAX_PERIOD + 1):
        if i - p < s or i + p > len(consensus):
            break
        var differ = 0
        for t in range(p):
            if consensus[i - p + t] != consensus[i + t]:
                differ += 1
                if differ > p // 6:
                    break
        if differ <= p // 6:
            out.append(p)
            if len(out) == 2:
                return


def past_the_end(mut aligner: Aligner, consensus: List[UInt8], seq: List[UInt8], left: Bool) raises -> Alignment:
    """`seq`, anchored at the consensus's start (`left`) or end, aligned past the consensus's other end: the whole
    consensus against a prefix (or a suffix) of `seq`, the rest of `seq` free."""
    var turned = _align_edit_left(aligner, seq, consensus, Mode.PREFIX if left else Mode.SUFFIX)
    return _flip_past_the_end(turned)


comptime LANES = 8
"""The int32 lanes of a segment's forward and backward columns (a column is some 70 cells: wider vectors leave
longer scalar tails)."""
comptime FAR = Int32(1 << 30)
"""Above every cell's score, INF and what it gathers along a column included: a lane no running minimum takes."""


@inline(.always)
def _up[k: Int](v: SIMD[DType.int32, LANES]) -> SIMD[DType.int32, LANES]:
    """`v` moved `k` lanes up (lane i + k holds lane i), `FAR` below."""
    return SIMD[DType.int32, LANES](FAR).join(v).slice[LANES, offset=LANES - k]()


@inline(.always)
def _down[k: Int](v: SIMD[DType.int32, LANES]) -> SIMD[DType.int32, LANES]:
    """`v` moved `k` lanes down (lane i holds lane i + k), `FAR` above."""
    return v.join(SIMD[DType.int32, LANES](FAR)).slice[LANES, offset=k]()


@inline(.always)
def _up_w[k: Int, W: Int](v: SIMD[DType.int32, W]) -> SIMD[DType.int32, W]:
    """`v` moved `k` lanes up (lane i + k holds lane i), `FAR` below."""
    return SIMD[DType.int32, W](FAR).join(v).slice[W, offset=W - k]()


@inline(.always)
def _down_w[k: Int, W: Int](v: SIMD[DType.int32, W]) -> SIMD[DType.int32, W]:
    """`v` moved `k` lanes down (lane i holds lane i + k), `FAR` above."""
    return v.join(SIMD[DType.int32, W](FAR)).slice[W, offset=k]()


@inline(.always)
def _prefix_min_up[W: Int](var y: SIMD[DType.int32, W]) -> SIMD[DType.int32, W]:
    """Inclusive running minimum from lane 0 to lane W - 1."""
    comptime if W >= 2:
        y = min(y, _up_w[1, W](y))
    comptime if W >= 4:
        y = min(y, _up_w[2, W](y))
    comptime if W >= 8:
        y = min(y, _up_w[4, W](y))
    comptime if W >= 16:
        y = min(y, _up_w[8, W](y))
    comptime if W >= 32:
        y = min(y, _up_w[16, W](y))
    return y


@inline(.always)
def _prefix_min_down[W: Int](var y: SIMD[DType.int32, W]) -> SIMD[DType.int32, W]:
    """Inclusive running minimum from lane W - 1 down to lane 0."""
    comptime if W >= 2:
        y = min(y, _down_w[1, W](y))
    comptime if W >= 4:
        y = min(y, _down_w[2, W](y))
    comptime if W >= 8:
        y = min(y, _down_w[4, W](y))
    comptime if W >= 16:
        y = min(y, _down_w[8, W](y))
    comptime if W >= 32:
        y = min(y, _down_w[16, W](y))
    return y


def _forward_column(mut forward: List[Int32], bands: _Bands, c: Int, seq: List[UInt8], letter: UInt8, first: Int):
    """Forward column c + 1 from column c."""
    comptime W = simd_width_of[DType.int32]()
    var lo = bands.low[c + 1]
    var hi = bands.high[c + 1]
    var at = bands.start[c + 1]
    var before_lo = bands.low[c]
    var before_hi = bands.high[c]
    var before_at = bands.start[c]
    var cells = forward.unsafe_ptr()
    var letters = seq.unsafe_ptr()
    var core_lo = max(lo, before_lo + 1, first + 1)
    var core_hi = min(hi, before_hi)
    var j = lo
    var pre_hi = min(hi, core_lo - 1)
    while j <= pre_hi:
        var v = bands.at(forward, c, j) + 1
        if j > first:
            v = min(v, bands.at(forward, c, j - 1) + Int32(1 if letters[unsafe_offset=j - 1] != letter else 0))
        cells[unsafe_offset=at + j - lo] = v
        j += 1
    while j + W - 1 <= core_hi:
        var beside = cells.unsafe_load[width=W](before_at + j - before_lo)
        var diagonal = cells.unsafe_load[width=W](before_at + j - 1 - before_lo)
        var differ = letters.unsafe_load[width=W](j - 1).ne(letter).cast[DType.int32]()
        cells.unsafe_store(at + j - lo, min(beside + 1, diagonal + differ))
        j += W
    while j <= core_hi:
        var beside = cells[unsafe_offset=before_at + j - before_lo] + 1
        var diagonal = cells[unsafe_offset=before_at + j - 1 - before_lo] + Int32(
            1 if letters[unsafe_offset=j - 1] != letter else 0
        )
        cells[unsafe_offset=at + j - lo] = min(beside, diagonal)
        j += 1
    while j <= hi:
        var v = bands.at(forward, c, j) + 1
        if j > first:
            v = min(v, bands.at(forward, c, j - 1) + Int32(1 if letters[unsafe_offset=j - 1] != letter else 0))
        cells[unsafe_offset=at + j - lo] = v
        j += 1
    var lane = iota[DType.int32, W]()
    var above_v = SIMD[DType.int32, W](FAR)
    j = lo
    var offs = SIMD[DType.int32, W](Int32(lo)) + lane
    while j + W - 1 <= hi:
        var y = _prefix_min_up[W](cells.unsafe_load[width=W](at + j - lo) - offs)
        y = min(y, above_v)
        above_v = SIMD[DType.int32, W](y[W - 1])
        cells.unsafe_store(at + j - lo, y + offs)
        offs += Int32(W)
        j += W
    var above_y = above_v[0]
    comptime if W >= 16:
        comptime HW = W // 2
        if j + HW - 1 <= hi:
            var h_offs = SIMD[DType.int32, HW](Int32(j)) + iota[DType.int32, HW]()
            var y = _prefix_min_up[HW](cells.unsafe_load[width=HW](at + j - lo) - h_offs)
            var prev_y = above_y
            above_y = min(prev_y, y[HW - 1])
            y = min(y, SIMD[DType.int32, HW](prev_y))
            cells.unsafe_store(at + j - lo, y + h_offs)
            j += HW
    while j <= hi:
        var y_cur = min(cells[unsafe_offset=at + j - lo] - Int32(j), above_y)
        cells[unsafe_offset=at + j - lo] = y_cur + Int32(j)
        above_y = y_cur
        j += 1


def _backward_column(
    mut backward: List[Int32],
    bands: _Bands,
    c: Int,
    seq: List[UInt8],
    letter: UInt8,
    first: Int,
    last: Int,
    free_start: Bool,
    free_end: Bool,
):
    """Backward column c from column c + 1."""
    comptime W = simd_width_of[DType.int32]()
    var lo = bands.low[c]
    var hi = bands.high[c]
    var at = bands.start[c]
    var after_lo = bands.low[c + 1]
    var after_hi = bands.high[c + 1]
    var after_at = bands.start[c + 1]
    var cells = backward.unsafe_ptr()
    var letters = seq.unsafe_ptr()
    var core_lo = max(lo, after_lo)
    var core_hi = min(hi, after_hi - 1, last - 1)
    var j = lo
    var pre_hi = min(hi, core_lo - 1)
    while j <= pre_hi:
        var v = bands.at(backward, c + 1, j) + 1
        if j < last:
            v = min(v, bands.at(backward, c + 1, j + 1) + Int32(1 if letters[unsafe_offset=j] != letter else 0))
        cells[unsafe_offset=at + j - lo] = v
        j += 1
    while j + W - 1 <= core_hi:
        var beside = cells.unsafe_load[width=W](after_at + j - after_lo)
        var diagonal = cells.unsafe_load[width=W](after_at + j + 1 - after_lo)
        var differ = letters.unsafe_load[width=W](j).ne(letter).cast[DType.int32]()
        cells.unsafe_store(at + j - lo, min(beside + 1, diagonal + differ))
        j += W
    while j <= core_hi:
        var beside = cells[unsafe_offset=after_at + j - after_lo] + 1
        var diagonal = cells[unsafe_offset=after_at + j + 1 - after_lo] + Int32(
            1 if letters[unsafe_offset=j] != letter else 0
        )
        cells[unsafe_offset=at + j - lo] = min(beside, diagonal)
        j += 1
    while j <= hi:
        var v = bands.at(backward, c + 1, j) + 1
        if j < last:
            v = min(v, bands.at(backward, c + 1, j + 1) + Int32(1 if letters[unsafe_offset=j] != letter else 0))
        cells[unsafe_offset=at + j - lo] = v
        j += 1
    if free_end and hi == last:
        cells[unsafe_offset=at + hi - lo] = 0
    var lane = iota[DType.int32, W]()
    var below_v = SIMD[DType.int32, W](FAR)
    j = hi + 1
    var offs = SIMD[DType.int32, W](Int32(j - W)) + lane
    while j - W >= lo:
        j -= W
        var y = _prefix_min_down[W](cells.unsafe_load[width=W](at + j - lo) + offs)
        y = min(y, below_v)
        below_v = SIMD[DType.int32, W](y[0])
        cells.unsafe_store(at + j - lo, y - offs)
        offs -= Int32(W)
    var below_y = below_v[0]
    comptime if W >= 16:
        comptime HW = W // 2
        if j - HW >= lo:
            j -= HW
            var h_offs = SIMD[DType.int32, HW](Int32(j)) + iota[DType.int32, HW]()
            var y = _prefix_min_down[HW](cells.unsafe_load[width=HW](at + j - lo) + h_offs)
            var prev_y = below_y
            below_y = min(prev_y, y[0])
            y = min(y, SIMD[DType.int32, HW](prev_y))
            cells.unsafe_store(at + j - lo, y - h_offs)
    while j > lo:
        j -= 1
        var y_cur = min(cells[unsafe_offset=at + j - lo] + Int32(j), below_y)
        cells[unsafe_offset=at + j - lo] = y_cur - Int32(j)
        below_y = y_cur
    if free_start and lo == first:
        cells[unsafe_offset=at] = min(cells[unsafe_offset=at], bands.at(backward, c + 1, first))
