"""An MSA anchored on a reference: `on_reference`, each other sequence aligned to the first (CHM13's allele in a
pangenome region) exactly, or pinned as minimap2 pins it (`pins.pinned_pairing_with_index`) with the reference's
flanks, and its letters put in the reference letters' columns, so each sequence's alignment with the reference is
its own, as a caller reporting variants against the reference needs.

Pinned alignments deduplicate identical `(reference[r0:r1], query[q0:q1])` windows across all distinct sequences and
align the unique windows largest-first across all worker threads with zero nested parallelism. When unpinned and
`max_exact_cells > 0`, oversized pairs (`len(ref) * len(query) > max_exact_cells`) automatically use self-pinned
deduplicated alignment with full left-normalization. `on_reference_with_fragments` places exact fragments directly
inside matching alleles and merges unplaced fragments into the same insertion slots."""

from std.atomic import Atomic
from std.collections import Dict

from karan import Aligner, Costs, Mode, Ties
from karan.common import spread, thread_count

from .ambig_dp import PGREALIGN_AMBIG_COST, align_two_piece_ambig, ambig_cost_from_scores, has_ambig
from .cigar import GAP, pairing_from_cigar
from .dedup import SeqDedup, seq_hash
from .pins import (
    PIN_MEMORY,
    Pins,
    ReferenceIndex,
    _concat3,
    _left_aligned,
    align_window_relative,
    left_normalise_pairing,
    pinned_pairing_with_index,
    pins_in_context_with_index,
)
from .seeds import POSITION_BITS
from .trace import PINS, REFERENCE, Trace

comptime REFERENCE_MEMORY = 2 << 30
"""`on_reference`'s memory cap per pair (karan's default, 80 MB, refuses some divergent pairs of a few kb)."""
comptime REPLACED_SEQUENCES = 0.5
"""The least share of the sequences whose alignment at `on_reference`'s costs replaces a stretch, for its fallback."""
comptime REPLACED_LETTERS = 0.15
"""The least share of the sequences' letters those replacements insert, for `on_reference`'s fallback."""
comptime REPLACEMENT = 50
"""The least length of the deletion and the insertion, within as many letters of each other, by which `_replaces`
finds an alignment that replaced a stretch."""

comptime FRAG_LEFT = 0
"""Fragment anchored at the region's left end (matched as a prefix of an allele, or `Mode.PREFIX`)."""
comptime FRAG_RIGHT = 1
"""Fragment anchored at the region's right end (matched as a suffix of an allele, or `Mode.SUFFIX`)."""
comptime FRAG_INTERNAL = 2
"""Internal fragment touching neither end (matched as a substring, or `Mode.INFIX`)."""

comptime _LARGE_SLOT_LEN = 1024
comptime _LARGE_SLOT_WORK = 500_000
comptime _SELF_PIN_MIN_LEN = 4096
comptime _SELF_PIN_MIN_CELLS = 2_000_000


def asm5_costs() raises -> Costs:
    """minimap2 `-x asm5` scores (M=1, X=19, O=39,81, E=3,1) expressed as `karan.Costs`."""
    return Costs.two_piece(40, 78, 7, 162, 3)


def pgrealign_costs() raises -> Costs:
    """pgrealign default scores (M=8, X=16, O=16,96, E=8,1) expressed as `karan.Costs`."""
    return Costs.two_piece(24, 16, 12, 96, 5)


def costs_from_scores(
    match_score: Int,
    mismatch: Int,
    open1: Int,
    extend1: Int,
    open2: Int = 0,
    extend2: Int = 0,
) raises -> Costs:
    """Converts abPOA/minimap2 maximize scores (M, X, O1, E1, O2, E2) to exact equivalent `karan.Costs`."""
    if match_score < 0 or mismatch <= 0 or open1 < 0 or extend1 <= 0 or open2 < 0 or extend2 < 0:
        raise Error(
            t"costs_from_scores: invalid scores M={match_score} X={mismatch}"
            t" O=({open1},{open2}) E=({extend1},{extend2})"
        )
    var scale = 1 if (match_score % 2 == 0) else 2
    var mm = scale * (match_score + mismatch)
    var o1 = scale * open1
    var e1 = (scale * match_score) // 2 + scale * extend1
    var has_second = (open2 > 0 or extend2 > 0) and extend2 < extend1
    if not has_second:
        return Costs.affine(mm, o1, e1)
    var o2 = scale * open2
    var e2 = (scale * match_score) // 2 + scale * extend2
    if o2 <= o1:
        return Costs.affine(mm, o2, e2)
    return Costs.two_piece(mm, o1, e1, o2, e2)


def _match_reward_for_semi_global(costs: Costs) -> Int:
    """Positive match reward matching `costs` for semi-global (`PREFIX`/`SUFFIX`/`INFIX`) alignment."""
    var two = costs.pieces() == 2
    var e_min = min(costs.extension, costs.extension2) if two else costs.extension
    if e_min >= 2:
        return max(1, 2 * (e_min - 1))
    return 1


def _dedup(seqs: List[List[UInt8]]) -> Tuple[List[Int], List[Int]]:
    """Deduplicates `seqs` in O(N) time with zero String copies: returns `(distinct, index_of)`."""
    var table = SeqDedup()
    var index_of = List[Int](capacity=len(seqs))
    for k in range(len(seqs)):
        index_of.append(table.get_or_add_slot(seq_hash(Span(seqs[k])), k, seqs))
    var distinct = List[Int]()
    swap(distinct, table.rep_id)
    return (distinct^, index_of^)


def on_reference(
    seqs: List[List[UInt8]],
    costs: Costs,
    threads: Int = 1,
    fallback: Optional[Costs] = None,
    flanks: List[List[UInt8]] = List[List[UInt8]](),
    max_memory: Int = REFERENCE_MEMORY,
    max_exact_cells: Int = 0,
    ambig_cost: Int = -1,
) raises -> List[List[UInt8]]:
    """The MSA of `seqs` anchored on the first, the reference: every other distinct sequence aligned to it exactly
    (or pinned with `flanks`) in parallel over `threads`, fallback re-aligned in parallel when triggered, and
    multi-sequence insertion slots aligned in parallel. When unpinned and `max_exact_cells > 0`, oversized pairs
    automatically use self-pinned deduplicated alignment with full left-normalization.
    """
    if threads < 1:
        raise Error(t"on_reference: threads {threads}, must be at least 1")
    if len(flanks) != 0 and len(flanks) != 2:
        raise Error(t"on_reference: expected 0 or 2 flanks, got {len(flanks)}")
    var n = len(seqs)
    if n == 0:
        return List[List[UInt8]]()
    var deduped = _dedup(seqs)
    ref distinct = deduped[0]
    ref index_of = deduped[1]
    var pinned = len(flanks) == 2
    var trace = Trace()
    if trace.on(REFERENCE):
        var kind = String(
            t"pinned between flanks of {len(flanks[0])} and {len(flanks[1])} letters"
        ) if pinned else String("exact")
        trace.line(
            REFERENCE,
            t"{n} sequences ({len(distinct)} distinct), reference {len(seqs[0])} letters; {kind}, {threads} threads",
        )
    var partner = _pairings(seqs, distinct, costs, threads, flanks, max_memory, max_exact_cells, ambig_cost)
    if not pinned:
        if case .some(fb) = fallback:
            _fall_back(
                seqs,
                distinct,
                partner,
                fb,
                threads,
                max_memory,
                max_exact_cells,
                ambig_cost,
            )
    var rows_of = _on_reference_columns(
        seqs,
        distinct,
        partner,
        costs,
        None if pinned else fallback,
        threads,
        max_memory,
        max_exact_cells,
        ambig_cost,
    )
    var last_use = List[Int](length=len(distinct), fill=-1)
    for k in range(n):
        last_use[index_of[k]] = k
    var out = List[List[UInt8]](capacity=n)
    for k in range(n):
        var d = index_of[k]
        if last_use[d] == k:
            var row = List[UInt8]()
            swap(row, rows_of[d])
            out.append(row^)
        else:
            out.append(rows_of[d].copy())
    return out^


@fieldwise_init
struct _UniqueWindow(Copyable, Movable):
    var d: Int
    var r0: Int
    var r1: Int
    var q0: Int
    var q1: Int


@fieldwise_init
struct _WindowRef(Copyable, Movable):
    var r0: Int
    var r1: Int
    var q0: Int
    var q1: Int
    var uniq_id: Int
    """`>= 0`: index into `unique_windows`; `-1`: pure insertion (`r0 == r1`); `-2`: exact byte match; `-3`: empty."""


def _window_hash(ref_slice: Span[UInt8, _], q_slice: Span[UInt8, _]) -> UInt64:
    var h1 = seq_hash(ref_slice, 1)
    var h2 = seq_hash(q_slice, 2)
    return h1 ^ (h2 * UInt64(0xBF58476D1CE4E5B9) + UInt64(0x9E3779B97F4A7C15) + (h1 << 6) + (h1 >> 2))


def _is_long_exact_window(
    ref_span: Span[UInt8, _],
    q_span: Span[UInt8, _],
    r0: Int,
    r1: Int,
    q0: Int,
    q1: Int,
    min_len: Int = 64,
) -> Bool:
    return (r1 - r0) == (q1 - q0) and (r1 - r0) >= min_len and ref_span[r0:r1] == q_span[q0:q1]


def _prune_detour_pins(
    found_pins: Pins,
    ref_len: Int,
    q_len: Int,
    detour_window_cells: Int,
    island_window_cells: Int,
) -> Pins:
    """Drops intermediate self-pins across (1) compensating diagonal detours up to `detour_window_cells` or
    (2) isolated <= 1 kb repeat islands flanked by two >= 500 bp gaps up to `island_window_cells`."""
    var n = len(found_pins.r)
    if n < 2:
        var copy_out = Pins()
        for k in range(n):
            copy_out.r.append(found_pins.r[k])
            copy_out.q.append(found_pins.q[k])
        return copy_out^
    var pr = List[Int](capacity=n + 2)
    var pq = List[Int](capacity=n + 2)
    pr.append(0)
    pq.append(0)
    for k in range(n):
        pr.append(found_pins.r[k])
        pq.append(found_pins.q[k])
    pr.append(ref_len)
    pq.append(q_len)
    var diag = List[Int](capacity=n + 2)
    for k in range(n + 2):
        diag.append(pq[k] - pr[k])
    var jump = List[Int](length=n + 2, fill=0)
    for k in range(1, n + 2):
        jump[k] = diag[k] - diag[k - 1]

    var out = Pins()
    var i = 0
    while i <= n:
        if i >= 1:
            out.r.append(pr[i])
            out.q.append(pq[i])
        if i < n and abs(jump[i + 1]) >= 40:
            var j1_abs = abs(jump[i + 1])
            var sum_abs = j1_abs
            var max_jump = j1_abs
            var zero_run = 0
            var best_j = -1
            var best_overshoot = 0
            for j in range(i + 2, n + 2):
                var dr = pr[j] - pr[i]
                var dq = pq[j] - pq[i]
                if dq > 0 and dr > island_window_cells // dq:
                    break
                var aj = abs(jump[j])
                if aj > max_jump:
                    max_jump = aj
                if aj == 0:
                    zero_run += min(pr[j] - pr[j - 1], pq[j] - pq[j - 1])
                    if zero_run > max(2048, 2 * max_jump):
                        break
                else:
                    zero_run = 0
                sum_abs += aj
                var overshoot = sum_abs - abs(diag[j] - diag[i])
                var fits_detour = (dq == 0) or (dr <= detour_window_cells // dq)
                if aj > 0 and overshoot >= 40 and overshoot > best_overshoot and fits_detour:
                    best_j = j
                    best_overshoot = overshoot
                if (
                    j1_abs >= 500
                    and aj >= 500
                    and (pr[j - 1] - pr[i + 1] <= 1024)
                    and (pq[j - 1] - pq[i + 1] <= 1024)
                ):
                    best_j = j
            if best_j > 0:
                i = best_j
                continue
        i += 1
    return out^


def _gap_cost(costs: Costs, length: Int, is_del: Bool) -> Int:
    if length <= 0:
        return 0
    var o1 = costs.deletion_opening if is_del else costs.opening
    var e1 = costs.deletion_extension if is_del else costs.extension
    var c1 = o1 + length * e1
    if costs.pieces() == 2:
        var o2 = costs.deletion_opening2 if is_del else costs.opening2
        var e2 = costs.deletion_extension2 if is_del else costs.extension2
        var c2 = o2 + length * e2
        if c2 < c1:
            return c2
    return c1


def _pairing_cost(
    reference: Span[UInt8, _],
    query: Span[UInt8, _],
    pairing: List[Int],
    costs: Costs,
) -> Int:
    """Exact `karan.Costs` minimization cost of `pairing` against `reference` and `query`."""
    var total = 0
    var next_ref = 0
    var ins_run = 0
    var ref_len = len(reference)
    var q_len = len(query)
    for j in range(q_len):
        var p = pairing[j]
        if p < 0:
            ins_run += 1
            continue
        if ins_run > 0:
            total += _gap_cost(costs, ins_run, False)
            ins_run = 0
        if p > next_ref:
            total += _gap_cost(costs, p - next_ref, True)
        if reference[p] != query[j]:
            total += costs.mismatch
        next_ref = p + 1
    if ins_run > 0:
        total += _gap_cost(costs, ins_run, False)
    if ref_len > next_ref:
        total += _gap_cost(costs, ref_len - next_ref, True)
    return total


def _coalesce_target_windows(
    ref_span: Span[UInt8, _],
    q_span: Span[UInt8, _],
    found_pins: Pins,
    ref_len: Int,
    q_len: Int,
    coalesce_cells: Int,
) -> List[_WindowRef]:
    """Coalesces consecutive non-long-exact windows between >=64bp exact anchors when an indel is present or the merged
    box is small (<= 2M cells) and total cells stay within `coalesce_cells`."""
    var n_pins = len(found_pins.r)
    var n_raw = n_pins + 1
    var raw = List[_WindowRef](capacity=n_raw)
    var r0 = 0
    var q0 = 0
    for m in range(n_raw):
        var r1 = found_pins.r[m] if m < n_pins else ref_len
        var q1 = found_pins.q[m] if m < n_pins else q_len
        raw.append(_WindowRef(r0, r1, q0, q1, 0))
        r0 = r1
        q0 = q1
    var out = List[_WindowRef](capacity=n_raw)
    var i = 0
    while i < n_raw:
        var w = raw[i].copy()
        if _is_long_exact_window(ref_span, q_span, w.r0, w.r1, w.q0, w.q1):
            out.append(w^)
            i += 1
            continue
        var cr0 = w.r0
        var cr1 = w.r1
        var cq0 = w.q0
        var cq1 = w.q1
        var has_indel = (cr1 - cr0) != (cq1 - cq0)
        var j = i + 1
        while j < n_raw:
            var nw = raw[j].copy()
            if _is_long_exact_window(ref_span, q_span, nw.r0, nw.r1, nw.q0, nw.q1):
                break
            var next_indel = (nw.r1 - nw.r0) != (nw.q1 - nw.q0)
            var merged_cells = (nw.r1 - cr0) * (nw.q1 - cq0)
            if merged_cells <= coalesce_cells and (has_indel or next_indel or merged_cells <= 2_000_000):
                cr1 = nw.r1
                cq1 = nw.q1
                has_indel = has_indel or next_indel
                j += 1
            else:
                break
        out.append(_WindowRef(cr0, cr1, cq0, cq1, 0))
        i = j
    return out^


@always_inline
def _is_acgt(b: UInt8) -> Bool:
    var u = b | 32
    return u == 97 or u == 99 or u == 103 or u == 116


def _trim_common_ends(c: Span[UInt8, _], q: Span[UInt8, _], ambig_cost: Int) -> Tuple[Int, Int]:
    """Returns `(prefix, suffix)` exact matching run lengths at the ends of `c` and `q`.
    When `ambig_cost >= 0`, stops at non-ACGT bytes so N-neutral scoring stays exact.
    """
    var n = min(len(c), len(q))
    var pref = 0
    if ambig_cost < 0:
        while pref < n and c[pref] == q[pref]:
            pref += 1
    else:
        while pref < n and c[pref] == q[pref] and _is_acgt(c[pref]):
            pref += 1
    var suff = 0
    var c_end = len(c) - 1
    var q_end = len(q) - 1
    if ambig_cost < 0:
        while pref + suff < n and c[c_end - suff] == q[q_end - suff]:
            suff += 1
    else:
        while pref + suff < n and c[c_end - suff] == q[q_end - suff] and _is_acgt(c[c_end - suff]):
            suff += 1
    return (pref, suff)


def _align_window_trimmed(
    mut aligner: Aligner,
    reference: List[UInt8],
    query: List[UInt8],
    r0: Int,
    r1: Int,
    q0: Int,
    q1: Int,
    costs: Costs,
    win_mem: Int,
    ambig_cost: Int,
) raises -> List[Int]:
    """Aligns window `[r0:r1] x [q0:q1]` returning pairings relative to `r0`, trimming exact matching ends."""
    var rs = Span(reference)[r0:r1]
    var qs = Span(query)[q0:q1]
    var ends = _trim_common_ends(rs, qs, ambig_cost)
    var pref = ends[0]
    var suff = ends[1]
    if pref == 0 and suff == 0:
        if ambig_cost >= 0 and (has_ambig(rs) or has_ambig(qs)):
            var amb = align_two_piece_ambig(rs, qs, costs, ambig_cost, win_mem)
            if amb:
                return amb.value().copy()
        return align_window_relative(aligner, reference, query, r0, r1, q0, q1, costs, win_mem)
    var r_len = r1 - r0
    var q_len = q1 - q0
    var out = List[Int](capacity=q_len)
    for i in range(pref):
        out.append(i)
    var mr0 = r0 + pref
    var mr1 = r1 - suff
    var mq0 = q0 + pref
    var mq1 = q1 - suff
    if mq0 < mq1:
        if mr0 == mr1:
            for _ in range(mq0, mq1):
                out.append(-1)
        else:
            var mrs = Span(reference)[mr0:mr1]
            var mqs = Span(query)[mq0:mq1]
            var mid: List[Int]
            if ambig_cost >= 0 and (has_ambig(mrs) or has_ambig(mqs)):
                var amb = align_two_piece_ambig(mrs, mqs, costs, ambig_cost, win_mem)
                if amb:
                    mid = amb.value().copy()
                else:
                    mid = align_window_relative(aligner, reference, query, mr0, mr1, mq0, mq1, costs, win_mem)
            else:
                mid = align_window_relative(aligner, reference, query, mr0, mr1, mq0, mq1, costs, win_mem)
            for j in range(len(mid)):
                var v = mid[j]
                out.append(pref + v if v >= 0 else -1)
    var r_tail = r_len - suff
    for i in range(suff):
        out.append(r_tail + i)
    return out^


def _pairings_pinned_subset(
    seqs: List[List[UInt8]],
    distinct: List[Int],
    targets: List[Int],
    costs: Costs,
    threads: Int,
    flanks: List[List[UInt8]],
    max_memory: Int,
    full_left_norm: Bool,
    mut partner: List[List[Int]],
    coalesce_cells: Int = 0,
    ambig_cost: Int = -1,
) raises:
    """Aligns `targets` (indices into `distinct`, >= 1) to `seqs[distinct[0]]` using minimap2 pins, cross-allele
    exact window deduplication, and flat largest-first parallel scheduling, writing into `partner[d]`.
    """
    var n_targets = len(targets)
    if n_targets == 0:
        return
    ref reference = seqs[distinct[0]]
    var ref_len = len(reference)
    var has_flanks = len(flanks) == 2
    var left_len = len(flanks[0]) if has_flanks else 0
    var right_len = len(flanks[1]) if has_flanks else 0

    for idx in range(n_targets):
        var d = targets[idx]
        var longest = left_len + max(ref_len, len(seqs[distinct[d]])) + right_len
        if longest >= 1 << POSITION_BITS:
            raise Error(t"pinned alignment: {longest} letters with the flanks, past the 2^{POSITION_BITS} pins reach")

    var whole_ref = _concat3(flanks[0], reference, flanks[1]) if has_flanks else reference.copy()
    var ref_index = ReferenceIndex(whole_ref)
    var found = List[Pins](capacity=n_targets)
    for _ in range(n_targets):
        found.append(Pins())

    var workers = thread_count(threads, n_targets)
    if workers > 1 and n_targets >= 2:
        var found_p = found.unsafe_ptr()
        var taken = Atomic[Int64](0)
        var empty_flank = List[UInt8]()

        def find_pins(
            slot: Int,
        ) {
            mut taken,
            imm n_targets,
            imm targets,
            imm seqs,
            imm distinct,
            imm ref_index,
            imm ref_len,
            imm has_flanks,
            imm flanks,
            imm empty_flank,
            imm found_p,
        }:
            while True:
                var idx = Int(taken.fetch_add(1))
                if idx >= n_targets:
                    return
                var d = targets[idx]
                if has_flanks:
                    found_p[unsafe_offset=idx] = pins_in_context_with_index(
                        ref_index,
                        ref_len,
                        seqs[distinct[d]],
                        flanks[0],
                        flanks[1],
                    )
                else:
                    found_p[unsafe_offset=idx] = pins_in_context_with_index(
                        ref_index,
                        ref_len,
                        seqs[distinct[d]],
                        empty_flank,
                        empty_flank,
                    )

        spread(find_pins, workers, workers)
    else:
        var empty_flank = List[UInt8]()
        for idx in range(n_targets):
            var d = targets[idx]
            if has_flanks:
                found[idx] = pins_in_context_with_index(ref_index, ref_len, seqs[distinct[d]], flanks[0], flanks[1])
            else:
                found[idx] = pins_in_context_with_index(
                    ref_index,
                    ref_len,
                    seqs[distinct[d]],
                    empty_flank,
                    empty_flank,
                )

    # Deduplicate all non-trivial pinned windows across every target sequence.
    var all_refs = List[List[_WindowRef]](length=n_targets, fill=List[_WindowRef]())
    var unique_windows = List[_UniqueWindow]()
    var buckets = Dict[UInt64, Int]()
    var next_in_bucket = List[Int]()
    var total_windows = 0
    var exact_windows = 0
    var ins_windows = 0
    var ref_span = Span(reference)

    for idx in range(n_targets):
        var d = targets[idx]
        ref q = seqs[distinct[d]]
        var q_len = len(q)
        var q_span = Span(q)
        var bounds: List[_WindowRef]
        if coalesce_cells > 0:
            var detour_cells = min(coalesce_cells * 4, 200_000_000)
            var island_cells = min(coalesce_cells * 10, 600_000_000)
            var pruned = _prune_detour_pins(found[idx], ref_len, q_len, detour_cells, island_cells)
            bounds = _coalesce_target_windows(ref_span, q_span, pruned, ref_len, q_len, coalesce_cells)
        else:
            var n_pins = len(found[idx].r)
            var n_win = n_pins + 1
            bounds = List[_WindowRef](capacity=n_win)
            var r0 = 0
            var q0 = 0
            for m in range(n_win):
                var r1 = found[idx].r[m] if m < n_pins else ref_len
                var q1 = found[idx].q[m] if m < n_pins else q_len
                bounds.append(_WindowRef(r0, r1, q0, q1, 0))
                r0 = r1
                q0 = q1
        var n_win = len(bounds)
        var wlist = List[_WindowRef](capacity=n_win)
        for m in range(n_win):
            var r0 = bounds[m].r0
            var r1 = bounds[m].r1
            var q0 = bounds[m].q0
            var q1 = bounds[m].q1
            total_windows += 1
            if q1 == q0:
                wlist.append(_WindowRef(r0, r1, q0, q1, -3))
            elif r1 == r0:
                ins_windows += 1
                wlist.append(_WindowRef(r0, r1, q0, q1, -1))
            elif r1 - r0 == q1 - q0 and ref_span[r0:r1] == q_span[q0:q1]:
                exact_windows += 1
                wlist.append(_WindowRef(r0, r1, q0, q1, -2))
            else:
                var rs = ref_span[r0:r1]
                var qs = q_span[q0:q1]
                var h = _window_hash(rs, qs)
                var hit = buckets.get(h, -1)
                var uid = -1
                while hit >= 0:
                    var uw_d = unique_windows[hit].d
                    var uw_r0 = unique_windows[hit].r0
                    var uw_r1 = unique_windows[hit].r1
                    var uw_q0 = unique_windows[hit].q0
                    var uw_q1 = unique_windows[hit].q1
                    if (
                        (uw_r1 - uw_r0 == r1 - r0)
                        and (uw_q1 - uw_q0 == q1 - q0)
                        and ref_span[uw_r0:uw_r1] == rs
                        and Span(seqs[distinct[uw_d]])[uw_q0:uw_q1] == qs
                    ):
                        uid = hit
                        break
                    hit = next_in_bucket[hit]
                if uid < 0:
                    uid = len(unique_windows)
                    next_in_bucket.append(buckets.get(h, -1))
                    unique_windows.append(_UniqueWindow(d, r0, r1, q0, q1))
                    buckets[h] = uid
                wlist.append(_WindowRef(r0, r1, q0, q1, uid))
        all_refs[idx] = wlist^

    var trace = Trace()
    if trace.on(PINS):
        for idx in range(n_targets):
            var text = String(t"{len(found[idx].r)} pins (reference,query):")
            for m in range(len(found[idx].r)):
                text.write(t" {found[idx].r[m]},{found[idx].q[m]}")
            trace.line(PINS, text)
    if trace.on(REFERENCE):
        trace.line(
            REFERENCE,
            (
                t"pinned windows: {total_windows} total ({exact_windows} exact,"
                t" {ins_windows} ins, {len(unique_windows)} unique aligned)"
            ),
        )

    # Align unique windows largest-first across all worker threads (flat, no nested spread).
    var n_uniq = len(unique_windows)
    var uniq_pairings = List[List[Int]](length=n_uniq, fill=List[Int]())
    if n_uniq > 0:
        var win_order = List[UInt64](capacity=n_uniq)
        for u in range(n_uniq):
            var cells = UInt64(unique_windows[u].r1 - unique_windows[u].r0) * UInt64(
                unique_windows[u].q1 - unique_windows[u].q0
            )
            win_order.append((cells << 20) | UInt64(u))
        sort(win_order)
        win_order.reverse()
        var w_workers = thread_count(threads, n_uniq)
        var use_trim = coalesce_cells > 0
        var base_mem = min(PIN_MEMORY, max_memory)
        var win_mem = base_mem if w_workers <= 1 else min(base_mem, max(256 << 20, max_memory // w_workers))
        if w_workers > 1 and n_uniq >= 2:
            var out_p = uniq_pairings.unsafe_ptr()
            var failed = List[Bool](length=n_uniq, fill=False)
            var flags_p = failed.unsafe_ptr()
            var taken = Atomic[Int64](0)

            def run_unique_win(
                slot: Int,
            ) {
                mut taken,
                imm n_uniq,
                imm win_order,
                imm unique_windows,
                imm seqs,
                imm distinct,
                imm costs,
                imm win_mem,
                imm ambig_cost,
                imm use_trim,
                imm out_p,
                imm flags_p,
            }:
                var aligner = Aligner(warm=False)
                while True:
                    var k = Int(taken.fetch_add(1))
                    if k >= n_uniq:
                        return
                    var u = Int(win_order[k] & 0xFFFFF)
                    var uw = unique_windows[u].copy()
                    try:
                        if use_trim:
                            out_p[unsafe_offset=u] = _align_window_trimmed(
                                aligner,
                                seqs[distinct[0]],
                                seqs[distinct[uw.d]],
                                uw.r0,
                                uw.r1,
                                uw.q0,
                                uw.q1,
                                costs,
                                win_mem,
                                ambig_cost,
                            )
                            continue
                        var rs = Span(seqs[distinct[0]])[uw.r0 : uw.r1]
                        var qs = Span(seqs[distinct[uw.d]])[uw.q0 : uw.q1]
                        if ambig_cost >= 0 and (has_ambig(rs) or has_ambig(qs)):
                            var amb = align_two_piece_ambig(rs, qs, costs, ambig_cost, win_mem)
                            if amb:
                                out_p[unsafe_offset=u] = amb.value().copy()
                                continue
                        out_p[unsafe_offset=u] = align_window_relative(
                            aligner,
                            seqs[distinct[0]],
                            seqs[distinct[uw.d]],
                            uw.r0,
                            uw.r1,
                            uw.q0,
                            uw.q1,
                            costs,
                            win_mem,
                        )
                    except:
                        flags_p[unsafe_offset=u] = True

            spread(run_unique_win, w_workers, w_workers)
            var any_failed = False
            for u in range(n_uniq):
                if failed[u]:
                    any_failed = True
                    break
            if any_failed:
                var aligner = Aligner(warm=False)
                for u in range(n_uniq):
                    if failed[u]:
                        var uw = unique_windows[u].copy()
                        if use_trim:
                            uniq_pairings[u] = _align_window_trimmed(
                                aligner,
                                reference,
                                seqs[distinct[uw.d]],
                                uw.r0,
                                uw.r1,
                                uw.q0,
                                uw.q1,
                                costs,
                                win_mem,
                                ambig_cost,
                            )
                            continue
                        var rs = Span(reference)[uw.r0 : uw.r1]
                        var qs = Span(seqs[distinct[uw.d]])[uw.q0 : uw.q1]
                        if ambig_cost >= 0 and (has_ambig(rs) or has_ambig(qs)):
                            var amb = align_two_piece_ambig(rs, qs, costs, ambig_cost, win_mem)
                            if amb:
                                uniq_pairings[u] = amb.value().copy()
                                continue
                        uniq_pairings[u] = align_window_relative(
                            aligner,
                            reference,
                            seqs[distinct[uw.d]],
                            uw.r0,
                            uw.r1,
                            uw.q0,
                            uw.q1,
                            costs,
                            win_mem,
                        )
        else:
            var aligner = Aligner(warm=False)
            for k in range(n_uniq):
                var u = Int(win_order[k] & 0xFFFFF)
                var uw = unique_windows[u].copy()
                if use_trim:
                    uniq_pairings[u] = _align_window_trimmed(
                        aligner,
                        reference,
                        seqs[distinct[uw.d]],
                        uw.r0,
                        uw.r1,
                        uw.q0,
                        uw.q1,
                        costs,
                        win_mem,
                        ambig_cost,
                    )
                    continue
                var rs = Span(reference)[uw.r0 : uw.r1]
                var qs = Span(seqs[distinct[uw.d]])[uw.q0 : uw.q1]
                if ambig_cost >= 0 and (has_ambig(rs) or has_ambig(qs)):
                    var amb = align_two_piece_ambig(rs, qs, costs, ambig_cost, win_mem)
                    if amb:
                        uniq_pairings[u] = amb.value().copy()
                        continue
                uniq_pairings[u] = align_window_relative(
                    aligner,
                    reference,
                    seqs[distinct[uw.d]],
                    uw.r0,
                    uw.r1,
                    uw.q0,
                    uw.q1,
                    costs,
                    win_mem,
                )

    # Assemble each target's pairing and left-normalize.
    var right_flank = right_len > 0
    var a_workers = thread_count(threads, n_targets)
    if a_workers > 1 and n_targets >= 2:
        var partner_p = partner.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def assemble(
            slot: Int,
        ) {
            mut taken,
            imm n_targets,
            imm targets,
            imm seqs,
            imm distinct,
            imm all_refs,
            imm uniq_pairings,
            imm right_flank,
            imm full_left_norm,
            imm partner_p,
        }:
            while True:
                var idx = Int(taken.fetch_add(1))
                if idx >= n_targets:
                    return
                var d = targets[idx]
                var q_len = len(seqs[distinct[d]])
                var raw = List[Int](capacity=q_len)
                for m in range(len(all_refs[idx])):
                    var wr = all_refs[idx][m].copy()
                    if wr.uniq_id == -3:
                        continue
                    elif wr.uniq_id == -1:
                        for _ in range(wr.q0, wr.q1):
                            raw.append(-1)
                    elif wr.uniq_id == -2:
                        for r_pos in range(wr.r0, wr.r1):
                            raw.append(r_pos)
                    else:
                        ref rel = uniq_pairings[wr.uniq_id]
                        for j in range(len(rel)):
                            var v = rel[j]
                            raw.append(wr.r0 + v if v >= 0 else -1)
                if full_left_norm:
                    partner_p[unsafe_offset=d] = left_normalise_pairing(
                        raw,
                        seqs[distinct[0]],
                        seqs[distinct[d]],
                        allow_trailing=True,
                    )
                else:
                    partner_p[unsafe_offset=d] = _left_aligned(raw, seqs[distinct[0]], seqs[distinct[d]], right_flank)

        spread(assemble, a_workers, a_workers)
    else:
        for idx in range(n_targets):
            var d = targets[idx]
            var q_len = len(seqs[distinct[d]])
            var raw = List[Int](capacity=q_len)
            for m in range(len(all_refs[idx])):
                var wr = all_refs[idx][m].copy()
                if wr.uniq_id == -3:
                    continue
                elif wr.uniq_id == -1:
                    for _ in range(wr.q0, wr.q1):
                        raw.append(-1)
                elif wr.uniq_id == -2:
                    for r_pos in range(wr.r0, wr.r1):
                        raw.append(r_pos)
                else:
                    ref rel = uniq_pairings[wr.uniq_id]
                    for j in range(len(rel)):
                        var v = rel[j]
                        raw.append(wr.r0 + v if v >= 0 else -1)
            if full_left_norm:
                partner[d] = left_normalise_pairing(raw, reference, seqs[distinct[d]], allow_trailing=True)
            else:
                partner[d] = _left_aligned(raw, reference, seqs[distinct[d]], right_flank)

    if coalesce_cells > 0:
        _refine_pin_boundaries(
            seqs,
            distinct,
            targets,
            all_refs,
            costs,
            threads,
            max_memory,
            coalesce_cells,
            ambig_cost,
            partner,
        )


comptime _REFINE_RAD = 1500


def _is_clean_boundary(
    ref_span: Span[UInt8, _],
    q_span: Span[UInt8, _],
    pairing: List[Int],
    q_k: Int,
    margin: Int = 256,
) -> Bool:
    """True if `pairing` forms an exact matching diagonal across `[q_k - margin, q_k + margin)`."""
    var lo = max(0, q_k - margin)
    var hi = min(len(q_span), q_k + margin)
    if lo >= hi:
        return False
    var base_r = pairing[lo]
    if base_r < 0 or base_r + (hi - lo) > len(ref_span):
        return False
    for j in range(lo, hi):
        var r = base_r + (j - lo)
        if pairing[j] != r or ref_span[r] != q_span[j]:
            return False
    return True


def _slice_pairing_cost(
    ref_span: Span[UInt8, _],
    q_span: Span[UInt8, _],
    pairing: List[Int],
    r0: Int,
    r1: Int,
    q0: Int,
    q1: Int,
    costs: Costs,
) -> Int:
    """Exact `karan.Costs` minimization cost of `pairing[q0:q1]` over `ref_span[r0:r1]` and `q_span[q0:q1]`."""
    var total = 0
    var next_ref = r0
    var ins_run = 0
    for j in range(q0, q1):
        var p = pairing[j]
        if p < 0:
            ins_run += 1
            continue
        if ins_run > 0:
            total += _gap_cost(costs, ins_run, False)
            ins_run = 0
        if p > next_ref:
            total += _gap_cost(costs, p - next_ref, True)
        if ref_span[p] != q_span[j]:
            total += costs.mismatch
        next_ref = p + 1
    if ins_run > 0:
        total += _gap_cost(costs, ins_run, False)
    if r1 > next_ref:
        total += _gap_cost(costs, r1 - next_ref, True)
    return total


def _refine_pin_boundaries(
    seqs: List[List[UInt8]],
    distinct: List[Int],
    targets: List[Int],
    all_refs: List[List[_WindowRef]],
    costs: Costs,
    threads: Int,
    max_memory: Int,
    coalesce_cells: Int,
    ambig_cost: Int,
    mut partner: List[List[Int]],
) raises:
    """Deduplicated pin-boundary overlap refinement for unpinned self-pinned alignments.

    Collects strictly disjoint intervals centered on non-clean internal window boundaries, deduplicates identical
    `(ref[r0:r1], q[q0:q1])` subproblems across all targets, aligns them in parallel, and splices back strictly
    when `_slice_pairing_cost` improves.
    """
    var n_targets = len(targets)
    if n_targets == 0:
        return
    ref reference = seqs[distinct[0]]
    var ref_len = len(reference)
    var ref_span = Span(reference)
    var ref_has_n = (ambig_cost >= 0) and has_ambig(ref_span)
    var max_ref_cells = min(coalesce_cells, 30_000_000)

    var all_intervals = List[List[_WindowRef]](length=n_targets, fill=List[_WindowRef]())
    var unique_wins = List[_UniqueWindow]()
    var buckets = Dict[UInt64, Int]()
    var next_in_bucket = List[Int]()

    for idx in range(n_targets):
        var n_win = len(all_refs[idx])
        if n_win < 2:
            continue
        var d = targets[idx]
        ref q = seqs[distinct[d]]
        var q_len = len(q)
        if q_len == 0:
            continue
        var q_span = Span(q)
        if ref_has_n or (ambig_cost >= 0 and has_ambig(q_span)):
            continue
        var prev_qb_anc = -1
        var ivs = List[_WindowRef]()
        for m in range(n_win - 1):
            var wl_uid = all_refs[idx][m].uniq_id
            var wr_uid = all_refs[idx][m + 1].uniq_id
            if wl_uid == -2 and wr_uid == -2:
                continue
            var q_k = all_refs[idx][m].q1
            if q_k <= 0 or q_k >= q_len:
                continue
            if _is_clean_boundary(ref_span, q_span, partner[d], q_k, 256):
                continue

            var lo_lim = max(0, q_k - _REFINE_RAD)
            var qa_anc = -1
            var found_l = False
            var j = min(q_k, q_len - 1)
            while j >= lo_lim:
                if prev_qb_anc >= 0 and j < prev_qb_anc:
                    break
                if partner[d][j] >= 0:
                    qa_anc = j
                    found_l = True
                j -= 1
            var r0: Int
            var q0: Int
            if found_l:
                if prev_qb_anc >= 0 and qa_anc < prev_qb_anc:
                    continue
                r0 = partner[d][qa_anc] + 1
                q0 = qa_anc + 1
            elif lo_lim == 0 and prev_qb_anc < 0:
                r0 = 0
                q0 = 0
            else:
                continue

            var hi_lim = min(q_len - 1, q_k + _REFINE_RAD)
            var qb_anc = -1
            var found_r = False
            var start_r = max(q_k, q0)
            for jr in range(start_r, hi_lim + 1):
                var rp = partner[d][jr]
                if rp >= r0 and jr > q0:
                    var dr = rp - r0
                    var dq = jr - q0
                    if dq == 0 or dr <= max_ref_cells // dq:
                        qb_anc = jr
                        found_r = True
            var r1: Int
            var q1: Int
            if hi_lim == q_len - 1 and (ref_len > r0) and (q_len > q0) and ((ref_len - r0) <= max_ref_cells // (q_len - q0)):
                r1 = ref_len
                q1 = q_len
                qb_anc = q_len
            elif found_r:
                r1 = partner[d][qb_anc]
                q1 = qb_anc
            else:
                continue

            if r0 >= r1 or q0 >= q1 or (r1 - r0) > max_ref_cells // (q1 - q0):
                continue
            prev_qb_anc = qb_anc

            var rs = ref_span[r0:r1]
            var qs = q_span[q0:q1]
            var h = _window_hash(rs, qs)
            var hit = buckets.get(h, -1)
            var uid = -1
            while hit >= 0:
                var uw = unique_wins[hit].copy()
                if (
                    (uw.r1 - uw.r0 == r1 - r0)
                    and (uw.q1 - uw.q0 == q1 - q0)
                    and ref_span[uw.r0 : uw.r1] == rs
                    and Span(seqs[distinct[uw.d]])[uw.q0 : uw.q1] == qs
                ):
                    uid = hit
                    break
                hit = next_in_bucket[hit]
            if uid < 0:
                uid = len(unique_wins)
                next_in_bucket.append(buckets.get(h, -1))
                unique_wins.append(_UniqueWindow(d, r0, r1, q0, q1))
                buckets[h] = uid
            ivs.append(_WindowRef(r0, r1, q0, q1, uid))
        if len(ivs) > 0:
            all_intervals[idx] = ivs^

    var n_uniq = len(unique_wins)
    if n_uniq == 0:
        return

    var uniq_rel = List[List[Int]](length=n_uniq, fill=List[Int]())
    var win_order = List[UInt64](capacity=n_uniq)
    for u in range(n_uniq):
        var cells = UInt64(unique_wins[u].r1 - unique_wins[u].r0) * UInt64(unique_wins[u].q1 - unique_wins[u].q0)
        win_order.append((cells << 20) | UInt64(u))
    sort(win_order)
    win_order.reverse()
    var w_workers = thread_count(threads, n_uniq)
    var base_mem = min(PIN_MEMORY, max_memory)
    var win_mem = base_mem if w_workers <= 1 else min(base_mem, max(256 << 20, max_memory // w_workers))
    if w_workers > 1 and n_uniq >= 2:
        var out_p = uniq_rel.unsafe_ptr()
        var failed = List[Bool](length=n_uniq, fill=False)
        var flags_p = failed.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def run_ref_win(
            slot: Int,
        ) {
            mut taken,
            imm n_uniq,
            imm win_order,
            imm unique_wins,
            imm seqs,
            imm distinct,
            imm costs,
            imm win_mem,
            imm ambig_cost,
            imm out_p,
            imm flags_p,
        }:
            var aligner = Aligner(warm=False)
            while True:
                var k = Int(taken.fetch_add(1))
                if k >= n_uniq:
                    return
                var u = Int(win_order[k] & 0xFFFFF)
                var uw = unique_wins[u].copy()
                try:
                    out_p[unsafe_offset=u] = _align_window_trimmed(
                        aligner,
                        seqs[distinct[0]],
                        seqs[distinct[uw.d]],
                        uw.r0,
                        uw.r1,
                        uw.q0,
                        uw.q1,
                        costs,
                        win_mem,
                        ambig_cost,
                    )
                except:
                    flags_p[unsafe_offset=u] = True

        spread(run_ref_win, w_workers, w_workers)
        var aligner = Aligner(warm=False)
        for u in range(n_uniq):
            if failed[u]:
                var uw = unique_wins[u].copy()
                uniq_rel[u] = _align_window_trimmed(
                    aligner,
                    reference,
                    seqs[distinct[uw.d]],
                    uw.r0,
                    uw.r1,
                    uw.q0,
                    uw.q1,
                    costs,
                    win_mem,
                    ambig_cost,
                )
    else:
        var aligner = Aligner(warm=False)
        for k in range(n_uniq):
            var u = Int(win_order[k] & 0xFFFFF)
            var uw = unique_wins[u].copy()
            uniq_rel[u] = _align_window_trimmed(
                aligner,
                reference,
                seqs[distinct[uw.d]],
                uw.r0,
                uw.r1,
                uw.q0,
                uw.q1,
                costs,
                win_mem,
                ambig_cost,
            )

    for idx in range(n_targets):
        var n_iv = len(all_intervals[idx])
        if n_iv == 0:
            continue
        var d = targets[idx]
        ref q = seqs[distinct[d]]
        var q_span = Span(q)
        var changed = False
        for m in range(n_iv):
            var iv = all_intervals[idx][m].copy()
            var old_c = _slice_pairing_cost(ref_span, q_span, partner[d], iv.r0, iv.r1, iv.q0, iv.q1, costs)
            var new_c = _pairing_cost(ref_span[iv.r0 : iv.r1], q_span[iv.q0 : iv.q1], uniq_rel[iv.uniq_id], costs)
            if new_c < old_c:
                ref rel = uniq_rel[iv.uniq_id]
                for k in range(iv.q1 - iv.q0):
                    var v = rel[k]
                    partner[d][iv.q0 + k] = (iv.r0 + v) if v >= 0 else -1
                changed = True
        if changed:
            partner[d] = left_normalise_pairing(partner[d], reference, q, allow_trailing=True)


def _pairings(
    seqs: List[List[UInt8]],
    distinct: List[Int],
    costs: Costs,
    threads: Int,
    flanks: List[List[UInt8]],
    max_memory: Int = REFERENCE_MEMORY,
    max_exact_cells: Int = 0,
    ambig_cost: Int = -1,
) raises -> List[List[Int]]:
    """For each distinct sequence, the reference letter each of its letters pairs with (-1: inserted)."""
    var n_dist = len(distinct)
    var partner = List[List[Int]](length=n_dist, fill=List[Int]())
    ref reference = seqs[distinct[0]]
    var ref_len = len(reference)
    for i in range(ref_len):
        partner[0].append(i)
    if n_dist <= 1:
        return partner^

    var pinned = len(flanks) == 2
    if pinned:
        var all_targets = List[Int](capacity=n_dist - 1)
        for d in range(1, n_dist):
            all_targets.append(d)
        _pairings_pinned_subset(
            seqs,
            distinct,
            all_targets,
            costs,
            threads,
            flanks,
            max_memory,
            full_left_norm=False,
            partner=partner,
            ambig_cost=ambig_cost,
        )
        return partner^

    var exact_targets = List[Int]()
    var big_targets = List[Int]()
    for d in range(1, n_dist):
        var q_len = len(seqs[distinct[d]])
        if max_exact_cells > 0 and ref_len * q_len > max_exact_cells and max(ref_len, q_len) < (1 << POSITION_BITS):
            big_targets.append(d)
        else:
            exact_targets.append(d)

    if len(big_targets) > 0:
        var empty_flanks = List[List[UInt8]]()
        _pairings_pinned_subset(
            seqs,
            distinct,
            big_targets,
            costs,
            threads,
            empty_flanks,
            max_memory,
            full_left_norm=True,
            partner=partner,
            coalesce_cells=min(max_exact_cells, 65_000_000),
            ambig_cost=ambig_cost,
        )

    if len(exact_targets) > 0:
        var order = List[UInt64](capacity=len(exact_targets))
        for d in exact_targets:
            order.append((UInt64(len(seqs[distinct[d]])) << 32) | UInt64(d))
        sort(order)
        order.reverse()
        var workers = thread_count(threads, len(order))
        var out = partner.unsafe_ptr()
        var failed = List[Bool](length=n_dist, fill=False)
        var flags = failed.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def pair_exact(
            slot: Int,
        ) {
            mut taken,
            imm order,
            imm seqs,
            imm distinct,
            imm costs,
            imm max_memory,
            imm ambig_cost,
            imm out,
            imm flags,
        }:
            var aligner = Aligner(warm=False)
            while True:
                var k = Int(taken.fetch_add(1))
                if k >= len(order):
                    return
                var d = Int(order[k] & 0xFFFFFFFF)
                try:
                    out[unsafe_offset=d] = _onto(
                        aligner,
                        seqs[distinct[0]],
                        seqs[distinct[d]],
                        costs,
                        max_memory,
                        ambig_cost,
                    )
                except:
                    flags[unsafe_offset=d] = True

        spread(pair_exact, workers, workers)
        var any_failed = False
        for d in exact_targets:
            if failed[d]:
                any_failed = True
                break
        if any_failed:
            var aligner = Aligner(warm=False)
            for d in exact_targets:
                if failed[d]:
                    partner[d] = _onto(aligner, reference, seqs[distinct[d]], costs, max_memory, ambig_cost)

    return partner^


def _fall_back(
    seqs: List[List[UInt8]],
    distinct: List[Int],
    mut partner: List[List[Int]],
    fallback: Costs,
    threads: Int = 1,
    max_memory: Int = REFERENCE_MEMORY,
    max_exact_cells: Int = 0,
    ambig_cost: Int = -1,
) raises:
    """`on_reference`'s fallback, re-aligning replaced sequences in parallel over `threads`."""
    var replaced = List[Int]()
    var inserted = 0
    var letters = 0
    var ref_len = len(seqs[distinct[0]])
    for d in range(1, len(distinct)):
        letters += len(seqs[distinct[d]])
        if _replaces(partner[d], ref_len):
            replaced.append(d)
            inserted += _long_inserted(partner[d])
    if len(distinct) <= 1:
        return
    var most = Float64(len(replaced)) >= REPLACED_SEQUENCES * Float64(len(distinct) - 1)
    var trace = Trace()
    if trace.on(REFERENCE):
        if most or Float64(inserted) >= REPLACED_LETTERS * Float64(letters):
            trace.line(
                REFERENCE,
                (
                    t"fallback costs for {len(replaced)} of"
                    t" {len(distinct) - 1} (stretches replaced, {inserted} of"
                    t" {letters} letters inserted)"
                ),
            )
        else:
            trace.line(
                REFERENCE,
                (
                    t"no fallback: {len(replaced)} of"
                    t" {len(distinct) - 1} replace a stretch, inserting"
                    t" {inserted} of {letters} letters"
                ),
            )
    if not (most or Float64(inserted) >= REPLACED_LETTERS * Float64(letters)):
        return

    var exact_targets = List[Int]()
    var big_targets = List[Int]()
    for d in replaced:
        var q_len = len(seqs[distinct[d]])
        if max_exact_cells > 0 and ref_len * q_len > max_exact_cells and max(ref_len, q_len) < (1 << POSITION_BITS):
            big_targets.append(d)
        else:
            exact_targets.append(d)

    if len(big_targets) > 0:
        var empty_flanks = List[List[UInt8]]()
        _pairings_pinned_subset(
            seqs,
            distinct,
            big_targets,
            fallback,
            threads,
            empty_flanks,
            max_memory,
            full_left_norm=True,
            partner=partner,
            coalesce_cells=min(max_exact_cells, 65_000_000),
            ambig_cost=ambig_cost,
        )

    if len(exact_targets) > 0:
        var workers = thread_count(threads, len(exact_targets))
        var run_workers = workers if workers > 1 and len(exact_targets) >= 2 else 1
        var order = List[UInt64](capacity=len(exact_targets))
        for d in exact_targets:
            order.append((UInt64(len(seqs[distinct[d]])) << 32) | UInt64(d))
        sort(order)
        order.reverse()
        var out = partner.unsafe_ptr()
        var failed = List[Bool](length=len(distinct), fill=False)
        var flags = failed.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def fallback_worker(
            slot: Int,
        ) {
            mut taken,
            imm order,
            imm seqs,
            imm distinct,
            imm fallback,
            imm max_memory,
            imm ambig_cost,
            imm out,
            imm flags,
        }:
            var aligner = Aligner(warm=False)
            while True:
                var k = Int(taken.fetch_add(1))
                if k >= len(order):
                    return
                var d = Int(order[k] & 0xFFFFFFFF)
                try:
                    out[unsafe_offset=d] = _onto(
                        aligner,
                        seqs[distinct[0]],
                        seqs[distinct[d]],
                        fallback,
                        max_memory,
                        ambig_cost,
                    )
                except:
                    flags[unsafe_offset=d] = True

        spread(fallback_worker, run_workers, run_workers)
        var any_failed = False
        for d in exact_targets:
            if failed[d]:
                any_failed = True
                break
        if any_failed:
            var aligner = Aligner(warm=False)
            for d in exact_targets:
                if failed[d]:
                    partner[d] = _onto(
                        aligner,
                        seqs[distinct[0]],
                        seqs[distinct[d]],
                        fallback,
                        max_memory,
                        ambig_cost,
                    )


def _replaces(p: List[Int], reference_length: Int) -> Bool:
    var inserted_at = List[Int]()
    var deleted_from = List[Int]()
    var deleted_to = List[Int]()
    var next_ref = 0
    var inserting = 0
    for j in range(len(p)):
        if p[j] < 0:
            inserting += 1
            continue
        if inserting >= REPLACEMENT:
            inserted_at.append(next_ref)
        inserting = 0
        if p[j] - next_ref >= REPLACEMENT:
            deleted_from.append(next_ref)
            deleted_to.append(p[j])
        next_ref = p[j] + 1
    if inserting >= REPLACEMENT:
        inserted_at.append(next_ref)
    if reference_length - next_ref >= REPLACEMENT:
        deleted_from.append(next_ref)
        deleted_to.append(reference_length)
    for at in inserted_at:
        for d in range(len(deleted_from)):
            if at >= deleted_from[d] - REPLACEMENT and at <= deleted_to[d] + REPLACEMENT:
                return True
    return False


def _long_inserted(p: List[Int]) -> Int:
    var total = 0
    var inserting = 0
    for j in range(len(p) + 1):
        if j < len(p) and p[j] < 0:
            inserting += 1
            continue
        if inserting >= REPLACEMENT:
            total += inserting
        inserting = 0
    return total


struct _SlotJob(Copyable, Movable):
    """One insertion slot where multiple sequences insert differing runs that must be sub-aligned."""

    var place: Int
    var members: List[Int]
    var ordered: List[List[UInt8]]
    var at: List[Int]
    var max_len: Int
    var second_len: Int
    var work: Int

    def __init__(
        out self,
        place: Int,
        var members: List[Int],
        var ordered: List[List[UInt8]],
        var at: List[Int],
        max_len: Int,
        second_len: Int,
        work: Int,
    ):
        self.place = place
        self.members = members^
        self.ordered = ordered^
        self.at = at^
        self.max_len = max_len
        self.second_len = second_len
        self.work = work


def _collect_slot_jobs(
    seqs: List[List[UInt8]],
    distinct: List[Int],
    partner: List[List[Int]],
    slot: List[List[Int]],
    slot_width: List[Int],
    active_row: List[Int32],
    starts: List[Int32],
    width: Int,
) -> List[_SlotJob]:
    """Collects independent insertion slots where differing runs must be sub-aligned."""
    var jobs = List[_SlotJob]()
    var n_distinct = len(distinct)
    for place in range(width + 1):
        var row = Int(active_row[place])
        if row < 0:
            continue
        var base = row * n_distinct
        var members = List[Int]()
        var pieces = List[List[UInt8]]()
        for d in range(n_distinct):
            var j = Int(starts[base + d])
            if j < 0:
                continue
            var piece = List[UInt8]()
            while j < len(partner[d]) and partner[d][j] < 0 and slot[d][j] + 1 == place:
                piece.append(seqs[distinct[d]][j])
                j += 1
            members.append(d)
            pieces.append(piece^)
        var differ = False
        for k in range(1, len(pieces)):
            if pieces[k] != pieces[0]:
                differ = True
                break
        if not differ:
            continue
        var longest = 0
        var second = 0
        var sum_len = 0
        for k in range(len(pieces)):
            var lk = len(pieces[k])
            sum_len += lk
            if lk > len(pieces[longest]):
                second = len(pieces[longest])
                longest = k
            elif k != longest and lk > second:
                second = lk
        var max_len = len(pieces[longest])
        var ordered = List[List[UInt8]](capacity=len(pieces))
        var at = List[Int](capacity=len(pieces))
        ordered.append(pieces[longest].copy())
        at.append(longest)
        for k in range(len(pieces)):
            if k != longest:
                ordered.append(pieces[k].copy())
                at.append(k)
        jobs.append(
            _SlotJob(
                place,
                members^,
                ordered^,
                at^,
                max_len,
                second,
                sum_len * max_len,
            )
        )
    return jobs^


def _align_slot_job(
    job: _SlotJob,
    costs: Costs,
    fallback: Optional[Costs],
    threads: Int,
    max_memory: Int,
    max_exact_cells: Int,
    ambig_cost: Int = -1,
) raises -> List[List[UInt8]]:
    # Self-pin giant insertion slots to avoid O(N*M) stalls while keeping short slots exact.
    if (
        job.max_len >= _SELF_PIN_MIN_LEN
        and job.max_len * job.second_len > _SELF_PIN_MIN_CELLS
        and job.max_len < (1 << POSITION_BITS)
    ):
        var empty = List[UInt8]()
        var flanks: List[List[UInt8]] = [empty.copy(), empty.copy()]
        return on_reference(
            job.ordered,
            costs,
            threads,
            fallback=fallback,
            flanks=flanks,
            max_memory=max_memory,
            ambig_cost=ambig_cost,
        )
    return on_reference(
        job.ordered,
        costs,
        threads,
        fallback=fallback,
        max_memory=max_memory,
        max_exact_cells=max_exact_cells,
        ambig_cost=ambig_cost,
    )


def _align_small_slot_reuse(
    mut aligner: Aligner,
    job: _SlotJob,
    costs: Costs,
    fallback: Optional[Costs],
    max_memory: Int,
    max_exact_cells: Int,
    ambig_cost: Int = -1,
) raises -> List[List[UInt8]]:
    """Aligns a small exact insertion slot reusing the caller's `Aligner` (avoids per-slot allocation)."""
    if (
        fallback
        or (
            job.max_len >= _SELF_PIN_MIN_LEN
            and job.max_len * job.second_len > _SELF_PIN_MIN_CELLS
            and job.max_len < (1 << POSITION_BITS)
        )
        or (max_exact_cells > 0 and job.max_len * job.second_len > max_exact_cells)
    ):
        return _align_slot_job(job, costs, fallback, 1, max_memory, max_exact_cells, ambig_cost)
    var n = len(job.ordered)
    if n == 0:
        return List[List[UInt8]]()
    var deduped = _dedup(job.ordered)
    ref distinct = deduped[0]
    ref index_of = deduped[1]
    var n_dist = len(distinct)
    var partner = List[List[Int]](length=n_dist, fill=List[Int]())
    ref reference = job.ordered[distinct[0]]
    for i in range(len(reference)):
        partner[0].append(i)
    for d in range(1, n_dist):
        partner[d] = _onto(aligner, reference, job.ordered[distinct[d]], costs, max_memory, ambig_cost)
    var rows_of = _on_reference_columns(
        job.ordered,
        distinct,
        partner,
        costs,
        None,
        1,
        max_memory,
        max_exact_cells,
        ambig_cost,
    )
    var out = List[List[UInt8]](capacity=n)
    for k in range(n):
        out.append(rows_of[index_of[k]].copy())
    return out^


def _apply_slot_sub(
    job: _SlotJob,
    sub: List[List[UInt8]],
    active_row: List[Int32],
    starts: List[Int32],
    n_distinct: Int,
    mut slot_width: List[Int],
    mut place_in: List[List[Int]],
) raises:
    slot_width[job.place] = len(sub[0])
    var base = Int(active_row[job.place]) * n_distinct
    for t in range(len(job.at)):
        var d = job.members[job.at[t]]
        var j = Int(starts[base + d])
        for col_i in range(len(sub[t])):
            if sub[t][col_i] != GAP:
                place_in[d][j] = col_i
                j += 1


def _on_reference_columns(
    seqs: List[List[UInt8]],
    distinct: List[Int],
    partner: List[List[Int]],
    costs: Costs,
    fallback: Optional[Costs] = None,
    threads: Int = 1,
    max_memory: Int = REFERENCE_MEMORY,
    max_exact_cells: Int = 0,
    ambig_cost: Int = -1,
) raises -> List[List[UInt8]]:
    """The rows of the distinct sequences whose letters `partner` pairs with reference letters (-1: inserted):
    large insertion slots run with all `threads`, small slots run in parallel over `threads`.
    """
    ref c = seqs[distinct[0]]
    var width = len(c)
    var slot = List[List[Int]](capacity=len(distinct))
    var place_in = List[List[Int]](capacity=len(distinct))
    var slot_width = List[Int](length=width + 1, fill=0)
    for d in range(len(distinct)):
        var slots = List[Int](capacity=len(partner[d]))
        var places = List[Int](capacity=len(partner[d]))
        var last = -1
        var run = 0
        for j in range(len(partner[d])):
            if partner[d][j] >= 0:
                slots.append(-2)
                places.append(0)
                last = partner[d][j]
                run = 0
            else:
                slots.append(last)
                places.append(run)
                run += 1
                slot_width[last + 1] = max(slot_width[last + 1], run)
        slot.append(slots^)
        place_in.append(places^)
    var n_distinct = len(distinct)
    var active_row = List[Int32](length=width + 1, fill=-1)
    var n_active = 0
    for place in range(width + 1):
        if slot_width[place] >= 2:
            active_row[place] = Int32(n_active)
            n_active += 1
    var starts = List[Int32](length=n_active * n_distinct, fill=-1)
    if n_active > 0:
        for d in range(n_distinct):
            for j in range(len(partner[d])):
                if partner[d][j] < 0 and (j == 0 or partner[d][j - 1] >= 0 or slot[d][j - 1] != slot[d][j]):
                    var row = Int(active_row[slot[d][j] + 1])
                    if row >= 0:
                        starts[row * n_distinct + d] = Int32(j)

    var jobs = _collect_slot_jobs(seqs, distinct, partner, slot, slot_width, active_row, starts, width)
    var n_jobs = len(jobs)
    if n_jobs > 0:
        var large = List[Int]()
        var small = List[Int]()
        for idx in range(n_jobs):
            if jobs[idx].max_len >= _LARGE_SLOT_LEN or jobs[idx].work >= _LARGE_SLOT_WORK:
                large.append(idx)
            else:
                small.append(idx)
        for idx in large:
            var sub = _align_slot_job(jobs[idx], costs, fallback, threads, max_memory, max_exact_cells, ambig_cost)
            _apply_slot_sub(
                jobs[idx],
                sub,
                active_row,
                starts,
                n_distinct,
                slot_width,
                place_in,
            )
        var n_small = len(small)
        var slot_workers = thread_count(threads, n_small)
        if slot_workers > 1 and n_small >= 2:
            var subs = List[List[List[UInt8]]](length=n_small, fill=List[List[UInt8]]())
            var failed = List[Bool](length=n_small, fill=False)
            var subs_p = subs.unsafe_ptr()
            var failed_p = failed.unsafe_ptr()
            var taken = Atomic[Int64](0)

            def run_slot(
                slot_i: Int,
            ) {
                mut taken,
                imm n_small,
                imm small,
                imm jobs,
                imm costs,
                imm fallback,
                imm max_memory,
                imm max_exact_cells,
                imm ambig_cost,
                imm subs_p,
                imm failed_p,
            }:
                var slot_aligner = Aligner(warm=False)
                while True:
                    var s_idx = Int(taken.fetch_add(1))
                    if s_idx >= n_small:
                        return
                    var idx = small[s_idx]
                    try:
                        subs_p[unsafe_offset=s_idx] = _align_small_slot_reuse(
                            slot_aligner,
                            jobs[idx],
                            costs,
                            fallback,
                            max_memory,
                            max_exact_cells,
                            ambig_cost,
                        )
                    except:
                        failed_p[unsafe_offset=s_idx] = True

            spread(run_slot, slot_workers, slot_workers)
            for s_idx in range(n_small):
                var idx = small[s_idx]
                if failed[s_idx]:
                    subs[s_idx] = _align_slot_job(
                        jobs[idx],
                        costs,
                        fallback,
                        threads,
                        max_memory,
                        max_exact_cells,
                        ambig_cost,
                    )
                _apply_slot_sub(
                    jobs[idx],
                    subs[s_idx],
                    active_row,
                    starts,
                    n_distinct,
                    slot_width,
                    place_in,
                )
        else:
            var slot_aligner = Aligner(warm=False)
            for s_idx in range(n_small):
                var idx = small[s_idx]
                var sub = _align_small_slot_reuse(
                    slot_aligner,
                    jobs[idx],
                    costs,
                    fallback,
                    max_memory,
                    max_exact_cells,
                    ambig_cost,
                )
                _apply_slot_sub(
                    jobs[idx],
                    sub,
                    active_row,
                    starts,
                    n_distinct,
                    slot_width,
                    place_in,
                )

    var column_of_letter = List[Int](length=width, fill=0)
    var slot_start = List[Int](length=width + 1, fill=0)
    var col = 0
    slot_start[0] = 0
    col += slot_width[0]
    for i in range(width):
        column_of_letter[i] = col
        col += 1
        slot_start[i + 1] = col
        col += slot_width[i + 1]
    var n_dist = len(distinct)
    var rows_of = List[List[UInt8]](length=n_dist, fill=List[UInt8]())
    var r_workers = min(threads, n_dist)
    if r_workers > 1 and n_dist * col >= 262144:
        var rows_p = rows_of.unsafe_ptr()

        def build_rows(
            worker: Int,
        ) {
            imm n_dist,
            imm r_workers,
            imm seqs,
            imm distinct,
            imm col,
            imm partner,
            imm column_of_letter,
            imm slot_start,
            imm slot,
            imm place_in,
            imm rows_p,
        }:
            for d in range(worker, n_dist, r_workers):
                ref q = seqs[distinct[d]]
                var row = List[UInt8](length=col, fill=GAP)
                for j in range(len(q)):
                    if partner[d][j] >= 0:
                        row[column_of_letter[partner[d][j]]] = q[j]
                    else:
                        row[slot_start[slot[d][j] + 1] + place_in[d][j]] = q[j]
                rows_p[unsafe_offset=d] = row^

        spread(build_rows, r_workers, r_workers)
    else:
        for d in range(n_dist):
            ref q = seqs[distinct[d]]
            var row = List[UInt8](length=col, fill=GAP)
            for j in range(len(q)):
                if partner[d][j] >= 0:
                    row[column_of_letter[partner[d][j]]] = q[j]
                else:
                    row[slot_start[slot[d][j] + 1] + place_in[d][j]] = q[j]
            rows_of[d] = row^
    return rows_of^


def _onto(
    mut aligner: Aligner,
    c: List[UInt8],
    q: List[UInt8],
    costs: Costs,
    max_memory: Int = REFERENCE_MEMORY,
    ambig_cost: Int = -1,
) raises -> List[Int]:
    """For each letter of `q`, the letter of `c` its exact alignment to `c` pairs it with (-1: inserted), fully
    left-normalized. Falls back to self-pinning if `aligner.align` exceeds `max_memory`.
    """
    if len(q) == 0:
        return List[Int]()
    if len(c) == 0:
        return List[Int](length=len(q), fill=-1)
    if len(c) == len(q) and Span(c) == Span(q):
        var out = List[Int](capacity=len(q))
        for i in range(len(q)):
            out.append(i)
        return out^
    var ends = _trim_common_ends(Span(c), Span(q), ambig_cost)
    var pref = ends[0]
    var suff = ends[1]
    var c_lo = pref
    var c_hi = len(c) - suff
    var q_lo = pref
    var q_hi = len(q) - suff
    var c_mid = Span(c)[c_lo:c_hi]
    var q_mid = Span(q)[q_lo:q_hi]
    var raw: List[Int]
    if pref == 0 and suff == 0:
        if ambig_cost >= 0 and (has_ambig(c_mid) or has_ambig(q_mid)):
            var amb = align_two_piece_ambig(c_mid, q_mid, costs, ambig_cost, max_memory)
            if amb:
                return left_normalise_pairing(amb.value(), c, q, allow_trailing=True)
        try:
            var found = aligner.align(
                c_mid,
                q_mid,
                costs,
                Mode.GLOBAL,
                ties=Ties.LEFT,
                max_memory=max_memory,
            )
            raw = pairing_from_cigar(found.cigar, len(q))
        except e:
            var msg = String(e)
            if ("memory" in msg or "bytes" in msg) and max(len(c), len(q)) < (1 << POSITION_BITS):
                var empty = List[UInt8]()
                var ref_idx = ReferenceIndex(c)
                raw = pinned_pairing_with_index(aligner, ref_idx, c, q, empty, empty, costs, 1)
            else:
                raise e
    else:
        raw = List[Int](capacity=len(q))
        for i in range(pref):
            raw.append(i)
        if q_lo < q_hi:
            if c_lo == c_hi:
                for _ in range(q_lo, q_hi):
                    raw.append(-1)
            else:
                var mid: List[Int]
                var got_mid = False
                if ambig_cost >= 0 and (has_ambig(c_mid) or has_ambig(q_mid)):
                    var amb = align_two_piece_ambig(c_mid, q_mid, costs, ambig_cost, max_memory)
                    if amb:
                        mid = amb.value().copy()
                        got_mid = True
                    else:
                        mid = List[Int]()
                else:
                    mid = List[Int]()
                if not got_mid:
                    try:
                        var found = aligner.align(
                            c_mid,
                            q_mid,
                            costs,
                            Mode.GLOBAL,
                            ties=Ties.LEFT,
                            max_memory=max_memory,
                        )
                        mid = pairing_from_cigar(found.cigar, q_hi - q_lo)
                    except e:
                        var msg = String(e)
                        if ("memory" in msg or "bytes" in msg) and max(len(c), len(q)) < (1 << POSITION_BITS):
                            var empty = List[UInt8]()
                            var ref_idx = ReferenceIndex(c)
                            return left_normalise_pairing(
                                pinned_pairing_with_index(aligner, ref_idx, c, q, empty, empty, costs, 1),
                                c,
                                q,
                                allow_trailing=True,
                            )
                        else:
                            raise e
                for j in range(len(mid)):
                    var v = mid[j]
                    raw.append(c_lo + v if v >= 0 else -1)
        for i in range(suff):
            raw.append(c_hi + i)
    return left_normalise_pairing(raw, c, q, allow_trailing=True)


def _find_subseq(haystack: Span[UInt8, _], needle: Span[UInt8, _], side: Int) -> Int:
    """Exact fragment placement matching `pgrealign/star.py::place_fragment`."""
    var n = len(haystack)
    var m = len(needle)
    if m > n:
        return -1
    if m == 0:
        return 0 if side != FRAG_RIGHT else n
    if side == FRAG_LEFT:
        return 0 if haystack[0:m] == needle else -1
    if side == FRAG_RIGHT:
        return (n - m) if haystack[n - m : n] == needle else -1
    var first = needle[0]
    var limit = n - m + 1
    for i in range(limit):
        if haystack[i] == first and haystack[i : i + m] == needle:
            return i
    return -1


def _onto_fragment_semiglobal(
    mut aligner: Aligner,
    c: List[UInt8],
    q: List[UInt8],
    side: Int,
    costs: Costs,
    max_memory: Int,
) raises -> List[Int]:
    """Aligns one unplaced fragment to the reference semi-globally with a positive match reward."""
    if len(q) == 0:
        return List[Int]()
    if len(c) == 0:
        return List[Int](length=len(q), fill=-1)
    var reward = _match_reward_for_semi_global(costs)
    var base_mode = Mode.INFIX
    if side == FRAG_LEFT:
        base_mode = Mode.PREFIX
    elif side == FRAG_RIGHT:
        base_mode = Mode.SUFFIX
    var mode = base_mode.with_match_score(reward)
    var raw: List[Int]
    try:
        var found = aligner.align(Span(c), Span(q), costs, mode, ties=Ties.LEFT, max_memory=max_memory)
        raw = pairing_from_cigar(found.cigar, len(q))
    except e:
        var msg = String(e)
        if ("memory" in msg or "bytes" in msg) and max(len(c), len(q)) < (1 << POSITION_BITS):
            var empty = List[UInt8]()
            var ref_idx = ReferenceIndex(c)
            raw = pinned_pairing_with_index(aligner, ref_idx, c, q, empty, empty, costs, 1)
        else:
            raise e
    return left_normalise_pairing(raw, c, q, allow_trailing=False)


def _slice_fragment_row(allele_row: List[UInt8], offset: Int, frag_len: Int) -> List[UInt8]:
    """Extracts a fragment's row from a containing allele's aligned row."""
    var out = List[UInt8](length=len(allele_row), fill=GAP)
    var end = offset + frag_len
    var k = 0
    for c in range(len(allele_row)):
        var ch = allele_row[c]
        if ch != GAP:
            if k >= offset and k < end:
                out[c] = ch
            k += 1
    return out^


def _drop_all_gap_columns(mut allele_rows: List[List[UInt8]], mut frag_rows: List[List[UInt8]]):
    var n_a = len(allele_rows)
    var n_f = len(frag_rows)
    if n_a == 0 and n_f == 0:
        return
    var width = len(allele_rows[0]) if n_a > 0 else len(frag_rows[0])
    var keep = List[Int](capacity=width)
    for col in range(width):
        var any_base = False
        for i in range(n_a):
            if allele_rows[i][col] != GAP:
                any_base = True
                break
        if not any_base:
            for i in range(n_f):
                if frag_rows[i][col] != GAP:
                    any_base = True
                    break
        if any_base:
            keep.append(col)
    if len(keep) == width:
        return
    for i in range(n_a):
        var compact = List[UInt8](capacity=len(keep))
        for col in keep:
            compact.append(allele_rows[i][col])
        allele_rows[i] = compact^
    for i in range(n_f):
        var compact = List[UInt8](capacity=len(keep))
        for col in keep:
            compact.append(frag_rows[i][col])
        frag_rows[i] = compact^


def on_reference_with_fragments(
    alleles: List[List[UInt8]],
    fragments: List[List[UInt8]],
    fragment_sides: List[Int],
    costs: Costs,
    threads: Int = 1,
    fallback: Optional[Costs] = None,
    flanks: List[List[UInt8]] = List[List[UInt8]](),
    fragment_global: Bool = True,
    max_memory: Int = REFERENCE_MEMORY,
    max_exact_cells: Int = 0,
    ambig_cost: Int = -1,
) raises -> Tuple[List[List[UInt8]], List[List[UInt8]]]:
    """Reference-anchored MSA of `alleles` (reference first) together with `fragments` (`FRAG_LEFT`, `FRAG_RIGHT`,
    `FRAG_INTERNAL`). Exact fragments inherit the matching allele's merged row; unplaced fragments are aligned to
    `alleles[0]` (globally with shared window dedup by default, matching `pgrealign/star.py`, or semi-globally with
    positive match reward when `fragment_global=False`) and merged into the same insertion slots.
    """
    if threads < 1:
        raise Error(t"on_reference_with_fragments: threads {threads}, must be at least 1")
    if len(flanks) != 0 and len(flanks) != 2:
        raise Error(t"on_reference_with_fragments: expected 0 or 2 flanks, got {len(flanks)}")
    if len(fragments) != len(fragment_sides):
        raise Error(t"on_reference_with_fragments: {len(fragments)} fragments for {len(fragment_sides)} fragment_sides")
    for s in fragment_sides:
        if s != FRAG_LEFT and s != FRAG_RIGHT and s != FRAG_INTERNAL:
            raise Error(t"on_reference_with_fragments: invalid fragment side {s}")
    var n_a = len(alleles)
    var n_f = len(fragments)
    if n_f == 0:
        var a_rows = on_reference(
            alleles,
            costs,
            threads,
            fallback,
            flanks,
            max_memory,
            max_exact_cells,
            ambig_cost,
        )
        return (a_rows^, List[List[UInt8]]())
    if n_a == 0:
        raise Error("on_reference_with_fragments: at least one allele is required when fragments are present")

    var a_dedup = _dedup(alleles)
    ref a_distinct = a_dedup[0]
    ref a_index_of = a_dedup[1]
    var n_a_dist = len(a_distinct)

    # Deduplicate fragments by (seq, side).
    var f_table = SeqDedup()
    var f_index_of = List[Int](capacity=n_f)
    for k in range(n_f):
        f_index_of.append(
            f_table.get_or_add_slot(
                seq_hash(Span(fragments[k]), fragment_sides[k]),
                k,
                fragments,
                fragment_sides[k],
            )
        )
    var f_distinct = List[Int]()
    swap(f_distinct, f_table.rep_id)
    var n_f_dist = len(f_distinct)

    # Exact fragment placement against alleles in input order (matching pgrealign/star.py).
    var placed_allele = List[Int](length=n_f_dist, fill=-1)
    var placed_offset = List[Int](length=n_f_dist, fill=-1)
    var unplaced_f = List[Int]()
    for fd in range(n_f_dist):
        var fi = f_distinct[fd]
        var f_span = Span(fragments[fi])
        var side = fragment_sides[fi]
        var matched = False
        for a in range(n_a):
            var pos = _find_subseq(Span(alleles[a]), f_span, side)
            if pos >= 0:
                placed_allele[fd] = a
                placed_offset[fd] = pos
                matched = True
                break
        if not matched:
            unplaced_f.append(fd)

    var n_unp = len(unplaced_f)
    var combined = List[List[UInt8]](capacity=n_a_dist + n_unp)
    var combined_distinct = List[Int](capacity=n_a_dist + n_unp)
    for d in range(n_a_dist):
        combined.append(alleles[a_distinct[d]].copy())
        combined_distinct.append(d)
    for u in range(n_unp):
        var fd = unplaced_f[u]
        combined.append(fragments[f_distinct[fd]].copy())
        combined_distinct.append(n_a_dist + u)

    var pinned = len(flanks) == 2
    var partner: List[List[Int]]
    if fragment_global:
        # Route alleles + unplaced fragments through the exact same pairing/dedup/fallback path!
        partner = _pairings(
            combined,
            combined_distinct,
            costs,
            threads,
            flanks,
            max_memory,
            max_exact_cells,
            ambig_cost,
        )
        if not pinned:
            if case .some(fb) = fallback:
                _fall_back(
                    combined,
                    combined_distinct,
                    partner,
                    fb,
                    threads,
                    max_memory,
                    max_exact_cells,
                    ambig_cost,
                )
    else:
        var allele_only_seqs = List[List[UInt8]](capacity=n_a_dist)
        var allele_only_dist = List[Int](capacity=n_a_dist)
        for d in range(n_a_dist):
            allele_only_seqs.append(combined[d].copy())
            allele_only_dist.append(d)
        var a_partner = _pairings(
            allele_only_seqs,
            allele_only_dist,
            costs,
            threads,
            flanks,
            max_memory,
            max_exact_cells,
            ambig_cost,
        )
        if not pinned:
            if case .some(fb) = fallback:
                _fall_back(
                    allele_only_seqs,
                    allele_only_dist,
                    a_partner,
                    fb,
                    threads,
                    max_memory,
                    max_exact_cells,
                    ambig_cost,
                )
        partner = List[List[Int]](length=len(combined_distinct), fill=List[Int]())
        for d in range(n_a_dist):
            partner[d] = a_partner[d].copy()
        if n_unp > 0:
            var u_order = List[UInt64](capacity=n_unp)
            for u in range(n_unp):
                u_order.append((UInt64(len(combined[n_a_dist + u])) << 32) | UInt64(u))
            sort(u_order)
            u_order.reverse()
            var u_workers = thread_count(threads, n_unp)
            if u_workers > 1 and n_unp >= 2:
                var partner_p = partner.unsafe_ptr()
                var failed = List[Bool](length=n_unp, fill=False)
                var flags_p = failed.unsafe_ptr()
                var taken = Atomic[Int64](0)

                def run_unp(
                    slot: Int,
                ) {
                    mut taken,
                    imm n_unp,
                    imm u_order,
                    imm n_a_dist,
                    imm combined,
                    imm unplaced_f,
                    imm f_distinct,
                    imm fragment_sides,
                    imm costs,
                    imm max_memory,
                    imm partner_p,
                    imm flags_p,
                }:
                    var aligner = Aligner(warm=False)
                    while True:
                        var k = Int(taken.fetch_add(1))
                        if k >= n_unp:
                            return
                        var u = Int(u_order[k] & 0xFFFFFFFF)
                        var side = fragment_sides[f_distinct[unplaced_f[u]]]
                        try:
                            partner_p[unsafe_offset=n_a_dist + u] = _onto_fragment_semiglobal(
                                aligner,
                                combined[0],
                                combined[n_a_dist + u],
                                side,
                                costs,
                                max_memory,
                            )
                        except:
                            flags_p[unsafe_offset=u] = True

                spread(run_unp, u_workers, u_workers)
                var any_failed = False
                for u in range(n_unp):
                    if failed[u]:
                        any_failed = True
                        break
                if any_failed:
                    var aligner = Aligner(warm=False)
                    for u in range(n_unp):
                        if failed[u]:
                            var side = fragment_sides[f_distinct[unplaced_f[u]]]
                            partner[n_a_dist + u] = _onto_fragment_semiglobal(
                                aligner,
                                combined[0],
                                combined[n_a_dist + u],
                                side,
                                costs,
                                max_memory,
                            )
            else:
                var aligner = Aligner(warm=False)
                for k in range(n_unp):
                    var u = Int(u_order[k] & 0xFFFFFFFF)
                    var side = fragment_sides[f_distinct[unplaced_f[u]]]
                    partner[n_a_dist + u] = _onto_fragment_semiglobal(
                        aligner,
                        combined[0],
                        combined[n_a_dist + u],
                        side,
                        costs,
                        max_memory,
                    )

    var rows_of = _on_reference_columns(
        combined,
        combined_distinct,
        partner,
        costs,
        None if pinned else fallback,
        threads,
        max_memory,
        max_exact_cells,
        ambig_cost,
    )

    var allele_rows = List[List[UInt8]](capacity=n_a)
    for k in range(n_a):
        allele_rows.append(rows_of[a_index_of[k]].copy())

    var frag_rows_d = List[List[UInt8]](length=n_f_dist, fill=List[UInt8]())
    for u in range(n_unp):
        frag_rows_d[unplaced_f[u]] = rows_of[n_a_dist + u].copy()
    for fd in range(n_f_dist):
        if placed_allele[fd] >= 0:
            frag_rows_d[fd] = _slice_fragment_row(
                allele_rows[placed_allele[fd]],
                placed_offset[fd],
                len(fragments[f_distinct[fd]]),
            )

    var frag_rows = List[List[UInt8]](capacity=n_f)
    for k in range(n_f):
        frag_rows.append(frag_rows_d[f_index_of[k]].copy())

    _drop_all_gap_columns(allele_rows, frag_rows)
    return (allele_rows^, frag_rows^)
