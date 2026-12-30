"""Polishing's homopolymer stage: every run of the consensus at the length a homopolymer model finds most likely given
the reads' lengths there, each read on its own strand (`_runs`, shasta2's msa1 repair); without a model, ties
between run lengths taken longer (`_lengthen_ties`)."""

from karan import Aligner

from .bands import PolishScratch, TIE_RUN, _Paths, _Realigned, _code
from .dedup import SeqDedup, seq_hash
from .homopolymer import FLANK_UNKNOWN, STRAND_UNKNOWN, HomopolymerModel, reads_say_one


def _run_lengths(
    paths: _Paths,
    sequences: List[List[UInt8]],
    members: List[Int],
    strands: List[Int],
    s: Int,
    e: Int,
    base: Int,
    mut lengths: List[Int],
    mut on: List[Int],
    mut which: List[Int],
):
    """The length each member reports for the consensus's run `s ..< e` of `base` (code), its strand, and which
    member it is (`which`, its index in `members`)."""
    var length = paths.stride - 1
    var need_start = s - 1 if s > 0 else 0
    var need_end = e + 1 if e < length else length
    var lower_base = UInt8(0x61)
    if base == 1:
        lower_base = UInt8(0x63)
    elif base == 2:
        lower_base = UInt8(0x67)
    elif base == 3:
        lower_base = UInt8(0x74)
    lengths.clear()
    on.clear()
    which.clear()
    for k in range(len(members)):
        if paths.span_start[k] > need_start or paths.span_end[k] < need_end:
            continue
        var seq_p = sequences[members[k]].unsafe_ptr()
        var kb = k * paths.stride
        var a = Int(paths.enter[kb + s])
        var b = Int(paths.leave[kb + e])
        while a < b and (seq_p[unsafe_offset=a] | 0x20) != lower_base:
            a += 1
        while b > a and (seq_p[unsafe_offset=b - 1] | 0x20) != lower_base:
            b -= 1
        var pure = True
        for j in range(a, b):
            if (seq_p[unsafe_offset=j] | 0x20) != lower_base:
                pure = False
                break
        if not pure:
            continue
        if s > 0:
            var at = Int(paths.leave[kb + s - 1])
            if at >= Int(paths.enter[kb + s]) or (seq_p[unsafe_offset=at] | 0x20) == lower_base:
                continue
        if e < length:
            var at = Int(paths.leave[kb + e])
            if at >= Int(paths.enter[kb + e + 1]) or (seq_p[unsafe_offset=at] | 0x20) == lower_base:
                continue
        lengths.append(b - a)
        which.append(k)
        var r = members[k]
        on.append(strands[r] if r < len(strands) else STRAND_UNKNOWN)


def _lengthen_ties(
    mut aligner: Aligner,
    var current: List[UInt8],
    sequences: List[List[UInt8]],
    unique: List[Int],
    anchors: List[Int],
    weight: List[Int],
    mut realigned: _Realigned,
    mut scratch: PolishScratch,
    threads: Int = 1,
) raises -> List[UInt8]:
    """Every run of one letter at least `TIE_RUN` long one letter longer where that leaves the sequences' summed
    edit distance as it is."""
    ref paths = scratch.paths
    paths.fill(aligner, realigned, current, sequences, unique, anchors, weight, threads=threads)
    var base = paths.total
    var run_s = List[Int]()
    var run_e = List[Int]()
    var run_base = List[Int]()
    var run_lb = List[UInt8]()
    var i = 0
    while i < len(current):
        var e = i + 1
        while e < len(current) and current[e] == current[i]:
            e += 1
        var code = _code(current[i])
        if e - i >= TIE_RUN and code < 4:
            run_s.append(i)
            run_e.append(e)
            run_base.append(code)
            run_lb.append(current[i] | 0x20)
        i = e
    var n_runs = len(run_s)
    var balance = List[Int](length=n_runs, fill=0)
    var seen_any = List[Bool](length=n_runs, fill=False)
    var length = paths.stride - 1
    var enter_p = paths.enter.unsafe_ptr()
    var leave_p = paths.leave.unsafe_ptr()
    for k in range(len(unique)):
        var ss = paths.span_start[k]
        var se = paths.span_end[k]
        var kb = k * paths.stride
        var seq_p = sequences[unique[k]].unsafe_ptr()
        var w = weight[k] if len(weight) > 0 else 1
        var r_idx = 0
        while r_idx < n_runs:
            var rs = run_s[r_idx]
            var re = run_e[r_idx]
            var need_s = rs - 1 if rs > 0 else 0
            if need_s < ss:
                r_idx += 1
                continue
            var need_e = re + 1 if re < length else length
            if need_e > se:
                break
            var lb = run_lb[r_idx]
            var a = Int(enter_p[unsafe_offset=kb + rs])
            var b = Int(leave_p[unsafe_offset=kb + re])
            while a < b and (seq_p[unsafe_offset=a] | 0x20) != lb:
                a += 1
            while b > a and (seq_p[unsafe_offset=b - 1] | 0x20) != lb:
                b -= 1
            var pure = True
            for j in range(a, b):
                if (seq_p[unsafe_offset=j] | 0x20) != lb:
                    pure = False
                    break
            if pure:
                if rs > 0:
                    var at = Int(leave_p[unsafe_offset=kb + rs - 1])
                    if at >= Int(enter_p[unsafe_offset=kb + rs]) or (seq_p[unsafe_offset=at] | 0x20) == lb:
                        pure = False
                if pure and re < length:
                    var at = Int(leave_p[unsafe_offset=kb + re])
                    if at >= Int(enter_p[unsafe_offset=kb + re + 1]) or (seq_p[unsafe_offset=at] | 0x20) == lb:
                        pure = False
            if pure:
                seen_any[r_idx] = True
                balance[r_idx] += w if (b - a) > (re - rs) else -w
            r_idx += 1
    var ties = List[Tuple[Int, Int]]()
    for r_idx in range(n_runs):
        if seen_any[r_idx] and balance[r_idx] == 0:
            ties.append((run_s[r_idx], run_e[r_idx]))
    if len(ties) >= 2:
        var batched = List[UInt8](capacity=len(current) + len(ties))
        var at = 0
        for t in ties:
            var start = t[0]
            var end = t[1]
            for k in range(at, end):
                batched.append(current[k])
            batched.append(current[start])
            at = end
        for k in range(at, len(current)):
            batched.append(current[k])
        paths.fill(aligner, realigned, batched, sequences, unique, anchors, weight, threads=threads)
        if paths.total == base:
            return batched^
    var shift = 0
    for t in ties:
        var start = t[0] + shift
        var end = t[1] + shift
        var longer = List[UInt8](capacity=len(current) + 1)
        for k in range(end):
            longer.append(current[k])
        longer.append(current[start])
        for k in range(end, len(current)):
            longer.append(current[k])
        paths.fill(aligner, realigned, longer, sequences, unique, anchors, weight, threads=threads)
        if paths.total == base:
            current = longer^
            shift += 1
    return current^


def _runs(
    mut aligner: Aligner,
    var consensus: List[UInt8],
    sequences: List[List[UInt8]],
    members: List[Int],
    anchors: List[Int],
    model: HomopolymerModel,
    strands: List[Int],
    mut realigned: _Realigned,
    mut scratch: PolishScratch,
    threads: Int = 1,
) raises -> List[UInt8]:
    """Every run of two letters or more in `consensus` at its most likely length under `model`."""
    var length = len(consensus)
    ref paths = scratch.paths
    paths.fill(aligner, realigned, consensus, sequences, members, anchors, threads=threads)
    var cons_p = consensus.unsafe_ptr()
    var run_s = List[Int]()
    var run_e = List[Int]()
    var run_base = List[Int]()
    var run_lb = List[UInt8]()
    var s = 0
    while s < length:
        var ch = cons_p[unsafe_offset=s]
        var e = s + 1
        while e < length and cons_p[unsafe_offset=e] == ch:
            e += 1
        var base = _code(ch)
        if e - s >= 2 and base <= 3:
            run_s.append(s)
            run_e.append(e)
            run_base.append(base)
            run_lb.append(ch | 0x20)
        s = e
    var n_runs = len(run_s)
    if n_runs == 0:
        return consensus^
    var out = List[UInt8](capacity=length + length // 8)
    var n_mem = len(members)
    var total_slots = n_runs * n_mem
    ref packed = scratch.which
    packed.resize(unsafe_uninit_length=total_slots)
    var counts = List[Int](length=n_runs, fill=0)
    var pk_p = packed.unsafe_ptr()
    var cnt_p = counts.unsafe_ptr()
    var rs_p = run_s.unsafe_ptr()
    var re_p = run_e.unsafe_ptr()
    var rb_p = run_base.unsafe_ptr()
    var lb_p = run_lb.unsafe_ptr()
    var enter_p = paths.enter.unsafe_ptr()
    var leave_p = paths.leave.unsafe_ptr()
    var ss_p = paths.span_start.unsafe_ptr()
    var se_p = paths.span_end.unsafe_ptr()
    var mem_p = members.unsafe_ptr()
    var stride = paths.stride
    var has_strands = len(strands) > 0
    var n_strands = len(strands)
    var kb = 0
    for k in range(n_mem):
        var ss = ss_p[unsafe_offset=k]
        var se = se_p[unsafe_offset=k]
        var r_mem = mem_p[unsafe_offset=k]
        var seq_p = sequences[r_mem].unsafe_ptr()
        var raw_s = strands[r_mem] if (has_strands and r_mem < n_strands) else STRAND_UNKNOWN
        var st = raw_s if (raw_s == 0 or raw_s == 1) else STRAND_UNKNOWN
        var r_idx = 0
        while r_idx < n_runs:
            var rs = rs_p[unsafe_offset=r_idx]
            var re = re_p[unsafe_offset=r_idx]
            var need_s = rs - 1 if rs > 0 else 0
            if need_s < ss:
                r_idx += 1
                continue
            var need_e = re + 1 if re < length else length
            if need_e > se:
                break
            var lb = lb_p[unsafe_offset=r_idx]
            var enter_rs = Int(enter_p[unsafe_offset=kb + rs])
            var leave_re = Int(leave_p[unsafe_offset=kb + re])
            var a = enter_rs
            var b = leave_re
            while a < b and (seq_p[unsafe_offset=a] | 0x20) != lb:
                a += 1
            while b > a and (seq_p[unsafe_offset=b - 1] | 0x20) != lb:
                b -= 1
            var pure = True
            for j in range(a + 1, b - 1):
                if (seq_p[unsafe_offset=j] | 0x20) != lb:
                    pure = False
                    break
            if pure:
                if rs > 0:
                    var pos = Int(leave_p[unsafe_offset=kb + rs - 1])
                    if pos >= enter_rs or (seq_p[unsafe_offset=pos] | 0x20) == lb:
                        pure = False
                if pure and re < length:
                    var pos = leave_re
                    if pos >= Int(enter_p[unsafe_offset=kb + re + 1]) or (seq_p[unsafe_offset=pos] | 0x20) == lb:
                        pure = False
            if pure:
                var c = cnt_p[unsafe_offset=r_idx]
                pk_p[unsafe_offset=r_idx * n_mem + c] = ((b - a) << 2) | st
                cnt_p[unsafe_offset=r_idx] = c + 1
            r_idx += 1
        kb += stride
    ref r_lens = scratch.lengths
    ref r_on = scratch.on
    r_lens.reserve(n_mem)
    r_on.reserve(n_mem)
    var at = 0
    for r_idx in range(n_runs):
        var rs = rs_p[unsafe_offset=r_idx]
        var re = re_p[unsafe_offset=r_idx]
        for i in range(at, rs):
            out.append(cons_p[unsafe_offset=i])
        var base = rb_p[unsafe_offset=r_idx]
        var left = _code(cons_p[unsafe_offset=rs - 1]) if rs > 0 else FLANK_UNKNOWN
        var right = _code(cons_p[unsafe_offset=re]) if re < length else FLANK_UNKNOWN
        var c = cnt_p[unsafe_offset=r_idx]
        r_lens.resize(unsafe_uninit_length=c)
        r_on.resize(unsafe_uninit_length=c)
        var rl_p = r_lens.unsafe_ptr()
        var ro_p = r_on.unsafe_ptr()
        var row_off = r_idx * n_mem
        for j in range(c):
            var v = pk_p[unsafe_offset=row_off + j]
            rl_p[unsafe_offset=j] = v >> 2
            ro_p[unsafe_offset=j] = v & 3
        var n = re - rs
        if reads_say_one(r_lens):
            n = 1
        elif c > 0 and model.covers(base, _median(r_lens)):
            var best = model.most_likely_with_scratch(
                base, left, right, r_lens, r_on, scratch.hl_scores, scratch.hl_cnt
            )
            if best >= 2:
                n = best
        var ch = cons_p[unsafe_offset=rs]
        for _ in range(n):
            out.append(ch)
        at = re
    for i in range(at, length):
        out.append(cons_p[unsafe_offset=i])
    return out^


def _median(values: List[Int]) -> Int:
    """The lower median of `values` (not empty)."""
    var sorted_values = values.copy()
    sort(sorted_values)
    return sorted_values[(len(sorted_values) - 1) // 2]


def _groups(
    sequences: List[List[UInt8]],
    members: List[Int],
    anchors: List[Int],
    mut unique: List[Int],
    mut weight: List[Int],
    mut same_as: List[Int],
) raises:
    """`members` grouped by letters and anchor: the first of each group in `unique` (in the order they come), how
    many it stands for in `weight`, and per sequence the first of its group in `same_as` (itself if not a member)."""
    var table = SeqDedup()
    unique.clear()
    weight.clear()
    same_as = List[Int](capacity=len(sequences))
    for r in range(len(sequences)):
        same_as.append(r)
    for r in members:
        var anchor = anchors[r] if len(anchors) > 0 else 0
        var h = seq_hash(Span(sequences[r]), anchor)
        var prev_count = len(table.rep_id)
        var slot = table.get_or_add_slot(h, r, sequences, anchor)
        if slot == prev_count:
            unique.append(r)
            weight.append(1)
        else:
            weight[slot] += 1
            same_as[r] = unique[slot]
