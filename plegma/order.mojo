"""The order sequences join the graph: abPOA's guide order, from the similarity of their minimizers.

Each sequence's minimizers (sporos, canonical k-mers) form a multiset; two sequences' similarity is the multiset
Jaccard index of theirs. The most similar pair goes first, then each time the sequence most similar in total to
those already placed.
"""

from std.atomic import Atomic

from karan.common import spread, thread_count
from sporos.alphabet import CodeBuffer
from sporos.minimizers import minimizer_positions_from_codes
from sporos.window import PADDING

from .dedup import SeqDedup, seq_hash


def _minimizer_keys(seq: Span[UInt8, _], k: Int, w: Int) raises -> List[UInt64]:
    """The 2-bit forward k-mers at the sequence's minimizer positions, sorted (a multiset)."""
    if k < 1 or k > 31:
        raise Error(t"guide order: k {k} past 1..31 (a k-mer's 2k bits and a spare in 64)")
    var keys = List[UInt64]()
    if len(seq) < k + w - 1:  # one full window: w k-mers
        return keys^
    var sp = seq.unsafe_ptr()
    var n = len(seq)
    var has_u = False
    for i in range(n):
        if (sp[unsafe_offset=i] | 0x20) == 0x75:
            has_u = True
            break
    var codes = CodeBuffer.encode(seq, PADDING)
    var cp = codes.unsafe_ptr()
    var positions = minimizer_positions_from_codes(cp, n, k=k, w=w)
    keys.reserve(len(positions))
    if not has_u:
        for p in positions:
            var start = Int(p)
            var key = UInt64(0)
            var ok = True
            for i in range(k):
                var code = cp[unsafe_offset=start + i]
                if code > 3:
                    ok = False
                    break
                key = (key << 2) | UInt64(code)
            if ok:
                keys.append(key)
    else:
        for p in positions:
            var start = Int(p)
            var key = UInt64(0)
            var ok = True
            for i in range(k):
                var code = cp[unsafe_offset=start + i]
                if code > 3 or (code == 3 and (sp[unsafe_offset=start + i] | 0x20) == 0x75):
                    ok = False
                    break
                key = (key << 2) | UInt64(code)
            if ok:
                keys.append(key)
    sort(keys)
    return keys^


def _shared(a: List[UInt64], b: List[UInt64]) -> Int:
    """The size of the multiset intersection of two sorted lists."""
    var i = 0
    var j = 0
    var count = 0
    while i < len(a) and j < len(b):
        if a[i] == b[j]:
            count += 1
            i += 1
            j += 1
        elif a[i] < b[j]:
            i += 1
        else:
            j += 1
    return count


def _before(a: List[UInt8], b: List[UInt8]) -> Bool:
    """A content order on sequences, for ties: the longer first, then the first in letter order (identical ones are
    interchangeable)."""
    if len(a) != len(b):
        return len(a) > len(b)
    for i in range(len(a)):
        if a[i] != b[i]:
            return a[i] < b[i]
    return False


def _ranks_subset(seqs: List[List[UInt8]], reads: List[Int]) -> List[Int]:
    """Each `reads[i]`'s place in `_before`'s order via bottom-up merge sort (O(n log n))."""
    var n = len(reads)
    var order = List[Int](capacity=n)
    var buf = List[Int](length=n, fill=0)
    for i in range(n):
        order.append(i)
    var width = 1
    while width < n:
        var left = 0
        while left < n:
            var mid = min(left + width, n)
            var right = min(left + 2 * width, n)
            var a = left
            var b = mid
            var dst = left
            while a < mid and b < right:
                if not _before(seqs[reads[order[b]]], seqs[reads[order[a]]]):
                    buf[dst] = order[a]
                    a += 1
                else:
                    buf[dst] = order[b]
                    b += 1
                dst += 1
            while a < mid:
                buf[dst] = order[a]
                a += 1
                dst += 1
            while b < right:
                buf[dst] = order[b]
                b += 1
                dst += 1
            left += 2 * width
        for i in range(n):
            order[i] = buf[i]
        width *= 2
    var ranks = List[Int](length=n, fill=0)
    for k in range(1, n):
        var apart = _before(seqs[reads[order[k - 1]]], seqs[reads[order[k]]])
        ranks[order[k]] = ranks[order[k - 1]] + (1 if apart else 0)
    return ranks^


def _ranks(seqs: List[List[UInt8]]) -> List[Int]:
    var reads = List[Int](capacity=len(seqs))
    for i in range(len(seqs)):
        reads.append(i)
    return _ranks_subset(seqs, reads)


def guide_order_subset(
    seqs: List[List[UInt8]], reads: List[Int], k: Int = 19, w: Int = 10, threads: Int = 1
) raises -> List[Int]:
    """Zero-copy `guide_order` over the subset indices `reads` of `seqs`, returning the ordered subset indices."""
    if k < 1 or k > 31:
        raise Error(t"guide order: k {k} past 1..31 (a k-mer's 2k bits and a spare in 64)")
    if w < 1:
        raise Error(t"guide order: a window of {w} k-mers holds no minimizer")
    var n = len(reads)
    if n <= 2:
        var out = List[Int](capacity=n)
        for i in range(n):
            out.append(reads[i])
        if n == 2 and _before(seqs[reads[1]], seqs[reads[0]]):
            out.reverse()
        return out^
    var dedup = SeqDedup()
    var group_members = List[List[Int]]()
    for r in reads:
        var h = seq_hash(Span(seqs[r]))
        var prev_u = len(dedup.rep_id)
        var slot = dedup.get_or_add_slot(h, r, seqs)
        if slot == prev_u:
            group_members.append([r])
        else:
            group_members[slot].append(r)
    var u = len(dedup.rep_id)
    if u == 1:
        return group_members[0].copy()
    ref uniq_reads = dedup.rep_id
    var keys = List[List[UInt64]](length=u, fill=List[UInt64]())
    var workers = thread_count(threads, u)
    var extract_workers = workers if workers > 1 and u >= 8 else 1
    var keys_p = keys.unsafe_ptr()
    var failed = List[Bool](length=u, fill=False)
    var failed_p = failed.unsafe_ptr()
    var taken = Atomic[Int64](0)

    def extract(slot: Int) {mut taken, imm u, imm seqs, imm uniq_reads, imm k, imm w, imm keys_p, imm failed_p}:
        while True:
            var i = Int(taken.fetch_add(1))
            if i >= u:
                return
            try:
                keys_p[unsafe_offset=i] = _minimizer_keys(Span(seqs[uniq_reads[i]]), k, w)
            except:
                failed_p[unsafe_offset=i] = True

    spread(extract, extract_workers, extract_workers)
    for i in range(u):
        if failed[i]:
            keys[i] = _minimizer_keys(Span(seqs[uniq_reads[i]]), k, w)
    var similar = List[Float64](length=u * u, fill=0.0)
    var pair_workers = workers if workers > 1 and u >= 16 else 1
    var sim_p = similar.unsafe_ptr()
    var pair_taken = Atomic[Int64](0)

    def pairwise(slot: Int) {mut pair_taken, imm u, imm keys, imm sim_p}:
        while True:
            var i = Int(pair_taken.fetch_add(1))
            if i >= u:
                return
            for j in range(i + 1, u):
                var both = _shared(keys[i], keys[j])
                var either = len(keys[i]) + len(keys[j]) - both
                var value = Float64(both) / Float64(either) if either > 0 else 0.0
                sim_p[unsafe_offset=i * u + j] = value

    spread(pairwise, pair_workers, pair_workers)
    for i in range(u):
        similar[i * u + i] = 1.0 if len(keys[i]) > 0 else 0.0
        for j in range(i + 1, u):
            similar[j * u + i] = similar[i * u + j]
    var ranks = _ranks_subset(seqs, uniq_reads)
    var best = -1.0
    var first = 0
    var second = 0 if len(group_members[0]) >= 2 else 1
    for i in range(u):
        if len(group_members[i]) >= 2:
            var self_val = similar[i * u + i]
            if self_val > best or (
                self_val == best
                and (ranks[i] < ranks[first] or (ranks[i] == ranks[first] and ranks[i] < ranks[second]))
            ):
                best = self_val
                first = i
                second = i
        for j in range(i + 1, u):
            var value = similar[i * u + j]
            var a = i if ranks[i] < ranks[j] else j
            var b = j if a == i else i
            if value > best or (
                value == best and (ranks[a] < ranks[first] or (ranks[a] == ranks[first] and ranks[b] < ranks[second]))
            ):
                best = value
                first = a
                second = b
    var out = List[Int](capacity=n)
    var used = List[Int](length=u, fill=0)
    var total = List[Float64](length=u, fill=0.0)
    for x in [first, second]:
        out.append(group_members[x][used[x]])
        used[x] += 1
        for i in range(u):
            total[i] += similar[x * u + i]
    while len(out) < n:
        var pick = -1
        for i in range(u):
            if used[i] >= len(group_members[i]):
                continue
            if pick < 0 or total[i] > total[pick] or (total[i] == total[pick] and ranks[i] < ranks[pick]):
                pick = i
        out.append(group_members[pick][used[pick]])
        used[pick] += 1
        for i in range(u):
            total[i] += similar[pick * u + i]
    return out^


def guide_order(seqs: List[List[UInt8]], k: Int = 19, w: Int = 10, threads: Int = 1) raises -> List[Int]:
    """abPOA's progressive order of `seqs`: the most similar pair by minimizer multiset Jaccard first, then repeatedly
    the sequence with the highest summed similarity to those placed. Of the first pair, and in ties, the sequences
    decide, not their places in `seqs` (`_before`: the longer, then the first in letter order), so the order is the
    same however the reads come: abPOA's (the earlier first, ties to the earlier) made a read set's consensus
    depend on its input order. (The pair's more central read first instead cost a simulated set a letter.)"""
    var reads = List[Int](capacity=len(seqs))
    for i in range(len(seqs)):
        reads.append(i)
    return guide_order_subset(seqs, reads, k, w, threads)
