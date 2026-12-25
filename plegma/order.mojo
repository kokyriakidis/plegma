"""The order sequences join the graph: abPOA's guide order, from the similarity of their minimizers.

Each sequence's minimizers (sporos, canonical k-mers) form a multiset; two sequences' similarity is the multiset
Jaccard index of theirs. The most similar pair goes first, then each time the sequence most similar in total to
those already placed.
"""

from std.atomic import Atomic

from karan.common import spread, thread_count
from sporos import minimizer_positions

from .alphabet import encode_base


def _minimizer_keys(seq: Span[UInt8, _], k: Int, w: Int) raises -> List[UInt64]:
    """The 2-bit forward k-mers at the sequence's minimizer positions, sorted (a multiset)."""
    if k < 1 or k > 31:
        raise Error(t"guide order: k {k} past 1..31 (a k-mer's 2k bits and a spare in 64)")
    var keys = List[UInt64]()
    if len(seq) < k + w - 1:  # one full window: w k-mers
        return keys^
    var positions = minimizer_positions(seq, k=k, w=w)
    for p in positions:
        var key = UInt64(0)
        var ok = True
        for i in range(k):
            var code = encode_base(seq[Int(p) + i])
            if code > 3:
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
    var order = List[Int]()
    if n <= 2:
        for i in range(n):
            order.append(reads[i])
        if n == 2 and _before(seqs[reads[1]], seqs[reads[0]]):
            order.reverse()
        return order^
    var keys = List[List[UInt64]](length=n, fill=List[UInt64]())
    var workers = thread_count(threads, n)
    var extract_workers = workers if workers > 1 and n >= 8 else 1
    var keys_p = keys.unsafe_ptr()
    var failed = List[Bool](length=n, fill=False)
    var failed_p = failed.unsafe_ptr()
    var taken = Atomic[Int64](0)

    def extract(slot: Int) {mut taken, imm n, imm seqs, imm reads, imm k, imm w, imm keys_p, imm failed_p}:
        while True:
            var i = Int(taken.fetch_add(1))
            if i >= n:
                return
            try:
                keys_p[unsafe_offset=i] = _minimizer_keys(Span(seqs[reads[i]]), k, w)
            except:
                failed_p[unsafe_offset=i] = True

    spread(extract, extract_workers, extract_workers)
    for i in range(n):
        if failed[i]:
            keys[i] = _minimizer_keys(Span(seqs[reads[i]]), k, w)
    var similar = List[Float64](length=n * n, fill=0.0)
    var pair_workers = workers if workers > 1 and n >= 16 else 1
    var sim_p = similar.unsafe_ptr()
    var pair_taken = Atomic[Int64](0)

    def pairwise(slot: Int) {mut pair_taken, imm n, imm keys, imm sim_p}:
        while True:
            var i = Int(pair_taken.fetch_add(1))
            if i >= n:
                return
            for j in range(i + 1, n):
                var both = _shared(keys[i], keys[j])
                var either = len(keys[i]) + len(keys[j]) - both
                var value = Float64(both) / Float64(either) if either > 0 else 0.0
                sim_p[unsafe_offset=i * n + j] = value

    spread(pairwise, pair_workers, pair_workers)
    for i in range(n):
        for j in range(i + 1, n):
            similar[j * n + i] = similar[i * n + j]
    var ranks = _ranks_subset(seqs, reads)
    var best = -1.0
    var first = 0
    var second = 1
    for i in range(n):
        for j in range(i + 1, n):
            var value = similar[i * n + j]
            var a = i if ranks[i] < ranks[j] else j
            var b = j if a == i else i
            if value > best or (
                value == best and (ranks[a] < ranks[first] or (ranks[a] == ranks[first] and ranks[b] < ranks[second]))
            ):
                best = value
                first = a
                second = b
    var placed = List[Bool](length=n, fill=False)
    var total = List[Float64](length=n, fill=0.0)
    for x in [first, second]:
        order.append(x)
        placed[x] = True
        for i in range(n):
            total[i] += similar[x * n + i]
    while len(order) < n:
        var pick = -1
        for i in range(n):
            if placed[i]:
                continue
            if pick < 0 or total[i] > total[pick] or (total[i] == total[pick] and ranks[i] < ranks[pick]):
                pick = i
        order.append(pick)
        placed[pick] = True
        for i in range(n):
            total[i] += similar[pick * n + i]
    var out = List[Int](capacity=n)
    for idx in order:
        out.append(reads[idx])
    return out^


def guide_order(seqs: List[List[UInt8]], k: Int = 19, w: Int = 10, threads: Int = 1) raises -> List[Int]:
    """abPOA's progressive order of `seqs`: the most similar pair by minimizer multiset Jaccard first, then repeatedly
    the sequence with the highest summed similarity to those placed. Of the first pair, and in ties, the sequences
    decide, not their places in `seqs` (`_before`: the longer, then the first in letter order), so the order is the
    same however the reads come: abPOA's (the earlier first, ties to the earlier) made a read set's consensus
    depend on its input order. (The pair's more central read first instead cost a simulated set a letter.)"""
    if k < 1 or k > 31:
        raise Error(t"guide order: k {k} past 1..31 (a k-mer's 2k bits and a spare in 64)")
    if w < 1:
        raise Error(t"guide order: a window of {w} k-mers holds no minimizer")
    var n = len(seqs)
    var order = List[Int]()
    if n <= 2:
        for i in range(n):
            order.append(i)
        if n == 2 and _before(seqs[1], seqs[0]):
            order.reverse()
        return order^
    var keys = List[List[UInt64]](length=n, fill=List[UInt64]())
    var workers = thread_count(threads, n)
    var extract_workers = workers if workers > 1 and n >= 8 else 1
    var keys_p = keys.unsafe_ptr()
    var failed = List[Bool](length=n, fill=False)
    var failed_p = failed.unsafe_ptr()
    var taken = Atomic[Int64](0)

    def extract(slot: Int) {mut taken, imm n, imm seqs, imm k, imm w, imm keys_p, imm failed_p}:
        while True:
            var i = Int(taken.fetch_add(1))
            if i >= n:
                return
            try:
                keys_p[unsafe_offset=i] = _minimizer_keys(Span(seqs[i]), k, w)
            except:
                failed_p[unsafe_offset=i] = True

    spread(extract, extract_workers, extract_workers)
    for i in range(n):
        if failed[i]:
            keys[i] = _minimizer_keys(Span(seqs[i]), k, w)
    var similar = List[Float64](length=n * n, fill=0.0)
    var pair_workers = workers if workers > 1 and n >= 16 else 1
    var sim_p = similar.unsafe_ptr()
    var pair_taken = Atomic[Int64](0)

    def pairwise(slot: Int) {mut pair_taken, imm n, imm keys, imm sim_p}:
        while True:
            var i = Int(pair_taken.fetch_add(1))
            if i >= n:
                return
            for j in range(i + 1, n):
                var both = _shared(keys[i], keys[j])
                var either = len(keys[i]) + len(keys[j]) - both
                var value = Float64(both) / Float64(either) if either > 0 else 0.0
                sim_p[unsafe_offset=i * n + j] = value

    spread(pairwise, pair_workers, pair_workers)
    for i in range(n):
        for j in range(i + 1, n):
            similar[j * n + i] = similar[i * n + j]

    var ranks = _ranks(seqs)

    def ahead(i: Int, j: Int) {imm ranks} -> Bool:
        """Whether `i` goes before `j` of a pair."""
        return ranks[i] < ranks[j]

    var best = -1.0
    var first = 0
    var second = 1
    for i in range(n):
        for j in range(i + 1, n):
            var value = similar[i * n + j]
            var a = i if ahead(i, j) else j
            var b = j if a == i else i
            # As similar: the pair whose first goes before the other pair's first, then whose second does.
            if value > best or (value == best and (ahead(a, first) or (not ahead(first, a) and ahead(b, second)))):
                best = value
                first = a
                second = b
    var placed = List[Bool](length=n, fill=False)
    var total = List[Float64](length=n, fill=0.0)
    for x in [first, second]:
        order.append(x)
        placed[x] = True
        for i in range(n):
            total[i] += similar[x * n + i]
    while len(order) < n:
        var pick = -1
        for i in range(n):
            if placed[i]:
                continue
            if pick < 0 or total[i] > total[pick] or (total[i] == total[pick] and ranks[i] < ranks[pick]):
                pick = i
        order.append(pick)
        placed[pick] = True
        for i in range(n):
            total[i] += similar[pick * n + i]
    return order^
