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
    var mask = (UInt64(1) << UInt64(2 * k)) - 1
    for p in positions:
        var key = UInt64(0)
        var ok = True
        for i in range(k):
            var code = encode_base(seq[Int(p) + i])
            if code > 3:
                ok = False
                break
            key = ((key << 2) | UInt64(code)) & mask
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


def _ranks(seqs: List[List[UInt8]]) -> List[Int]:
    """Each sequence's place in `_before`'s order, identical ones sharing a place: `_before(seqs[i], seqs[j])` is
    `ranks[i] < ranks[j]`. The guide order asks it of every pair, and reads of one locus share long beginnings."""
    var by_content = List[Int](capacity=len(seqs))
    for i in range(len(seqs)):
        var low = 0
        var high = len(by_content)
        while low < high:
            var middle = (low + high) // 2
            if _before(seqs[i], seqs[by_content[middle]]):
                high = middle
            else:
                low = middle + 1
        by_content.insert(low, i)
    var ranks = List[Int](length=len(seqs), fill=0)
    for k in range(1, len(by_content)):
        var apart = _before(seqs[by_content[k - 1]], seqs[by_content[k]])
        ranks[by_content[k]] = ranks[by_content[k - 1]] + (1 if apart else 0)
    return ranks^


def guide_order(seqs: List[List[UInt8]], k: Int = 19, w: Int = 10, threads: Int = 1) raises -> List[Int]:
    """abPOA's progressive order of `seqs`: the most similar pair by minimizer multiset Jaccard first, then repeatedly
    the sequence with the highest summed similarity to those placed. Of the first pair, and in ties, the sequences
    decide, not their places in `seqs` (`_before`: the longer, then the first in letter order), so the order is the
    same however the reads come: abPOA's (the earlier first, ties to the earlier) made a read set's consensus
    depend on its input order. (The pair's more central read first instead cost a simulated set a letter.)"""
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
    if workers > 1 and n >= 8:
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

        spread(extract, workers, workers)
        for i in range(n):
            if failed[i]:
                keys[i] = _minimizer_keys(Span(seqs[i]), k, w)
    else:
        for i in range(n):
            keys[i] = _minimizer_keys(Span(seqs[i]), k, w)
    var similar = List[Float64](length=n * n, fill=0.0)
    if workers > 1 and n >= 16:
        var sim_p = similar.unsafe_ptr()
        var taken = Atomic[Int64](0)

        def pairwise(slot: Int) {mut taken, imm n, imm keys, imm sim_p}:
            while True:
                var i = Int(taken.fetch_add(1))
                if i >= n:
                    return
                for j in range(i + 1, n):
                    var both = _shared(keys[i], keys[j])
                    var either = len(keys[i]) + len(keys[j]) - both
                    var value = Float64(both) / Float64(either) if either > 0 else 0.0
                    sim_p[unsafe_offset=i * n + j] = value

        spread(pairwise, workers, workers)
        for i in range(n):
            for j in range(i + 1, n):
                similar[j * n + i] = similar[i * n + j]
    else:
        for i in range(n):
            for j in range(i + 1, n):
                var both = _shared(keys[i], keys[j])
                var either = len(keys[i]) + len(keys[j]) - both
                var value = Float64(both) / Float64(either) if either > 0 else 0.0
                similar[i * n + j] = value
                similar[j * n + i] = value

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
