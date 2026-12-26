"""Shared parallel scheduling helpers: work-cost proxy based on sequence length spread and longest-first locus
ordering."""


@inline(.always)
def length_spread_proxy(sum_len: Int, min_len: Int, max_len: Int) -> Int:
    """Rough work proxy for POA/consensus loci: total bases scaled by read length spread (+64 base floor)."""
    if sum_len <= 0:
        return 0
    var diff = max_len - min_len if max_len > min_len else 0
    return sum_len * (diff + 64)


def longest_first_locus_order(seqs_batch: List[List[List[UInt8]]]) -> List[UInt64]:
    """Returns `(proxy << 32) | locus_idx` sorted descending so longest/widest-spread loci dispatch first."""
    var n = len(seqs_batch)
    var order = List[UInt64](capacity=n)
    for i in range(n):
        var bases = 0
        var min_l = Int.max
        var max_l = 0
        for s in seqs_batch[i]:
            var l = len(s)
            bases += l
            if l < min_l:
                min_l = l
            if l > max_l:
                max_l = l
        var proxy = length_spread_proxy(bases, min_l if min_l < Int.max else 0, max_l)
        order.append((UInt64(min(proxy >> 12, 0xFFFFFFFF)) << 32) | UInt64(i))
    sort(order)
    order.reverse()
    return order^
