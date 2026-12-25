"""Shared parallel scheduling helpers: work-cost proxy based on sequence length spread and bounded-concurrency
giant-tier dispatch to avoid simultaneous L3 cache thrashing."""

from std.atomic import Atomic

from karan.common import spread, thread_count


@inline(.always)
def length_spread_proxy(sum_len: Int, min_len: Int, max_len: Int) -> Int:
    """Rough work proxy for POA/consensus loci: total bases scaled by read length spread (+64 base floor)."""
    if sum_len <= 0:
        return 0
    var diff = max_len - min_len if max_len > min_len else 0
    return sum_len * (diff + 64)


def giant_tier_params(workers: Int, n_items: Int, max_giant_slots: Int = 2) -> Tuple[Int, Int]:
    """Returns `(giant_workers, intra_threads)` for a bounded-concurrency giant tier."""
    if workers <= 1 or n_items <= 0:
        return (1, 1)
    var g = min(max_giant_slots, workers, n_items)
    return (g, max(1, workers // g))
