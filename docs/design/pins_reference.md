# Seeding, chaining, pins, pinned alignment and the reference MSA

The stages that pin an alignment as minimap2 2.31 pins it (`-x asm5 -z200000,10000 -r2k`, the way dipcall runs it),
and the two places that use them: `poa -S` (`align_pinned`) and `ref` (`on_reference`). For each stage this page
gives what it does, the invariant it must keep, and the test that checks the invariant. Tests named `verify:` are
in `tests/test_verify_pins_reference.mojo`. The oracle scripts are in `experiments/validate/`: `pins_parity.py`
(minimap2 itself, stage by stage), `pins_dump.mojo` (plegma's stages dumped for it) and `trace_cost.mojo`.

Reviewed at plegma `7e99e1e` (these five modules clean). minimap2 2.31-r1302 is the oracle. The binary at
`~/micromamba/envs/minimap2` is 2.28-r1209. On these inputs its chains equal 2.31's (0 of 400 cases differ).

## Seeds (`plegma/seeds.mojo`)

- **`sketch`** is `mm_sketch` with w = k = 19. It keeps every k-mer tied for a window's minimum and skips symmetric
  k-mers. A minimizer is `x = hash << 8 | span` and `y = end << 1 | strand`.
- **`ReferenceIndex`** holds each hash's occurrences (`end << 1 | strand`) and `max_occ`, minimap2's
  `mm_idx_cal_max_occ` at 2e-4, clamped to 50..500. It is built once and only read after that: `on_reference`
  shares one index across its threads, and `WindowScratch` caches the index of the consensus path's letters.
- **`collect_anchors`** has three steps:
  - It applies `mm_seed_mz_flt` (a query minimizer repeated more than `max_occ` times and more than 1% of them is
    dropped) and `mm_seed_select` (in a streak of seeds past `max_occ`, length/500 of the rarest are kept; past
    4095, none).
  - It makes forward-strand anchors only. A minimizer whose neighbour in the query has the same hash is marked
    `TANDEM`.
  - It sorts the anchors by one `UInt64` key: reference end `<< 34`, tandem bit 33, span in bits 25-32, and the
    query end in the low 25 bits (`POSITION_BITS`).
- **Invariants:**
  - The forward anchors are minimap2's as a set (`SD` lines). Their order differs in 162 of 400 cases, with no
    chain differing. The likely cause, read from the source and not checked per anchor: minimap2 sorts on `x` alone
    with an in-place radix sort that is not stable, while plegma breaks ties on `x` by (tandem, span, query end).
  - The key round-trips any query end below 2^25 and any reference end below 2^30. Only callers that check the
    length first keep this: `pins`, `pins_with_index`, `compute_pin_anchors`, `prefetch_pin_anchors` and
    `pinned_pairing*`. `collect_anchors` and `primary_chain` do not check it themselves.
- **Tests:**
  - `pins_parity.py`, stage `seeds`.
  - verify: `test_seed_positions_at_the_2_25_boundary` (key round trip at the maxima; pins correct at 2^25 - 1
    letters; none at 2^25).
  - `test_seeds_chain.mojo` (indexed equals unindexed; radix sort).

## Chains (`plegma/chain.mojo`)

- **`rmq_chains`** is `mg_lchain_rmq` followed by `mg_chain_backtrack`:
  - Parameters: bw 2000, max_dist 10000, inner 1000, max skip 25, min count 3, min score 40, gap scale 0.8.
  - It computes the gap penalty in Float32 with `mg_log2`, as minimap2 does.
  - An outer segment tree holds (priority, leaf), with ties going to the greater (query end, index).
  - The inner window is a linked list over a count tree.
  - Chains come out by score, best first. Equal scores keep their backtrack order.
- **`primary_chain`** takes the best chain. When there are several chains and the chain that starts first on the
  reference fails minimap2's rescue test (more than 1000 query letters left out, or more than 10% of the query
  covered), it chains every chain's anchors again at bw_long 100000 (the long join).
- **Invariants:**
  - A chain's anchors strictly increase in both reference and query end. A predecessor is taken only from anchors
    whose reference end and query end are both lower.
  - The best chain is minimap2's chain 0 (`CN 0`).
- **Tests:**
  - verify: `test_chain_pins_and_pinned_cost_equal_minimap2_2_31` (20 frozen cases).
  - `pins_parity.py`, stage `chain`: 400 cases with flanks and 400 without, over ten families (random, indels,
    short and long tandem arrays with copy-number changes, segmental duplications, minimizers past 50 occurrences,
    2.5-15 kb deletions, 2.5-11 kb insertions, inversions, query-side duplications). No chain differs.
  - verify: `test_pins_strictly_increase_and_context_crop_is_a_shift` (strictly increasing anchors).

## Pins (`plegma/pins.mojo`)

- **`_pins_from_chain`** follows minimap2's `mm_align1`:
  - It runs `mm_fix_bad_ends` (bw, min match 80), `mm_filter_bad_seeds` (10, 40, 5000, 10) and
    `mm_filter_bad_seeds_alt` (30, 5000).
  - A pin is the first anchor's end - 9, then each later anchor's end - 9 once both sequences have advanced 200
    letters or more since the last pin. A `LONG_JOIN` anchor, and always the last anchor, also become pins.
  - Anchors marked `IGNORE` or `TANDEM` are skipped, except the last.
  - Pins at 0 or at a sequence's length are dropped. Past 2^25 letters on either sequence there are no pins.
- **`pins_in_context`** (and `_with_index`) computes `pins` of `left + reference + right` against
  `left + query + right`, shifted by `len(left)` and kept strictly inside the pair.
  - Its crop keeps a pin only if it is `>=` the last pin kept, on both sequences, where the docstring says "past".
    The two never disagree, because the pins already strictly increase. Mutation M1 (`>=` to `>`) changes no
    result.
- **Invariants:**
  - The pins are minimap2's gap-fill points: its `(rs, qs)`, then each `(re, qe)` it fills to.
  - Pins strictly increase on both sequences.
  - The context crop is a shift.
- **Tests:**
  - verify: the minimap2 fixture test, which checks pins equal.
  - `pins_parity.py`, stage `pins`: equal in every case where minimap2 gave a single forward primary alignment
    without a Z-drop (all 400 flanked cases but six; unflanked, the big indels and most segmental duplications
    give two primaries and are skipped there, after their chains matched).
  - verify: `test_pins_strictly_increase_and_context_crop_is_a_shift`.

## Pinned pairing, for `ref -F` (`pinned_pairing`, `_align_pinned_windows`, `_left_aligned`)

- **What it does:**
  - It aligns the stretches between consecutive pins (and from 0 to the first, and from the last to the ends)
    globally with karan, at the given costs, with `Ties.LEFT` and 2 GiB per window.
  - The windows run in parallel when `threads > 1`, there are 2 or more windows, and the query is 1024 letters or
    longer. A window that fails in a worker is aligned again serially.
  - Every gap is then shifted left through the matched run before it while the letters allow (the first loop of
    `mm_fix_cigar`). The right flank counts as a matched run after the sequence; the left flank does not count.
  - It raises when `len(left) + max(len(reference), len(query)) + len(right) >= 2^25`.
- **Invariants:**
  - The pairing costs what minimap2's CIGAR costs at asm5's scores used as costs: mismatch 40, a gap of k letters
    min(78 + 7k, 162 + 3k). In the parity runs, 21 of 400 CIGARs differed in their letters (15 of 400 without
    flanks), all at equal cost, and none was cheaper or dearer.
  - The left shift keeps the cost.
  - 1, 4 and 8 threads give the same pairing.
- **Tests:**
  - verify: the minimap2 fixture test (cost; `_with_index` on 8 threads equals the plain call).
  - verify: `test_threads_1_4_8_give_the_same_pinned_results`.
  - `test_reference.mojo` (minimap2's left shift on chr20:60,425,968).

## Pinned alignment to a graph, for `poa -S` (`plegma/pinned.mojo`)

- **`align_pinned`:**
  - It takes the heaviest path and its letters, and gets that path's `ReferenceIndex`, cached in `WindowScratch`
    and rebuilt only when the letters change.
  - `compute_pin_anchors` runs `pins_with_index`, then `unique_pins`: the 19-mer centred on the pin must be ACGT
    only, equal in both sequences, and occur exactly once in each (counted with a Bloom prefilter). The letters
    must agree, and the anchors must strictly increase.
  - Each anchor pins one query letter to its path node (`+match`).
  - Between consecutive anchors, `_align_window` aligns the query letters to the window's nodes with the kernel
    (`Workspace.align`). Those nodes are the ones a path between the two anchor nodes can visit (`window_nodes`).
  - The mode applies only at the ends: `SUFFIX` for the first window when the read is right-anchored, `PREFIX` for
    the last when it is left-anchored, `GLOBAL` everywhere else.
  - A window with no nodes inserts its letters. Two query-adjacent anchors that skip path nodes are charged
    `gap(skipped)` along the path, unless an edge joins them.
- **The band:** every window gets reach `b + f * len(query)` with `f = 0` inside the window, and no `band_max`.
  `align_pinned` and `align_pinned_snapshot` take no `band_max`, so **`-B`/`PoaOptions.band_max` never reaches
  them** (`tests/repro_pins_reference.mojo`, `tests/repro_pins_reference_band_max.sh`). On 6,000-letter reads,
  `-B 8` and `-B 64` give the same cells (692,584) and the same MSA under `-S`. Under `-N` they give 326,026
  against 989,780 cells and different MSAs. The comment "Every window gets the band the whole sequence would"
  holds only while `b + f m <= band_max`, which with the defaults means reads up to 5,400 letters.
- **Parallelism:**
  - Windows run in parallel when `threads > 1`, there are 2 or more DP windows, and they hold 512 letters or more.
    Each worker keeps a pooled `_PinnedWorker`.
  - `prefetch_pin_anchors` computes pins for the reads still to come, in parallel, once the consensus path has
    stopped changing. `poa` calls it when 4 or more reads remain. They are used only if the path's letters are
    still the same.
  - `align_pinned_snapshot` serves `--batch`.
- **Invariants:**
  - The reported score is at most the score of its own path rescored from the scoring alone (`checks.rescored`),
    which is at most the full unbanded DP.
  - 1, 4 and 8 threads give the same nodes and score.
- **Tests:**
  - verify: `test_align_pinned_against_the_full_dp_on_repeats`.
  - verify: `test_threads_1_4_8_give_the_same_pinned_results` (the prefetch and batch paths through `poa`, and the
    one-sided assembly).
  - `test_pinned.mojo`, `test_parallel_scratch.mojo`.
- **What pinning costs on repeats** (`experiments/validate/pinned_dp_loss.mojo 25`): 75 reads per family
  (`_repeat_case`: 4 sequences of about 1,600-2,000 letters, 1.5% error, three pinned into the graph started by the
  first), 25 rounds. The table compares each read's pinned path (rescored) with the full unbanded DP and with the
  unpinned banded kernel (`b + f m`, uncapped).

  | family | reads under the full DP | total loss, worst | under the unpinned banded kernel |
  |---|---|---|---|
  | unit 3 | 9 | 1084, 298 | 9 |
  | unit 7 | 7 | 1084, 551 | 7 |
  | unit 15 | 4 | 396, 287 | 4 |
  | unit 19 | 2 | 88, 70 | 2 |
  | unit 25 | 3 | 199, 99 | 3 |
  | unit 40 | 2 | 260, 251 | 2 (2 above it; the banded kernel itself lost 813 on 3) |
  | unit 100 | 0 | 0 | 0 |
  | unit 300 | 4 | 311, 295 | 4 |
  | near-identical copies | 3 | 26, 18 | 3 |

  Mean optimum is about 2,100-3,700 (match 2). Apart from unit 40, the unpinned banded kernel reaches the optimum on
  every read here, so the loss is the pins': 1-12% of reads, by up to about 20% of the score.

## The reference MSA (`plegma/reference.mojo`, `on_reference`)

- **Dedup:** identical sequences are aligned once.
- **`_pairings`:**
  - The reference pairs with itself.
  - Exact mode aligns each other distinct sequence to the reference with karan, `GLOBAL`, `Ties.LEFT`, 2 GiB.
  - Pinned mode (two flanks) first checks the 2^25 reach, builds one `ReferenceIndex` of the flanked reference,
    and runs `pinned_pairing_with_index`.
  - Several sequences run in parallel, longest first, one thread each inside (the comment says this avoids nested
    `spread` "oversubscription/deadlock"). A single sequence gets every thread for its windows. Failures are
    retried serially.
- **`_fall_back`** runs in exact mode only. When at least half the sequences replace a stretch (a deletion and an
  insertion of 50 letters or more, within 50 letters of each other) and those insertions are at least 15% of the
  letters, the replaced sequences are aligned again at the fallback costs, in parallel.
- **`_on_reference_columns`:**
  - Each paired letter goes in its reference letter's column.
  - Inserted runs go in the slot after the last paired reference letter.
  - A slot where sequences insert differing runs is aligned again with `on_reference` on the runs, the longest as
    the reference. Slots run in parallel when there are 2 or more, one thread each.
- **Invariants:**
  - Each row spells its sequence, and all rows have one length.
  - In exact mode, each pair induced by the rows (columns gapped in both dropped) costs karan's optimum at asm5's
    costs. A refallen pair costs the optimum at the fallback's costs instead.
  - In pinned mode, a pair costs no less than the optimum. In the tests, 5 of 55 pairs (tandem copy-number changes
    and near-identical copies) are over it, by up to 156.
  - 1, 4 and 8 threads give the same rows.
- **Tests:**
  - verify: `test_karan_optimum_equals_a_two_piece_dp` (karan, the oracle, against a DP written in the test).
  - verify: `test_on_reference_exact_pairs_cost_the_optimum`.
  - verify: `test_on_reference_fallback_pairs_cost_the_fallback_optimum`.
  - verify: `test_on_reference_pinned_pairs_cost_at_least_the_optimum`.
  - `test_reference.mojo`.

## Threads and nesting

- `spread` is `karan.common.spread`, which uses `std.algorithm.parallelize`.
- Nested spreads finish and give the serial results:
  - `poa`'s `build_side` runs `align_pinned`'s spread inside a 2-worker spread.
  - verify: `test_nested_spread_finishes_and_matches` runs 10 workers, each calling `align_pinned` and a pinned
    `on_reference` on 10 threads, five times.
  - A probe of 300 rounds, with `poa` on one-sided reads at 1/4/8/10 threads plus the same 10 × 10 nesting, found
    no hang and no difference.
- So no hang was observed in 300 rounds on 10 cores, against the deadlock risk the `reference.mojo` comment
  names. That does not prove one cannot happen. Keeping one thread per pair there is still a reasonable way to
  divide the work.

## Tracing

- `Trace()` reads `PLEGMA_TRACE` each time one is made.
- A pinned read makes three: `align_pinned`'s own, `pins_with_index`'s and `_pins_from_chain`'s. `trace.mojo`'s
  docstring says this ("per read in pinned alignment"). `docs/design.md`'s "read once per top-level call" does not
  hold for pinned reads.
- Cost, measured with `trace_cost.mojo`, min of 7:
  - With the 34 variables in this shell's environment, a `Trace()` takes 25 ns unset and 123 ns set to `poa`. That
    is 0.17% (unset) to 0.8% (set) of a 150-letter read (44.5 µs), and under 0.1% of a 2,000-letter read.
  - With 300 extra 64-byte variables it takes 1.1 µs (getenv scans the environment). That is 7-8% of a 150-letter
    read and 0.7% of a 2,000-letter read.

## Mutation checks

The library was changed one line at a time and `test_verify_pins_reference` was rebuilt for each change. The
originals were restored and checked by sha256 after every run.

| change | result |
|---|---|
| M1: crop `>=` to `>` | passes (an equivalent mutant: pins strictly increase) |
| M2: `align_pinned` parallel window score + 1 | the full-DP and nested-spread tests fail. M2c (parallel window letters left inserted) fails the full-DP and thread tests, and changes `build_side`'s one-sided consensus at 4, 8 and 10 threads in `build/probe/nested.mojo`, so the nested branch runs |
| M3: `pinned_pairing` parallel window off by one | the minimap2 fixture and thread tests fail |
| M4: prefetch stores empty anchors | passes (whole-graph DP gives the same MSA); M4b, out-of-range anchors, made the run fail (its log was overwritten by the next run), so the branch runs |
| M5: parallel `pair_pinned` with the flanks swapped | the pinned on_reference test fails |
| M6: `_onto` at 150 instead of 162 | the fallback test fails; the exact test does not. M6b, `_onto` with mismatch 4, fails both |
| M7: anchor score + 1 | the full-DP test fails |
| M8: `MIN_KSW_LEN` 199 | the minimap2 fixture test fails |
| M9: RMQ ties to the lower leaf | passes, and the 800-case parity run (400 flanked, 400 not) sees no change: no input here produces an exact RMQ tie, so this detail is unchecked |
| M10: parallel slot sub-alignment at other costs | passes (pair costs and columns unchanged); M10b, an empty result, crashes, so the branch runs |
| M11: parallel fallback at other costs | the fallback test fails |
| M12: `pins` length guard `>` instead of `>=` | the 2^25 boundary test fails |
