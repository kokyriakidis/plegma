# Seeding, chaining, pins, pinned alignment and the reference MSA

The stages that pin an alignment as minimap2 2.31 pins it (`-x asm5 -z200000,10000 -r2k`, the way dipcall runs it),
and the two places that use them: `poa -S` (`align_pinned`) and `ref` (`on_reference`). For each stage this page
gives what it does, the invariant it must keep, and the test that checks the invariant. Tests named `verify:` are in
`tests/test_verify_pins_reference.mojo`. The oracle scripts are in `experiments/validate/`:

- `pins_parity.py`: minimap2 itself, stage by stage (seeds, chain, pins, CIGAR). It needs a minimap2 2.31 built with
  `minimap2_pins.patch`, which prints its gap-fill points. It wrote the fixture
  `tests/data/pins_reference/minimap2_2.31.tsv` (20 cases).
- `pins_dump.mojo`: plegma's stages dumped for `pins_parity.py`.
- `pinned_dp_loss.mojo`: how often and by how much pinning loses to the full DP on repeats.

The parity counts, the repeat-loss table, the trace timings and the mutation table below were measured by the stage
review at `7e99e1e` and are not re-run. Since then:

- `24ec422` changed these stages' inputs (U is no longer read as T by the kernel) and `aa104c2` capped the pinned
  windows' band at `band_max` (below).
- `481a791` restructured `seeds.mojo`, `chain.mojo`, `pins.mojo`, `pinned.mojo` and `reference.mojo` (the index as
  flat arrays, the gap penalties as a table built at compile time, `on_reference`'s slots as `_collect_slot_jobs`
  and `_apply_slot_sub`, `align_pinned`'s parallel windows as `_align_windows_parallel`, guards that cannot fire
  removed). Outputs are identical by the gate, and the 20-case minimap2 fixture test passes; the 800-case parity
  run was not repeated.
- `f015751` added `tests/test_cover_pins_reference.mojo` (14 tests at be10f2a; named `cover:` below): the blocks of
  these stages that no check ran, each reached and checked. Its minimap2 oracle is a second fixture,
  `tests/data/pins_reference/cover_minimap2_2.31.tsv` (17 cases written by `cover_pins_cases.py` with the same
  patched minimap2 2.31: minimizers tied in a sequence's first window, and reference minimizers past the 500 and
  4,095 occurrence caps).
- `a69b092` moved karan to a77801a, which lets `on_reference` align long alike pairs ("Fixed since the review").

## Seeds (`plegma/seeds.mojo`)

- **`sketch`** is `mm_sketch` with w = k = 19. It keeps every k-mer tied for a window's minimum. minimap2 also
  skips a k-mer equal to its reverse complement; none exists at an odd k, and `481a791` removed the check (the
  docstring still says "symmetric k-mers skipped"). A minimizer is `x = hash << 8 | span` and
  `y = end << 1 | strand`. Letters are read by `base_code`: A, C, G, T in either case are 0–3 and every other byte,
  U included, breaks the k-mer. minimap2 reads U as T. plegma is DNA only (`24ec422`), so this is a deliberate
  difference.
- **`ReferenceIndex`** holds each hash's occurrences (`end << 1 | strand`) and `max_occ`, minimap2's
  `mm_idx_cal_max_occ` at 2e-4, clamped to 50..500. Since `481a791` the occurrences are one flat array (`hits`)
  with each hash's stretch between two entries of `offsets`, and `slot_of` maps a hash to its stretch; before, each
  hash had a list of its own. It is built once and only read after that: `on_reference` shares one index across its
  threads, and `WindowScratch` caches the index of the consensus path's letters.
- **`collect_anchors`** has three steps:
  - It applies `mm_seed_mz_flt` (a query minimizer repeated more than `max_occ` times and more than 1% of the
    query's minimizers is dropped) and `mm_seed_select` (`_seed_select`: in a streak of seeds past `max_occ`,
    length/500 of the rarest are kept, at most 128; past 4095 occurrences, none).
  - It makes forward-strand anchors only. A minimizer whose neighbour in the query has the same hash is marked
    `TANDEM`.
  - It sorts the anchors by one `UInt64` key: reference end `<< 34`, tandem bit 33, span in bits 25–32, and the
    query end in the low 25 bits (`POSITION_BITS`).
- **Invariants:**
  - The forward anchors are minimap2's as a set. Their order differed in 162 of 400 review cases, with no chain
    differing. The likely cause, read from the source and not checked per anchor: minimap2 sorts on `x` alone with
    an in-place radix sort that is not stable, while plegma breaks ties on `x` by (tandem, span, query end).
  - The key round-trips any query end below 2^25 and any reference end below 2^30. Only callers that check the
    length first keep this: `pins`, `pins_with_index`, `compute_pin_anchors`, `prefetch_pin_anchors` and
    `pinned_pairing*`. `collect_anchors` and `primary_chain` do not check it themselves.
- **Tests:**
  - `pins_parity.py`, stage `seeds`.
  - verify: `test_seed_positions_at_the_2_25_boundary` (key round trip at the maxima; pins correct at 2^25 - 1
    letters; none at 2^25, and no pin anchor either).
  - `tests/test_seeds_chain.mojo`: `test_reference_index_matches_unindexed_anchors_and_pins`,
    `test_radix_sort_small_and_large`, `test_sketch_and_rmq_chains_basic`.
  - cover: `test_seeds_chain_and_pins_equal_minimap2_on_first_window_ties_and_frequent_minimizers` (the second
    fixture: minimap2's forward seeds as a set, its chain 0, its pins and its alignment's cost) and
    `test_sketch_gives_window_minima_at_tied_first_windows` (every k-mer hashed letter by letter).

## Chains (`plegma/chain.mojo`)

- **`rmq_chains`** is `mg_lchain_rmq` followed by `mg_chain_backtrack`:
  - Parameters: bw 2000, max_dist 10000, inner 1000, max skip 25, min count 3, min score 40, gap scale 0.8.
  - It computes the gap penalty in Float32 with `_mg_log2`, as minimap2 does. `_walk`, the inner loop, reads it
    from a table of 1,000 entries built at compile time (`_build_penalty_table`, `PENALTIES`), one per gap
    difference the inner window can give: its anchors lie 1 to 1,000 letters back on both sequences
    (`RMQ_INNER_DIST`), so the difference is under 1,000. Until `481a791` the table held 4,096 entries, was filled
    on each call, and had a fallback for differences past it that nothing reached.
  - An outer segment tree holds (priority, leaf), with ties going to the greater leaf. Leaves are the anchors
    sorted by (query end, index).
  - The inner window is a linked list over a count tree.
  - Chains come out by score, best first. Equal scores keep their backtrack order.
- **`primary_chain`** takes the best chain. When there are several chains and the chain that starts first on the
  reference meets minimap2's rescue test (more than 1000 query letters left out, or more than 10% of the query
  covered), it chains every chain's anchors again at bw_long 100000 (the long join).
- **Invariants:**
  - A chain's anchors strictly increase in both reference and query end. A predecessor is taken only from anchors
    whose reference end and query end are both lower.
  - The best chain is minimap2's chain 0 (`CN 0`).
- **Tests:**
  - verify: `test_chain_pins_and_pinned_cost_equal_minimap2_2_31` (the 20 fixture cases: chain, pins and CIGAR
    cost).
  - `pins_parity.py`, stage `chain`: in the review, 400 cases with flanks and 400 without, over ten families
    (random, indels, short and long tandem arrays with copy-number changes, segmental duplications, minimizers past
    50 occurrences, 2.5–15 kb deletions, 2.5–11 kb insertions, inversions, query-side duplications). No chain
    differed.
  - verify: `test_pins_strictly_increase_and_context_crop_is_a_shift`.
  - `test_seeds_chain.mojo`: `test_max_tree_present_and_primary_chain_rescue`.
  - cover: `test_present_tree_answers_as_a_plain_list_of_flags` (`_Present` against a scanned list) and
    `test_rmq_chains_keeps_a_diagonal_run_whatever_stands_about_it` (chains worked out by hand: a backtrack that
    drops a chain whose score fell the band below its best).

## Pins (`plegma/pins.mojo`)

- **`_pins_from_chain`** follows minimap2's `mm_align1`:
  - It runs `mm_fix_bad_ends` (bw, min match 80), `mm_filter_bad_seeds` and `mm_filter_bad_seeds_alt`.
  - A pin is the first anchor's end - 9 (half a k-mer), then each later anchor's end - 9 once both sequences have
    advanced `MIN_KSW_LEN` (200) letters or more since the last pin. A `LONG_JOIN` anchor, and always the last
    anchor, also become pins.
  - Anchors marked `IGNORE` or `TANDEM` are skipped, except the last.
  - Pins at 0 or at a sequence's length are dropped. Past 2^25 letters on either sequence there are no pins.
- **`pins_in_context`** (and `pins_in_context_with_index`) computes `pins` of `left + reference + right` against
  `left + query + right`, shifted by `len(left)` and kept strictly inside the pair.
  - Its crop keeps a pin only if it is `>=` the last pin kept, on both sequences, where the docstring says "past".
    The two never disagree, because the pins already strictly increase. Mutation M1 (`>=` to `>`) changes no
    result.
- **Invariants:**
  - The pins are minimap2's gap-fill points: its `(rs, qs)`, then each `(re, qe)` it fills to.
  - Pins strictly increase on both sequences.
  - The context crop is a shift.
- **Tests:**
  - verify: `test_chain_pins_and_pinned_cost_equal_minimap2_2_31`.
  - `pins_parity.py`, stage `pins`: equal in every review case where minimap2 gave a single forward primary
    alignment without a Z-drop (all 400 flanked cases but six; unflanked, the big indels and most segmental
    duplications give two primaries and are skipped there, after their chains matched).
  - verify: `test_pins_strictly_increase_and_context_crop_is_a_shift`.

## Pinned pairing, for `ref -F` (`pinned_pairing`, `_align_pinned_windows`, `_left_aligned`)

- **What it does:**
  - It aligns the stretches between consecutive pins (and from 0 to the first, and from the last to the ends)
    globally with karan, at the given costs, with `Ties.LEFT` and 2 GiB per window (`PIN_MEMORY`).
  - The windows run in parallel, longest first, when `threads > 1`, there are 2 or more windows, and the query is
    1024 letters or longer. Each worker has its own karan `Aligner`. A window that raises in a worker is aligned
    again on the caller's aligner after the spread.
  - Every gap is then shifted left through the matched run before it while the letters allow (the first loop of
    `mm_fix_cigar`). The right flank counts as a matched run after the sequence; the left flank does not count.
  - It raises when `len(left) + max(len(reference), len(query)) + len(right) >= 2^25`.
  - `_align_pinned_windows` is the windows' loop and `_append_window_pairing` one window (`481a791`): the serial
    loop, the worker (`run_windows`) and the retry all call it.
- **Invariants:**
  - The pairing costs what minimap2's CIGAR costs at asm5's scores used as costs: mismatch 40, a gap of k letters
    min(78 + 7k, 162 + 3k). In the review's parity runs, 21 of 400 CIGARs differed in their letters (15 of 400
    without flanks), all at equal cost; none was cheaper or dearer.
  - The left shift keeps the cost.
  - 1, 4 and 8 threads give the same pairing.
- **Tests:**
  - verify: `test_chain_pins_and_pinned_cost_equal_minimap2_2_31` (cost; `pinned_pairing_with_index` on 8 threads
    equals the plain call).
  - verify: `test_threads_1_4_8_give_the_same_pinned_results`.
  - `test_seeds_chain.mojo`: `test_pinned_pairing_parallel_matches_serial_and_indexed`.
  - `test_reference.mojo`: `test_pinned_gaps_shift_left_as_minimap2_writes_them` (minimap2's left shift on
    chr20:60,425,968, `tests/data/chr20_left_shift`), `test_left_aligned_shifts_each_gap_through_the_run_before_it`,
    `test_pinned_past_the_pins_reach_raises`.
  - cover: `test_past_the_pins_reach_raises_or_pins_nothing` (one letter under 2^25 the pins lie on the copy's
    diagonal; at it there are none, and the pinned pairing raises).

## Pinned alignment to a graph, for `poa -S` (`plegma/pinned.mojo`)

- **`align_pinned`:**
  - It takes the heaviest path and its letters (`heaviest_path_into`). `_resolve_anchors` then gives the read's
    anchors: the prefetched ones while the path's letters are those they were computed for, else
    `compute_pin_anchors` against that path's `ReferenceIndex`, cached in `WindowScratch` and rebuilt only when the
    letters change. Past 2^25 letters there are no anchors.
  - `compute_pin_anchors` runs `pins_with_index`, then `unique_pins`: the 19-mer centred on the pin must be ACGT
    only, equal in both sequences, and occur exactly once in each (counted with a Bloom prefilter). The letters
    must agree, and the anchors must strictly increase.
  - Each anchor pins one query letter to its path node (`+match`).
  - Between consecutive anchors, `_align_window` aligns the query letters to the window's nodes with the kernel
    (`Workspace.align`). Those nodes are the ones a path between the two anchor nodes can visit (`window_nodes`).
    `_align_window` is the one window aligner (`8a4eb9d`): `align_pinned`'s serial loop, the parallel worker
    (`_align_windows_parallel`, `run_pin_windows`) and the snapshot path (`_align_windows_serial`) all call it.
  - The mode applies only at the ends: `SUFFIX` for the first window when the read is right-anchored, `PREFIX` for
    the last when it is left-anchored, `GLOBAL` everywhere else.
  - A window with no nodes inserts its letters (scoring the gap unless that end is free). Two query-adjacent anchors
    that skip path nodes are charged `gap(skipped)` along the path, unless an edge joins them or that end is free.
- **The band:** every window gets the whole read's reach, `_reach(b, f, band_max, len(query))` (so a copy-number
  change inside a short window still fits), with `f = 0` inside the window. Until aa104c2 neither `align_pinned` nor
  `align_pinned_snapshot` took `band_max`, so `-B` did not reach the pinned windows; both take it now, and `poa`
  passes `PoaOptions.band_max` (`tests/test_pins_bugs.mojo`).
- **Parallelism:**
  - Windows run in parallel, longest first, when `threads > 1`, there are 2 or more DP windows, and they hold 512
    letters or more (`_align_windows_parallel`). Each worker keeps a pooled `_PinnedWorker`.
    `_align_windows_parallel` returns the windows whose worker raised, and `align_pinned`'s one serial loop aligns
    those on the caller's scratch (`1e2c4ac`; the same loop aligns every window when nothing ran in parallel).
  - `prefetch_pin_anchors` computes pins for the reads still to come, in parallel. `poa` (`_maybe_prefetch`) calls
    it when the run is seeded, `threads > 1`, `batch_size == 1`, 4 or more reads remain, and the consensus path's
    letters equal those at the previous read. The anchors are used only if the path's letters are still the same.
  - `align_pinned_snapshot` serves `--batch`: one read per worker against a read-only snapshot, its windows serial
    (`_align_windows_serial`). `_align_snapshot_batch` (in `poa_batch.mojo`) is one worker loop (`7e99e1e`); a read that
    raises has its error kept, and the first failing read's error is raised after the batch.
- **Invariants:**
  - The reported score is at most the score of its own path rescored from the scoring alone (`checks.rescored`),
    which is at most the full unbanded DP.
  - 1, 4 and 8 threads give the same nodes and score.
- **Tests:**
  - verify: `test_align_pinned_against_the_full_dp_on_repeats`.
  - verify: `test_threads_1_4_8_give_the_same_pinned_results` (the prefetch and batch paths through `poa`, and the
    one-sided assembly).
  - cover: `test_pins_on_adjacent_letters_score_the_gap_between_them_once` (two pins on adjacent letters: the
    skipped nodes' gap charged once, none over an edge; the score against `checks.rescored` and the full DP),
    `test_window_nodes_are_those_between_the_two_ends`,
    `test_prefetch_pin_anchors_computes_what_align_pinned_would_or_nothing` and
    `test_align_pinned_past_the_pins_reach_is_the_whole_dp` (a query of 2^25 letters: one window, the whole graph).
  - `test_pinned.mojo`: `test_pinned_alignment_spells_every_sequence_and_keeps_the_consensus`,
    `test_unique_pins_bloom_filter_tandem_non_acgt_and_boundaries`,
    `test_window_scratch_cache_hit_invalidation_and_shrink`,
    `test_pinned_score_is_its_path_and_no_better_than_the_full_dp`.
  - `test_parallel_scratch.mojo`: `test_align_pinned_parallel_matches_serial`,
    `test_speculative_seeding_and_snapshot_batch_poa_bit_exact`.
- **What pinning costs in time.** On `timing.sh`'s 2,094 shasta2 local assemblies the default, pinned
  `plegma poa -l` runs 91.83 G instructions and `-N` 48.78 G (at b030b42;
  /mnt/sdb/plegma-bench/timing/out/table.txt): 1.9 times the work for the same 2,094 consensus sequences (the two
  outputs are byte-identical). A perf profile of the pinned run (/mnt/sdb/plegma-bench/timing/prof/lap.data, at
  956d444's library) has a third of its samples in chaining (`rmq_chains` 18%, `_walk` 15%) and 21% in the kernel.
  This was left as it is: chaining less, or not pinning reads of this size, would change which alignments are
  taken, and so outputs.
- **What pinning costs on repeats** (`experiments/validate/pinned_dp_loss.mojo 25`, review run): 75 reads per family
  (`_repeat_case`: 4 sequences of about 1,600–2,000 letters, 1.5% error, three pinned into the graph started by the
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

  Mean optimum is about 2,100–3,700 (match 2). Apart from unit 40, the unpinned banded kernel reaches the optimum on
  every read here, so the loss is the pins': 0–12% of reads, by up to about 20% of the score.

## The reference MSA (`plegma/reference.mojo`, `on_reference`)

- **Dedup:** identical sequences are aligned once.
- **`_pairings`:**
  - The reference pairs with itself.
  - Exact mode aligns each other distinct sequence to the reference with karan (`_onto`: `GLOBAL`, `Ties.LEFT`,
    2 GiB, `REFERENCE_MEMORY`). Since karan a77801a (`a69b092`) that is a cap on the memory karan's search holds as
    it grows, so a pair is refused only when its search passes it; before, karan refused a pair from its two
    lengths alone.
  - Pinned mode (two flanks) first checks the 2^25 reach for every sequence, builds one `ReferenceIndex` of the
    flanked reference, and runs `pinned_pairing_with_index`.
  - Several sequences run in parallel, longest first, one thread each inside (the comment says this avoids nested
    `spread` "oversubscription/deadlock"). With one worker (one other sequence, or one thread) each sequence gets
    every thread for its windows. A sequence that raises in a worker is aligned again serially after the spread.
- **`_fall_back`** runs in exact mode only. When at least half the sequences replace a stretch (a deletion and an
  insertion of 50 letters or more, within 50 letters of each other) and those insertions are at least 15% of the
  letters, the replaced sequences are aligned again at the fallback costs, in parallel (the CLI's fallback is
  pgrealign's: mismatch 24, a gap of k min(16 + 12k, 96 + 5k)). Failures are again retried serially.
- **`_on_reference_columns`:**
  - Each paired letter goes in its reference letter's column.
  - Inserted runs go in the slot after the last paired reference letter.
  - A slot where sequences insert differing runs is aligned again with `on_reference` on the runs, the longest as
    the reference, exact (no flanks; with the fallback only in exact mode). `_collect_slot_jobs` lists those slots
    (`_SlotJob`) and `_apply_slot_sub` writes one slot's rows (`481a791`). Slots run in parallel when there are 2
    or more, one thread each (`run_slot`); a slot that raises is redone on the caller's thread with every thread.
- **Invariants:**
  - Each row spells its sequence, and all rows have one length.
  - In exact mode, each pair induced by the rows (columns gapped in both dropped) costs karan's optimum at asm5's
    costs. A pair the fallback realigned costs the optimum at the fallback's costs instead.
  - In pinned mode, a pair costs no less than the optimum. In the review's run of the test, 5 of 55 pairs (tandem
    copy-number changes and near-identical copies) were over it, by up to 156.
  - 1, 4 and 8 threads give the same rows.
- **Tests:**
  - verify: `test_karan_optimum_equals_a_two_piece_dp` (karan, the oracle, against a DP written in the test).
  - verify: `test_on_reference_exact_pairs_cost_the_optimum`.
  - verify: `test_on_reference_fallback_pairs_cost_the_fallback_optimum`.
  - verify: `test_on_reference_pinned_pairs_cost_at_least_the_optimum`.
  - `test_reference.mojo`: `test_on_reference_keeps_each_deletion_whole_against_the_reference`,
    `test_on_reference_aligns_distant_sequences_at_the_fallback_costs`,
    `test_pinned_alignment_spells_and_pins_identical_sequences_on_the_diagonal`,
    `test_on_reference_rows_do_not_depend_on_the_threads`.
  - `test_parallel_scratch.mojo`: `test_on_reference_parallel_fallback_and_insertions_bit_exact`.
  - cover: `test_on_reference_of_nothing_and_of_empty_sequences`,
    `test_a_sequence_the_aligner_refuses_raises_from_every_worker` (a 0xFF byte, which karan refuses: the call
    raises karan's message on one thread and on four, through the `except` arms of `pair_exact`, `pair_pinned` and
    `run_windows` and the serial second attempts after them) and
    `test_trace_tells_what_on_reference_did_and_changes_no_row`.
  - `tests/test_reference_bugs.mojo`: `test_an_exact_pair_of_161_800_letters_one_substitution_apart_aligns`.
- **Where the time goes.** A perf profile of `plegma ref -F` on the largest repeat among `timing.sh`'s 300 chr20
  regions (2026-12-05, at 956d444's library; /mnt/sdb/plegma-bench/timing/prof/ref.data) has 80% of its samples
  in karan's exact aligner, which the pinned windows call (`DifferenceSweep.run` 50%, `traced_by` 30%), and 4% in
  `rmq_chains`. The pins bound each window; the time is the windows' own, and karan's to lower.

## Threads and nesting

- `spread` is `karan.common.spread`. Since karan 6df18c3 it runs on threads it starts itself (pthreads), not on
  the runtime's `std.algorithm.parallelize`; with one worker it runs on the caller's thread. A spread inside a
  worker starts threads of its own, so outer times inner threads run at once.
- Nested spreads finish and give the serial results:
  - `poa`'s `build_side` runs `align_pinned`'s spread inside a 2-worker spread.
  - verify: `test_nested_spread_finishes_and_matches` runs 10 workers, each calling `align_pinned` and a pinned
    `on_reference` on 10 threads, five times, against the serial results.
  - The review also ran a 300-round probe (not in the tree): `poa` on one-sided reads at 1/4/8/10 threads plus the
    same 10 × 10 nesting. It found no hang and no difference.
- So no hang has been seen on 10 cores from one caller's nested spreads, against the deadlock risk the
  `reference.mojo` comment names. That does not prove one cannot happen. Keeping one thread per pair there is still
  a reasonable way to divide the work.
- **Several callers were another matter, fixed by karan 6df18c3.** Two application threads that called the shared
  library at once, each with `threads > 1`, could hang or crash (found 2026-12-06; reproducer
  /mnt/sdb/plegma-bench/widen/concurrent_callers.py: one caller with 4 threads and four callers with 1 thread each
  finished, two callers with 2 threads each left one caller hung). The cause was the runtime's `parallelize`
  entered from two foreign threads at once, which leaves one blocked for good; `spread` no longer uses it. With the
  fix the reproducer finishes at every combination tried (up to 4 callers with 4 threads and 8 with 2), and the
  gate is identical. Test: `python/test_surfaces.py`
  `ConcurrentCallers.test_callers_at_once_each_with_threads_finish`.

## Tracing

- `Trace()` reads `PLEGMA_TRACE` each time one is made (`trace.mojo`'s docstring says so: "each call, and per read
  in pinned alignment"). Trace messages are t-strings, formatted only when their topic is on (`7e99e1e`).
- A pinned read whose anchors were not prefetched makes three: `align_pinned`'s own, `pins_with_index`'s and
  `_pins_from_chain`'s (a fourth, `_resolve_anchors`'s `trace_limit`, only past 2^25 letters). A prefetched read
  makes one in `align_pinned`; the prefetch worker makes the other two.
- Cost, measured by the review with a script that is not in the tree (`trace_cost.mojo`), min of 7:
  - With 34 variables in the environment, a `Trace()` took 25 ns unset and 123 ns set to `poa`. That is 0.17%
    (unset) to 0.8% (set) of a 150-letter read (44.5 µs), and under 0.1% of a 2,000-letter read.
  - With 300 extra 64-byte variables it took 1.1 µs (getenv scans the environment). That is 7–8% of a 150-letter
    read and 0.7% of a 2,000-letter read.

## Mutation checks

In the review the library was changed one line at a time and `test_verify_pins_reference` was rebuilt for each
change; the originals were restored and checked by sha256 after every run. Not re-run since.

| change | result |
|---|---|
| M1: crop `>=` to `>` | passes: an equivalent mutant, as pins strictly increase |
| M2: parallel window score + 1 (`align_pinned`) | the full-DP and nested-spread tests fail |
| M2c: parallel window letters left inserted | the full-DP and thread tests fail; the nested branch runs |
| M3: `pinned_pairing` parallel window off by one | the minimap2 fixture and thread tests fail |
| M4: prefetch stores empty anchors | passes (whole-graph DP gives the same MSA); M4b, bad anchors, fails |
| M5: parallel `pair_pinned`, flanks swapped | the pinned `on_reference` test fails |
| M6: `_onto` at 150 instead of 162 | the fallback test fails, the exact test does not; M6b (mismatch 4) fails both |
| M7: anchor score + 1 | the full-DP test fails |
| M8: `MIN_KSW_LEN` 199 | the minimap2 fixture test fails |
| M9: RMQ ties to the lower leaf | passes; no input in the 800-case parity run makes an exact RMQ tie |
| M10: parallel slot sub-alignment at other costs | passes (pair costs, columns unchanged); M10b (empty) crashes |
| M11: parallel fallback at other costs | the fallback test fails |
| M12: `pins` length guard `>` instead of `>=` | the 2^25 boundary test fails |

The mutated code at M2 and M3 has since been folded into `_align_window` (`8a4eb9d`) and `_append_window_pairing`
(`481a791`); the tests that caught them still cover the parallel and serial window paths. The tests of
`test_cover_pins_reference.mojo` were each seen to fail under a mutation of the block they reach when they were
written (`f015751`'s review; no script kept).

## Known limitations

- **Pinning loses to the full DP on 0–12% of reads in repeats**, by up to about 20% of a read's score (table
  above). The pins, not the band, cost it. Checked as a bound (never above the full DP) by
  `test_align_pinned_against_the_full_dp_on_repeats`, which prints the per-family loss; measured by
  `experiments/validate/pinned_dp_loss.mojo`.
- **Seed order and RMQ ties are not checked against minimap2.** Anchor order differs from minimap2's when `x` ties
  (no chain differed); no input in the parity run makes an exact RMQ tie (M9).
- **U is no base in the seeds**, where minimap2 reads it as T. plegma is DNA only, so this is by design.
- **Worker `except` arms no check runs.** `fallback_worker` and `run_slot` (`reference.mojo`) and `run_pin_windows`
  (`pinned.mojo`) catch a worker's failure for the serial second attempt. A 0xFF byte reaches the arms of
  `pair_exact`, `pair_pinned` and `run_windows`; these three need a fault injected. The test that reached the first
  two through karan's length refusal went with that refusal (`2775d6a`).

## Fixed since the review

- **aa104c2: `-B` (`band_max`) did not reach the pinned windows under `-S`.** Each window's reach was
  `b + f * len(query)` uncapped, so reads over 5,400 letters at the defaults ignored the cap: on 6,000-letter reads
  `-B 8` and `-B 64` gave the same cells (692,584) and MSA under `-S`, while `-N` gave 326,026 against 989,780 cells
  (the review's measurement). The windows' reach is now the whole read's, `_reach(b, f, band_max, m)`. The gate
  moved no captured region. Test: `tests/test_pins_bugs.mojo` `test_band_max_reaches_the_pinned_windows` (seeded
  `-B 8` computes fewer cells than `-B 64`).
- **a69b092 (karan a77801a): long alike pairs were refused from their lengths.** `on_reference` without flanks
  raised for any pair whose two sequences held more than about 161,700 letters between them, however alike: two
  sequences of 80,900 letters one substitution apart were refused before karan searched ("costs this dear may keep
  more than 2147483645 bytes of fronts for this pair"), as was a pinned window of 164 kb of reference against 6 kb
  of sequence. karan now caps its rings at `max_memory` as they grow and refuses only a pair whose search passes
  it. Gate identical. Test: `tests/test_reference_bugs.mojo`
  `test_an_exact_pair_of_161_800_letters_one_substitution_apart_aligns`.
- **6509012: out-of-range tree bounds and unchecked API inputs.** `chain._Present.at_or_before` read out of bounds for
  leaves past `size - 1` (clamped symmetrically with `at_or_after`, handling empty trees; equal-priority order-invariance
  in `_MaxTree` also covered in `test_seeds_chain.mojo`); `align_pinned` and `align_pinned_snapshot` now reject modes
  outside `{GLOBAL, PREFIX, SUFFIX}`; `pinned_pairing` and `pinned_pairing_with_index` reject `threads < 1` and
  mismatched `ref_index.length`; `on_reference` validates `threads < 1` and `len(flanks)` before early empty return.
  Gate identical. Tests: `tests/test_seeds_chain.mojo`, `tests/test_pins_bugs.mojo::test_pinned_and_reference_argument_checks`.
