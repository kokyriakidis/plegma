# Building the POA from reads

This page covers the POA driver (`plegma/poa.mojo`, `poa_types.mojo`, `poa_batch.mojo`, `poa_sides.mojo`),
`plegma/anchored.mojo`, `plegma/join.mojo`, `plegma/placement.mojo` and `plegma/consensus.mojo` as they stand at
be10f2a (polishing is a black box here; see `polish.md`). For each stage it gives what the stage does, the invariant
it must keep, and the test that checks it. Tests named `verify:` are in `tests/test_verify_poa.mojo`, tests named
`bugs:` are in `tests/test_poa_bugs.mojo`, the regression tests for the defects the reviews found (each failed
before its fix), and tests named `cover:` are in `tests/test_cover_poa_polish.mojo` (f015751: blocks no check ran,
each reached and checked).

The driver was one file (1,143 lines at 956d444). Since 1e2c4ac and 9295c99 it is four, importing one way only:

| File | Holds |
|---|---|
| `poa_types.mojo` | `PoaOptions`, `Poa`, `PoaScratch` (`_align_tracked`), `_between_into`, `_past_anchor`, `_ordered` |
| `poa_batch.mojo` | `_add_spanning`, `_add_anchored`, `_add_strays`, `_twin`, `_maybe_prefetch`, the snapshot batch |
| `poa_sides.mojo` | `_one_side`, `_side_consensus`, `_two_sides`, `_without_spanning` |
| `poa.mojo` | `poa`, `poa_with_scratch`, `_with_spanning` |

`poa.mojo` still exports the names callers import from it (`PoaOptions`, `Poa`, `PoaScratch`, the order constants).

A read is anchored in one of four ways:

- `BOTH`: it spans the local assembly.
- `LEFT`: it is fixed at the start.
- `RIGHT`: it is fixed at the end.
- `INSIDE`: it covers neither anchor. `poa` refuses it. `consensus` drops it before the POA, and the clustering
  callers place it after (`placement.mojo`).

The kernel modes are `GLOBAL`, `LOCAL` and `EXTENSION` for spanning reads, plus `PREFIX` for left reads and `SUFFIX`
for right reads.

## Entry: `poa` / `poa_with_scratch` (poa.mojo)

`poa(names, seqs, anchors, options, start)` builds into `start`, which is an empty graph or the graph of an MSA
given with `-i`. `poa_with_scratch` does the same and reuses a `PoaScratch` (topology, kernel workspace, pinned-window
scratch and one-sided buffers) and a karan `Aligner`.

- It checks its arguments first (a2670f7). It runs `PoaOptions.check()`, raises when `len(anchors) != len(seqs)`,
  and raises on any anchor other than `BOTH`, `LEFT` or `RIGHT`.
- A starting MSA whose rows hold no letter raises (40ccaec; bugs:
  `test_a_starting_msa_without_a_letter_is_refused`).
- With no reads and no starting rows, it returns an empty `Poa`.
- After `ends_checked` it takes one of two assemblies (1e2c4ac): `_with_spanning` when some read spans or `start`
  has rows (stages 2–4), else `_without_spanning` (stage 5).
- `poa` mutates its inputs. Under `strand`, a read it turns has its `seqs` entry replaced by the reverse complement,
  and its `names` entry gets `_reverse_complement` appended.
- `options.seeded` takes effect only in `GLOBAL`, `PREFIX` and `SUFFIX`. `LOCAL` and `EXTENSION` reads are always
  aligned to the whole graph with the banded kernel (`PoaScratch._align_tracked`).
- The `Poa` it returns holds:
  - `graph`;
  - `shown`: the starting rows, then one path per read in input order;
  - `spanning`: the spanning read indices;
  - `consensus`: empty when every read spans, otherwise one or two parts;
  - `foreign`: reads that cast no vote (another copy's, or strays), sorted;
  - `reversed`: the reads turned by the strand check, sorted;
  - `anchors`: as built (`as_built`), with a stray listed as `BOTH`.

**Invariant, for every shape.**

- Each read's path spells the read (or its reverse complement if it is in `reversed`).
- Each step of the path is an edge, and no path visits a column twice.
- The read's `msa()` row, with the gaps removed, is the read.
- verify: `test_rows_spell_reads_and_the_consensus_is_a_walk_for_every_shape` covers 7 shapes (all spanning; mixed;
  no spanning read with sides that overlap, or stay apart; left only; right only; few reads), random and tandem
  truths, pinned and unpinned, and batch sizes 1 and 8.
- Invalid arguments raise. bugs: `test_poa_rejects_options_check_rejects`, `test_poa_rejects_more_anchors_than_reads`,
  `test_poa_does_not_build_an_inside_read_as_spanning`, `test_poa_with_fewer_anchors_than_reads_raises`. cover:
  `test_poa_options_name_the_value_they_refuse`.
- Tracing changes nothing `poa` makes. cover: `test_tracing_changes_nothing_poa_makes`. A starting row of gaps
  changes nothing either: `test_a_starting_row_of_gaps_changes_nothing`.

## Stage 1: checking the ends (`ends_checked`, anchored.mojo)

Only reads given as `BOTH` and at least `END_LETTERS` (100) long are checked, and only when some read is one-sided.
For each end that has one-sided reads anchored there, `_check_one_spanning` compares the read's first or last 100
letters (karan, unit costs, `GLOBAL`):

- with the other spanning reads: if any of them agrees within `END_EDITS` (35) edits, that end holds;
- otherwise with each one-sided read anchored at that end and at least 100 letters long. The end holds unless more
  of them disagree than agree.

An end with no one-sided reads holds. The result is `BOTH` (both ends hold), `LEFT` (only the start holds), `RIGHT`
(only the end holds) or `_STRAY` (neither holds). It runs in parallel over the spanning reads, one aligner per worker.
A read whose worker raised is checked again serially on the caller's aligner.

**Invariant.** The labels depend on read content alone, not on thread count. One-sided reads keep their anchors.

- verify: `test_ends_checked_follows_the_ends_that_agree` builds reads with a foreign head, a foreign tail, both or
  neither, at 1 and 4 threads.
- `tests/test_anchored_join.mojo`: `test_ends_checked_and_find_foreign_parallel_matches_serial`.

## Stage 2: spanning reads (`_add_spanning`, `_twin` in poa_batch.mojo; `_ordered` in poa_types.mojo)

The spanning reads are ordered by `_ordered`:

- `GUIDE_ORDER` (`-p`, the default): abPOA's minimizer-Jaccard guide order (`order.guide_order`), ties broken by
  read content.
- `LONGEST_FIRST` (`-L`): `_longest_first`, ties broken by letter order (`order._before`, since 876ff1c).
- `INPUT_ORDER` (`-n`).

The first read becomes the graph, unless `start` already has nodes. Each later read is handled as follows:

- When `strand` is off, a read identical to one already added is added as a twin path (`_twin`: the earlier read's
  path repeated, `Graph.add_twin_path`).
- Otherwise the read is aligned (`_align_tracked`: `align_pinned` when pinning applies, otherwise the banded kernel
  over the whole graph) and fused (`Graph.fuse_nodes`).
- Under `strand`, a read scoring below `match * min(len(read), len(path 0)) / 3` is also aligned reverse-complemented,
  and the better of the two is kept.
- With `seeded`, `threads > 1` and `batch_size == 1`, `_maybe_prefetch` computes pins for the reads still to come
  (`prefetch_pin_anchors`) once the consensus path is unchanged since the last read and 4 or more reads remain.

With `batch_size > 1`, the first `_BATCH_WARMUP` (4) reads go in one by one. The rest go in snapshot batches of
`batch_size` (`_align_snapshot_batch`):

- duplicates within the batch and against earlier reads are taken out (when `strand` is off) and added as twins;
- the rest are aligned concurrently against one read-only snapshot of the graph (its topology and, when pinning,
  the heaviest path's `ReferenceIndex`), longest first over a work queue. One worker loop serves every thread
  count; `spread` runs one worker on the caller's thread;
- they are then fused in batch order;
- a read whose alignment raises has its error kept. After the batch, the first failing read's error in batch order
  is raised. There is no serial retry (7e99e1e).

Batching is a different algorithm from strict order, so its MSA can differ from that of `batch_size == 1`.

**Invariants.**

- (a) Under `GUIDE_ORDER` the consensus does not depend on the input order.
  - verify: `test_guide_order_gives_one_consensus_for_any_input_order` uses random permutations, a duplicated read,
    batch sizes 1 and 8, pinned and unpinned, unpolished and polished.
  - `tests/test_poa.mojo`: `test_the_consensus_does_not_depend_on_read_order` (reversed and rotated sets).
  - Since 876ff1c this holds for the one-sided reads too, in any order mode, as `_longest_first` breaks length ties
    by letter order. bugs: `test_one_sided_reads_give_one_consensus_in_any_input_order`.
- (b) For any `batch_size`, the result does not depend on `threads`.
  - verify: `test_thread_count_never_changes_the_result` uses threads 2, 3, 4 and 8 against 1, and batch sizes 1, 2,
    3, 8 and 64. It compares the MSA, the unpolished consensus, `foreign`, `reversed` and `anchors`.
  - verify: `test_large_read_sets_agree_across_threads` uses 40 spanning reads, so the prefetch runs.
- (c) The strand check works the same inside batches. The turned reads are exactly the ones turned by hand, or their
  complement when a turned read seeds the graph.
  - verify: `test_strand_check_inside_batches`.
- (d) A failing read raises.
  - verify: `test_a_failing_read_raises_after_its_batch` uses a gap open of 3e8, which pushes a one-letter-short
    read's every alignment under half the 32-bit sentinel. It runs strict and with batches at 1, 4 and 8 threads. A
    `PoaScratch` reused after the raise still gives what a fresh one gives.

## Stage 3: other copies' reads (`find_foreign`, anchored.mojo)

This stage runs when there are at least `FOREIGN_SPANNING` (3) spanning reads and some one-sided reads.

- `core` is the spanning reads' consensus (`Graph.heaviest_path_spanning` over the starting rows and the spanning
  paths).
- `worst` is the largest edit rate of any spanning read against `core` (karan unit costs, `GLOBAL`, divided by
  `len(core)`).
- Each one-sided read is aligned to `core` from its anchor (`_one_sided_align`: karan `PREFIX` or `SUFFIX`, or the
  read running past `core`'s far end, `bands.past_the_end`, when that costs less).
- A read is foreign when its cost exceeds `FOREIGN_RATIO` (1.5) × `worst` × the `core` letters it covers, plus
  `FOREIGN_SLACK` (3).

Both loops run in parallel, one aligner per worker. An item whose worker raised is computed again serially.

**Invariant.** Foreign reads cast no vote: they are added after the consensus is read. The result does not depend on
the thread count.

- verify: the `MIXED` shape in `test_thread_count_never_changes_the_result`.
- `tests/test_poa.mojo`: `test_another_copys_one_sided_reads_get_no_vote`.
- `tests/test_anchored_join.mojo`: `test_ends_checked_and_find_foreign_parallel_matches_serial`.

## Stage 4: one-sided reads into a spanned graph (`_add_anchored`, `_between_into`, `_past_anchor`)

Left reads (`PREFIX`) and right reads (`SUFFIX`) are added longest first (`_longest_first`, ties by letter order).
Each read is aligned only to the nodes `_between_into` allows: for a left read, the nodes reachable from the first
node of a member path; for a right read, the nodes that reach the last node of one. The members are the starting
rows and the spanning paths.

- Pinned: the read is pinned against the whole graph, and letters that land outside the allowed nodes are turned
  into insertions (`_past_anchor`).
- Unpinned: the topology is restricted to the allowed nodes (`Topology.compute_allowed`).
- A read identical to one already added in this call is a twin.

`_with_spanning` (poa.mojo) orders this: the non-foreign reads go in first. The consensus is then read with
`heaviest_path_spanning` (bounded: never past where the spanning paths end). The foreign reads go in after that, and
the strays are added last (`_add_strays`, in `options.mode`, unanchored). With `batch_size > 1`, `_add_anchored`
runs snapshot batches from its first read (no warmup), with twins taken out and no strand check.

**Invariant.**

- Rows spell reads.
- The consensus is a walk of the final graph, because adding reads only adds nodes and edges.
- The result does not depend on the thread count.
- verify: the `MIXED` and `FEW` shapes in the row/walk and thread tests.
- `tests/test_poa.mojo`: `test_reads_past_the_far_anchor_do_not_extend_the_consensus` (and `_unpinned`),
  `test_one_sided_reads_past_their_own_anchor_keep_their_pinned_places`, `test_a_spanning_read_wins_a_tie`.

## Stage 5: no spanning read (`_one_side`, `read_reach`, `trim_consensus`, `join_sides`)

`_without_spanning` (poa_sides.mojo) runs this stage. Each side is assembled alone by `_one_side`: the longest read
first (`_longest_first`), the rest in `PREFIX` or `SUFFIX` mode against the whole side graph. There is no twin
shortcut here, strict or batched. With `batch_size > 1`, the first 4 reads go in one by one and the rest in snapshot
batches. `_side_consensus` gives a side's consensus and its reads' reach (written once since 1e2c4ac, for six
copies before):

- The left consensus is `heaviest_path(order, paths, ANCHOR_SPREAD)`: forward, its start voted over
  `ANCHOR_SPREAD` (16) nodes (`graph.mojo`'s module function `_spread_vote`: the run of 16 nodes holding the most
  read starts wins, and the walk starts at its median start).
- The right consensus is `heaviest_path_backward(order, paths, ANCHOR_SPREAD)`: the mirror image, its end voted the
  same way.
- When both sides exist and `threads > 1`, `_two_sides` builds them in a 2-worker `spread` (the closure
  `build_side`). Each worker makes its own `PoaScratch`. The threads are split in proportion to the letters on each
  side, so each side's own `spread`s nest inside. A side whose worker raised is built again serially on the caller's
  scratch with all the threads (cover: `test_a_right_side_that_cannot_be_aligned_raises_from_its_worker`).

`read_reach(graph, consensus, paths, from_left)` gives, for each path, `k + 1` (from the left) or `len - k` (from the
right), where `k` is the furthest consensus position whose column holds a node of that path.

`trim_consensus` keeps the longest prefix (or suffix) that at least `min(least, reads)` reads reach. It does nothing
when `least <= 0` or there are no reaches. `least` is `options.min_cover` (`-c`, 5).

`join_sides(aligner, left, right, left_reach, right_reach, threads)` collects candidate placements of right over
left's end. Since 9295c99 each step is a function: `_pin_candidates`, `_end_overlap_candidates`, `_eval_candidates`,
`_best`, then `_tandem_candidates` and `_copy_join` inside a tandem array, else `_pick_unambiguous`.

- minimap2 pins (`pins.pins`) on 19-mers unique in both sides (`pinned.unique_pins`), kept when the overlap they
  imply reaches left's end and spans at least `JOIN_LEAST` (200) letters. Pins whose diagonals lie within
  `JOIN_DRIFT` (16) of the previous one form a group. Each group gives its pin with the most reads reaching past it
  on both sides (`_support`), ties to the group's middle;
- karan overlaps of left's last and right's first `JOIN_ENDS` (2000) letters (ends free, a match earning 1, an edit
  costing `JOIN_EDIT` (19), then `JOIN_EDIT_STRICT` (100)), kept when they reach left's end over 200 letters or more.

Each candidate is aligned out from its meeting point (`_placing`: karan `SUFFIX` back, `PREFIX` on, unit costs; its
CIGAR is walked once by `_walk_and_tally`). Candidates run in parallel (`_eval_candidates`); one whose alignment
raises is dropped. `_best` keeps the lowest
edit rate among placements of at least 200 letters and at least `JOIN_IDENTITY` (75%) identity, the longer overlap
on ties.

- **Inside a tandem array.** When left from the best placement's diagonal on is a tandem array (`repeat_period > 0`:
  8-mers recurring at one distance, up to 500, for 30% of them; since a0bae53 the period is the distance inside the
  winning ±max(1, p // 20) window where most 8-mers recur, the unit's length), candidates are made by moving the
  meeting point by whole copies (`_tandem_candidates`, `_same_phase`), up to `JOIN_SHIFTS` (64) each way. `_copy_join`
  joins at the best of these only when every other copy number, on the left letters both align, has more than
  `JOIN_MARGIN` (1.5) × its edits a letter plus `JOIN_MARGIN_FLOOR` (0.002). Hypotheses within half a period of the
  chosen diagonal, or under 200 letters, are not compared.
- **Otherwise** (`_pick_unambiguous`). The join is declined when a placement that lands right's letters elsewhere
  (more than 16 letters from where the chosen one lands them) is as good within the same margin.
- **When it declines.** It returns empty, and the two parts are reported unjoined.

After a join, the graph is rebuilt on the joined sequence (`plegma_backbone`, path 0), and every read is added
`PREFIX` or `SUFFIX` against it. The consensus is `heaviest_path_spanning` over the backbone. With one side only,
the side's consensus is trimmed, the graph is rebuilt on it, and the new consensus is trimmed again by the final
graph's reaches. When the sides stay apart, the left part is the backbone (left reads added `PREFIX` to it); the
longest right read starts a second path and the other right reads are added `SUFFIX` against it. The two parts in
`consensus` are the ones the side graphs gave.

**Invariants.**

- Joined output equals the truth the sides were cut from. The join declines when the overlap is under 200 letters,
  when the sides are apart, when they are unrelated or empty, or when both cuts lie inside identical tandem copies. A
  join is never at a wrong copy number.
  - verify: `test_join_sides_recovers_the_truth_or_declines` uses overlaps 200–3000, and 0–199.
  - verify: `test_join_sides_declines_inside_identical_tandem_copies` uses units 2–150.
  - verify: `test_join_sides_never_joins_at_a_wrong_copy` is a fuzz over units 2–200 at 0–5% divergence (84 trials);
    every join it makes is to the truth.
  - `tests/test_anchored_join.mojo`: serial and parallel `join_sides` agree, with and without copy shifts.
  - `tests/test_cover_pins_reference.mojo`: `test_join_sides_between_two_placements_and_past_a_refused_one` (two
    placements as good as each other are not joined; a candidate that cannot be aligned is dropped and the other
    joins).
- `read_reach` matches brute force and equals the read lengths for exact reads.
  - verify: `test_read_reach_of_exact_reads_is_their_length` and
    `test_read_reach_matches_brute_force_on_noisy_graphs`.
- `trim_consensus` matches brute force.
  - verify: `test_trim_consensus_matches_brute_force` runs 400 random cases.
- `repeat_period` returns the unit's length, and 0 on random sequence.
  - verify: `test_repeat_period_within_its_tolerance_and_zero_on_random` (the unit within its window, 0 on random).
  - bugs: `test_repeat_period_is_the_unit_length` (the unit itself, since a0bae53).
- The two sides' builds give at 2, 3, 5, 8 and 16 threads what they give at 1, and return.
  - verify: `test_build_side_threads_agree_and_finish`.
- When the sides stay apart, the left part is a walk of the final graph. The right part need not be.
  - verify: `test_unjoined_left_part_is_a_walk_and_the_right_part_recorded` asserts the left part and prints how
    many right parts are walks.

## Consensus (`consensus`, `polished`, `consensus_batch`, `ConsensusOptions.check`; consensus.mojo)

`consensus` runs `options.check()` (which includes `PoaOptions.check`) and `_check`:

- the number of anchors and strands is 0 or the number of reads;
- each anchor is in {`BOTH`, `LEFT`, `RIGHT`, `INSIDE`};
- each strand is in {0, 1, `STRAND_UNKNOWN`}.

No reads give one empty sequence. Empty anchors mean that every read is `BOTH`. `INSIDE` reads are dropped before the
POA. It then calls `poa_with_scratch` and `polished`.

`polished` handles the possible shapes of `made.consensus`. Polishing is on when there are rounds or a homopolymer
model, and the mode is `GLOBAL`.

- Two parts, or polishing off: the parts are returned as they are.
- One part: it is polished against every read not in `made.foreign`, each with its as-built anchor and its strand
  (flipped for reads in `made.reversed`, unless unknown).
- No parts (every read spans): the graph's heaviest path over `shown` (`Graph.heaviest_path(order, shown)`) is
  polished against every read as `BOTH`.

`consensus_batch` runs independent loci in parallel, longest first. It gives each worker `threads // workers` threads
and one `ConsensusScratch`. A locus whose worker raised is run again serially (`_run_locus`, which both call). Its
docstring claims results bit-exact with single calls; that holds because results do not depend on the thread count.

**Invariant.**

- Invalid input raises.
  - verify: `test_consensus_checks_its_input`.
- `INSIDE` reads do not change the consensus.
  - verify: `test_consensus_drops_inside_reads_before_the_poa`.
- Batch and single calls agree: `tests/test_parallel_scratch.mojo` `test_multi_locus_batch_apis_bit_exact`.
- cover: `test_consensus_keeps_each_reads_strand_through_inside_reads_and_turned_reads`,
  `test_consensus_batch_checks_its_lists_and_raises_a_locus_error`.

## Placement (placement.mojo)

`alignment_costs` turns abPOA scores into karan costs. It doubles them so that an odd match converts exactly:

- mismatch = 2(mismatch + match);
- a gap of k letters = 2·open + k(2·extend + match), per piece; two pieces when the scoring is convex (and the second
  piece's letter cost is positive), one otherwise.

The global least-cost alignment is then the best-scoring one.

`_place_one` aligns a read to its cluster's consensus with karan (`Ties.LEFT`), in a mode chosen by its anchor
(`PREFIX`, `SUFFIX`, `INFIX` for `INSIDE`, or `GLOBAL`). If the read has no cluster, it is aligned to each consensus and
placed in the cheapest (the first on ties), with `margin` the cost gap to the next cheapest. Under `options.poa.strand`,
clustered and phased first turn each spanning read to the longest spanning read's strand (`_oriented`, since 208d6d9;
see `clusters_region_surfaces.md`), and `Placement.reversed` says which were turned. `_placed` does this in parallel,
heaviest work first; a read whose worker raised is placed again serially.

**Invariant.** A placement's CIGAR spells its read span against its consensus span (`=` letters equal, `X`
letters differ), its `cost` equals the CIGAR's cost under the doubled scoring, and without a given cluster the
cluster is the cheapest and `margin` the second cheapest minus it.

- verify: `test_placement_cost_cigar_and_margin`, spanning and `INSIDE` reads, two-piece and affine scoring.
- cover: `test_oriented_turns_spanning_reads_to_the_longest_ones_strand`.

## Known limitations (open)

- **An unjoined right part need not be a walk of the final graph.** It comes from the right side's own graph; the
  final graph rebuilds the right reads from the longest one. The stage review saw 2 of 6 simulated cases where it is
  not a walk. The CLI's GFA consensus path (`-r 4`) is a path of the final graph (with no spanning read, the backbone,
  path 0), so it is unaffected. Recorded by `test_unjoined_left_part_is_a_walk_and_the_right_part_recorded`.

## Fixed since the review

Their regression tests are in `tests/test_poa_bugs.mojo`; each failed on c7b17d8.

| Commit | Defect | Regression test |
|---|---|---|
| a2670f7 | `poa` skipped `PoaOptions.check()`: order 99 ran as input order | `test_poa_rejects_options_check_rejects` |
| a2670f7 | More anchors than reads ran silently | `test_poa_rejects_more_anchors_than_reads` |
| a2670f7 | Fewer anchors than reads: `ends_checked` read past `anchors` | (1) |
| a2670f7 | An `INSIDE` read was built as a spanning read | `test_poa_does_not_build_an_inside_read_as_spanning` |
| 876ff1c | One-sided reads tied on length went in input order (2) | (3) |
| a0bae53 | `repeat_period` gave a period in its window, not the unit (4) | `test_repeat_period_is_the_unit_length` |
| 40ccaec | A starting MSA whose rows hold no letter gave an empty consensus (5) | (6) |
| ecc3ff6 | `poa` unchecked `names` length, `polished` skipped checks, `_pick_unambiguous` compared self | (7) |

1. `test_poa_with_fewer_anchors_than_reads_raises`.
2. With no spanning read, the stage review found one case in 60 rotated read sets: swapping two 801-letter left
   reads changed the unpolished consensus, against `-p`'s help text. Ties go by letter order now (`order._before`),
   in `_add_anchored`, `_one_side`, the rebuild after a join, and `-L`. Gate (with 779706f): consensus outputs
   identical; MSA and GFA layouts of tied one-sided reads moved; one region moved, chr19:57873332-57881096, outside
   the benchmark.
3. `test_one_sided_reads_give_one_consensus_in_any_input_order`.
4. It returned the first p whose ±max(1, p // 20) window held the most recurrences: p − 1 for units under 40 (2 for a
   unit of 3), 96 for 100, 239 for 250. No wrong join from it was seen. It now returns the distance inside that window
   where most 8-mers recur. Gate identical.
5. The second review's (2026-12-06; the test failed at e7a04f3). `from_msa` of rows of gaps alone makes columns and
   paths but no node; `poa` took the branch for a graph with paths, every node a read aligned to was dropped, and
   three left and three right exact reads of one 200-letter sequence gave an empty consensus over 404 columns. It
   raises now. Gate identical.
6. `test_a_starting_msa_without_a_letter_is_refused`.
7. `test_poa_rejects_mismatched_names_length`, `test_polished_validates_options_and_lengths`,
   `test_pick_unambiguous_skips_best_self_comparison`. Gate identical.

The snapshot batch lost its serial and retry copies in 7e99e1e: a failed read's error is kept and raised after its
batch (`test_a_failing_read_raises_after_its_batch`).

## Accuracy against spoa and abPOA

Measured by the stage review at b335063, not re-run since; its scripts (`build/review/sim.py`, `dist.mojo`) were not
kept. Each class has 4 replicates. The table gives the summed edit distance to the truth (`karan.distance`). spoa ran
with `-l 1` (global) and abPOA with its defaults. "plegma" is `plegma poa` with default polishing; "P0" is the same
with `-P 0,0`. Reads were simulated with substitutions, insertions and deletions at equal shares.

| class | plegma | P0 | spoa | abPOA |
|---|---|---|---|---|
| random 1.5 kb, 5–15%, n = 5/10/30 | 107 | 448 | 411 | 468 |
| tandem, unit 2 | 11 | 53 | 22 | 32 |
| tandem, unit 6 | 0 | 19 | 8 | 12 |
| tandem, units 30–150 | 1 | 34 | 28 | 30 |
| homopolymer-rich, 5% (×3 in runs) | 160 | 281 | 295 | 273 |
| homopolymer-rich, 10% (×3 in runs) | 644 | 607 | 608 | 589 |

- Polished plegma was the most accurate in every class but homopolymer-rich reads at 10%, where indels inside runs
  reach 30%. There polishing made the consensus worse than plegma's own unpolished POA in 2 of 4 sets.
- Unpolished, plegma's POA was a little worse than spoa on short-unit tandem arrays (units 2 and 6).
