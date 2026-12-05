# Building the POA from reads

This document covers `plegma/poa.mojo`, `plegma/anchored.mojo`, `plegma/join.mojo`, `plegma/placement.mojo` and
`plegma/consensus.mojo` (polishing is treated as a black box). For each stage it gives what the stage does, the
invariant the stage must keep, and the test that checks it. Tests named `verify:` are in
`tests/test_verify_poa.mojo`, and tests named `repro:` are in `tests/repro_poa.mojo`. A repro test fails on the
current code.

A read is anchored in one of four ways:

- `BOTH`: it spans the local assembly.
- `LEFT`: it is fixed at the start.
- `RIGHT`: it is fixed at the end.
- `INSIDE`: it covers neither anchor. Only `consensus` and the clustering callers accept `INSIDE`.

The kernel modes are `GLOBAL`, `LOCAL` and `EXTENSION`, plus `PREFIX` for left reads and `SUFFIX` for right reads.

## Entry: `poa` / `poa_with_scratch` (poa.mojo)

`poa(names, seqs, anchors, options, start)` builds into `start`, which is an empty graph or the graph of an MSA
given with `-i`. `poa_with_scratch` does the same and reuses a `PoaScratch` (topology, kernel workspace, pinned-window
scratch and one-sided buffers) and a karan `Aligner`. When there are no reads and no starting rows, it returns an
empty `Poa`.

- It checks nothing. It never calls `PoaOptions.check()`, never compares `len(anchors)` with `len(seqs)`, and never
  rejects `INSIDE`. Callers must validate first. `consensus` does, and so does the CLI.
  - repro: `test_poa_rejects_options_check_rejects` shows that order 99 runs as the input order.
  - repro: `test_poa_rejects_more_anchors_than_reads`.
  - repro: `test_poa_with_fewer_anchors_than_reads_raises`. `ends_checked` reads `anchors[r]` out of bounds
    (anchored.mojo:92). This aborts under bounds assertions.
  - repro: `test_poa_does_not_build_an_inside_read_as_spanning`. An `INSIDE` read falls into the `else` of the anchor
    split and is aligned as a spanning read.
- `poa` mutates its inputs. Under `strand`, a read it turns has its `seqs` entry replaced by the reverse complement,
  and its `names` entry gets `_reverse_complement` appended.
- The `Poa` it returns holds:
  - `graph`;
  - `shown`: the starting rows, then one path per read in input order;
  - `spanning`: the spanning read indices;
  - `consensus`: empty when every read spans, otherwise one or two parts;
  - `foreign`: reads that cast no vote (another copy's, or strays);
  - `reversed`;
  - `anchors`: as built, with a stray listed as `BOTH`.

**Invariant, for every shape.**

- Each read's path spells the read (or its reverse complement if it is in `reversed`).
- Each step of the path is an edge, and no path visits a column twice.
- The read's `msa()` row, with the gaps removed, is the read.
- verify: `test_rows_spell_reads_and_the_consensus_is_a_walk_for_every_shape` covers 7 shapes, random and tandem
  truths, pinned and unpinned, and batch sizes 1 and 8.

## Stage 1: checking the ends (`ends_checked`, anchored.mojo)

For every read given as spanning that is at least `END_LETTERS` (100) long, `ends_checked` compares its first or last
100 letters with:

- the other spanning reads (if any of them agrees within `END_EDITS` = 35 edits, that end holds);
- otherwise each one-sided read anchored at that end. The end holds unless more of them disagree than agree.

The result is `BOTH` (both ends hold), `LEFT` (only the start holds), `RIGHT` (only the end holds) or `_STRAY`
(neither end holds). It runs in parallel over the spanning reads with one aligner per worker. A worker's failure is
recomputed serially.

**Invariant.** The labels depend on read content alone, not on thread count. One-sided reads keep their anchors.

- verify: `test_ends_checked_follows_the_ends_that_agree` builds reads with a foreign head, a foreign tail, both or
  neither, at 1 and 4 threads.

## Stage 2: spanning reads (`_add_spanning`, `_ordered`, `_twin`)

The spanning reads are ordered by `_ordered`:

- `GUIDE_ORDER`: abPOA's minimizer-Jaccard guide order, in which ties are broken by read content.
- `LONGEST_FIRST`: ties are broken by input index.
- `INPUT_ORDER`.

The first read becomes the graph. Each later read is handled as follows:

- When `strand` is off, a read identical to one already added is added as a twin path (`_twin`: the earlier read's
  edges are bumped).
- Otherwise the read is aligned (`_align_tracked`: `align_pinned` when `seeded`, otherwise the banded kernel over the
  whole graph) and fused (`Graph.fuse_nodes`).
- Under `strand`, a read scoring below `match * min(len, len(path 0)) / 3` is also aligned reverse-complemented, and
  the better of the two is kept.
- With `threads > 1` and `batch_size == 1`, `_maybe_prefetch` speculatively pins the remaining reads against the
  consensus once it stops changing.

With `batch_size > 1`, the first `_BATCH_WARMUP` (4) reads go in sequentially. The rest go in snapshot batches of
`batch_size` (`_align_snapshot_batch`):

- duplicates within the batch and against earlier reads are taken out;
- the rest are aligned concurrently against one read-only snapshot of the graph (its topology and the
  heaviest-path `ReferenceIndex` for pinning), longest first over a work queue;
- they are then fused in order;
- a read whose alignment raises has its error kept, and after the batch the first failing read's error (in batch
  order) is raised.

Batching is a different algorithm from strict order, so its MSA can differ from that of `batch_size == 1`.

**Invariants.**

- (a) Under `GUIDE_ORDER` the consensus does not depend on the input order.
  - verify: `test_guide_order_gives_one_consensus_for_any_input_order` uses random permutations, a duplicated read,
    batch sizes 1 and 8, pinned and unpinned, unpolished and polished.
- (b) For any `batch_size`, the result does not depend on `threads`.
  - verify: `test_thread_count_never_changes_the_result` uses threads 2, 3, 4 and 8 against 1, and batch sizes 1, 2,
    3, 8 and 64. It compares the MSA, the unpolished consensus, `foreign`, `reversed` and `anchors`.
  - verify: `test_large_read_sets_agree_across_threads` uses 40 reads, so the prefetch runs.
- (c) The strand check works the same inside batches. The turned reads are exactly the ones turned by hand, or their
  complement when a turned read seeds the graph.
  - verify: `test_strand_check_inside_batches`.
- (d) A failing read raises.
  - verify: `test_a_failing_read_raises_after_its_batch` uses a gap open of 3e8, which pushes a one-letter-short
    read's every alignment under half the 32-bit sentinel. It runs strict and with batches at 1, 4 and 8 threads. A
    `PoaScratch` reused after the raise still matches a fresh one.

## Stage 3: other copies' reads (`find_foreign`, anchored.mojo)

This stage runs when there are at least `FOREIGN_SPANNING` (3) spanning reads and some one-sided reads.

- `worst` is the largest edit rate of any spanning read against `core`, the consensus of the spanning reads
  (`heaviest_path_spanning`).
- Each one-sided read is aligned one-sided against `core` (`_one_sided_align`: karan `PREFIX` or `SUFFIX`, or past
  the end when that costs less).
- A read is foreign when its cost exceeds `FOREIGN_RATIO` (1.5) × `worst` × the letters it covers, plus
  `FOREIGN_SLACK` (3).

**Invariant.** Foreign reads cast no vote: they are added after the consensus is read. The result does not depend on
the thread count.

- verify: the `MIXED` shape in `test_thread_count_never_changes_the_result`.
- Also covered elsewhere: `test_poa.mojo::test_another_copys_one_sided_reads_get_no_vote`.

## Stage 4: one-sided reads into a spanned graph (`_add_anchored`, `_between_into`, `_past_anchor`)

Left reads (`PREFIX`) and right reads (`SUFFIX`) are added longest first, with ties broken by input index. Each read
is aligned only to the nodes between the anchors (`_between_into`: nodes reachable from the starts of the spanning
paths, or reaching their ends):

- pinned: letters that land outside that region are turned into insertions (`_past_anchor`);
- unpinned: the topology is restricted to that region (`compute_allowed`).

The non-foreign reads go in first. The consensus is then read with `heaviest_path_spanning`, which is bounded by
where the spanning reads end. The foreign reads go in after that, and the strays are added last (`_add_strays`, in the
options' mode). Batching behaves as in stage 2, with no strand check.

**Invariant.**

- Rows spell reads.
- The consensus is a walk of the final graph, because adding reads only adds nodes and edges.
- The result does not depend on the thread count.
- verify: the `MIXED` and `FEW` shapes in the row/walk and thread tests.

## Stage 5: no spanning read (`_one_side`, `build_side`, `read_reach`, `trim_consensus`, `join_sides`)

Each side is assembled alone by `_one_side`: the longest read first, and the rest in `PREFIX` or `SUFFIX` mode
against the whole side graph. Batches follow the stage-2 warmup, without dedupe.

- The left consensus is the forward heaviest path, its start voted over `ANCHOR_SPREAD` (16) nodes.
- The right consensus is the backward heaviest path.
- When both sides exist and `threads > 1`, the two sides are built in a 2-worker `spread` (`build_side`). Each
  worker has its own `PoaScratch`, and the threads are split in proportion to the bases on each side, so the nested
  `spread`s run inside. A side that raises is rebuilt serially on the caller's scratch.

`read_reach(graph, consensus, paths, from_left)` gives, for each path, `k + 1` (from the left) or `len - k` (from the
right), where `k` is the furthest consensus position whose column holds a node of that path.

`trim_consensus` keeps the longest prefix (or suffix) that at least `min(least, reads)` reads reach. With fewer
reads than `least`, it keeps what all of them reach. It does nothing when `least <= 0` or there are no reaches.

`join_sides(left, right, …)` collects candidate placements:

- minimap2 pins on 19-mers unique in both sides, kept when the overlap they imply is at least `JOIN_LEAST` (200)
  letters and reaches left's end, grouped by diagonal within `JOIN_DRIFT`, and the best-supported pin of each group
  taken;
- karan end-overlaps at edit costs of 19 and 100.

Each candidate is aligned out from its meeting point (`_placing`). `_best` keeps the lowest edit rate among overlaps
of at least 200 letters that are at least 75% identical.

- **Inside a tandem array.** When the overlap is inside a tandem array (`repeat_period` > 0), candidates are made by
  shifting the meeting point whole copies (`_same_phase`), up to `JOIN_SHIFTS` (64) each way. `_copy_join` joins
  only when every other copy number is worse by more than `JOIN_MARGIN` (1.5×) + `JOIN_MARGIN_FLOOR` on the left
  letters that both cover.
- **Otherwise.** The join is declined when a placement off the chosen path is as good within the same margin.
- **When it declines.** It returns empty, and the two parts are reported unjoined.

After a join, the graph is rebuilt on the joined backbone (`plegma_backbone`, path 0), and every read is re-added
`PREFIX` or `SUFFIX` against it. With one side only, the consensus is trimmed, rebuilt on the backbone, and trimmed
again.

**Invariants.**

- Joined output equals the truth the sides were cut from. The join declines when the overlap is under 200 letters,
  when the sides are apart, when they are unrelated or empty, or when both cuts lie inside identical tandem copies. A
  join is never at a wrong copy number.
  - verify: `test_join_sides_recovers_the_truth_or_declines` uses overlaps 200–3000, and 0–199.
  - verify: `test_join_sides_declines_inside_identical_tandem_copies` uses units 2–150.
  - verify: `test_join_sides_never_joins_at_a_wrong_copy` is a fuzz over units 2–200 at 0–5% divergence: 84
    trials, 64 joined, all to the truth.
- `read_reach` matches brute force and equals the read lengths for exact reads.
  - verify: `test_read_reach_of_exact_reads_is_their_length` and
    `test_read_reach_matches_brute_force_on_noisy_graphs`.
- `trim_consensus` matches brute force.
  - verify: `test_trim_consensus_matches_brute_force` runs 400 random cases.
- `repeat_period` returns a period that has the true unit within its tolerance window, and returns 0 on random
  sequence.
  - verify: `test_repeat_period_within_its_tolerance_and_zero_on_random`.
  - Bug: it does not return the unit itself. It returns the first candidate whose ±max(1, p//20) window covers the
    true distance: p−1 for p < 40 (2 for a period-3 array), 96 for 100, 239 for 250.
  - repro: `test_repeat_period_is_the_unit_length`. The join fuzz above shows no wrong join caused by it.
- `build_side` gives results identical to 1 thread at 2, 3, 5, 8 and 16 threads, and returns.
  - verify: `test_build_side_threads_agree_and_finish`.
- Not every part is a walk of the final graph. When the sides stay apart, the left part is the graph's backbone and
  is a walk. The right part comes from the right side's own graph, and in 2 of 6 simulated cases it is not a walk of
  the final graph. The CLI's GFA consensus path is the final graph's own heaviest path, so it is unaffected.
  - verify: `test_unjoined_left_part_is_a_walk_and_the_right_part_recorded` records this.
- Order dependence: one-sided reads are ordered longest first with ties by input index, so the consensus can depend
  on input order when two reads on one side have the same length. That contradicts `-p`'s help text ("the consensus
  is the same in any input order").
  - repro: `test_one_sided_reads_give_one_consensus_in_any_input_order`. Swapping only two 801-letter left reads
    changes the unpolished consensus (polish off, so it is this stage's). Found in 1 of 60 rotated read sets.

## Consensus (`consensus`, `polished`, `consensus_batch`, `ConsensusOptions.check`; consensus.mojo)

`consensus` runs `options.check()` (which includes `PoaOptions.check`) and `_check`:

- the number of anchors and strands is 0 or the number of reads;
- each anchor is in {`BOTH`, `LEFT`, `RIGHT`, `INSIDE`};
- each strand is in {0, 1, `STRAND_UNKNOWN`}.

Empty anchors mean that every read is `BOTH`. `INSIDE` reads are dropped before the POA. It then calls
`poa_with_scratch` and `polished`.

`polished` handles the possible shapes of `made.consensus`:

- Two parts, or polishing off (no rounds and no homopolymer model, or a mode other than `GLOBAL`): the parts are
  returned as they are.
- One part: it is polished against every non-foreign read, each with its as-built anchor and its strand (flipped for
  reads in `made.reversed`).
- No parts (every read spans): the graph's heaviest path over `shown` is polished against every read.

`consensus_batch` runs independent loci in parallel. It gives each worker `threads // workers` threads and claims
results bit-exact with serial calls. That holds because results do not depend on the thread count.

**Invariant.**

- Invalid input raises.
  - verify: `test_consensus_checks_its_input`.
- `INSIDE` reads do not change the consensus.
  - verify: `test_consensus_drops_inside_reads_before_the_poa`.
- Covered elsewhere: `test_parallel_scratch.mojo::test_multi_locus_batch_apis_bit_exact`.

## Placement (placement.mojo)

`alignment_costs` turns abPOA scores into karan costs. It doubles them so that an odd match converts exactly:

- mismatch = 2(mismatch + match);
- a gap letter = 2·extend + match over 2·open.

The global least-cost alignment is then the best-scoring one.

`_place_one` aligns a read to its cluster's consensus, in a mode chosen by its anchor (`PREFIX`, `SUFFIX`, `INFIX`
or `GLOBAL`, with left ties). If the read has no cluster, it is aligned to each consensus and placed in the
cheapest, with `margin` set to the cost gap to the next cheapest. `_placed` does this in parallel; a worker's
failure is recomputed serially.

**Invariant.** A placement's CIGAR spells its read span against its consensus span (`=` letters equal, `X`
letters differ), its `cost` equals the CIGAR's cost under the doubled scoring, and without a given cluster the
cluster is the cheapest and `margin` the second cheapest minus it.

- verify: `test_placement_cost_cigar_and_margin`, spanning and `INSIDE` reads, two-piece and affine scoring.

## Accuracy against spoa and abPOA

Each class has 4 replicates. The table gives the summed edit distance to the truth, measured with
`karan.distance`.

- spoa ran with `-l 1` (global) and abPOA with its defaults.
- "plegma" is `plegma poa` with default polishing. "P0" is the same with `-P 0,0`.
- Reads are simulated with substitutions, insertions and deletions at equal shares.
- The scripts are `build/review/sim.py` and `build/review/dist.mojo` (distances in `build/review/dist.tsv`).

| class | plegma | P0 | spoa | abPOA |
|---|---|---|---|---|
| random 1.5 kb, 5–15%, n = 5/10/30 | 107 | 448 | 411 | 468 |
| tandem, unit 2 | 11 | 53 | 22 | 32 |
| tandem, unit 6 | 0 | 19 | 8 | 12 |
| tandem, units 30–150 | 1 | 34 | 28 | 30 |
| homopolymer-rich, 5% (×3 in runs) | 160 | 281 | 295 | 273 |
| homopolymer-rich, 10% (×3 in runs) | 644 | 607 | 608 | 589 |

- Polished plegma is the most accurate in every class but one: homopolymer-rich reads at 10%, where indels inside
  runs reach 30%. There polishing makes the consensus worse than plegma's own unpolished POA in 2 of 4 sets (207
  against 162, and 165 against 139).
- Unpolished, plegma's POA is a little worse than spoa on short-unit tandem arrays (units 2 and 6).
