# plegma's design

This file maps the code to the pipeline, stage by stage, for whoever changes it next. For each stage it says what
the stage does and where, the invariant it must keep, the tests that check it and their oracle, and its known
limitations. The stage reviews in `docs/design/` go deeper:

| File | Stages |
|---|---|
| [`kernel_graph.md`](design/kernel_graph.md) | letters, guide order, graph, topology, kernel, CIGAR walkers, tracing |
| [`pins_reference.md`](design/pins_reference.md) | seeds, chains, pins, pinned alignment, the reference MSA, nesting |
| [`poa.md`](design/poa.md) | building the POA (spanning, one-sided, join), consensus, placement |
| [`polish.md`](design/polish.md) | polishing: edit distance, pair HMM, homopolymer runs |
| [`clusters_region_surfaces.md`](design/clusters_region_surfaces.md) | clustered, phased, regions, CLI, C API, Python |

The code as described is `main` at aa104c2 (2026-12-05). Numbers the stage reviews measured and that were not
re-run since are marked with the commit they were measured at.

## Two commands over one library

- `plegma poa` is the general POA. Each sequence is aligned to the whole graph, or between pins to the consensus
  path, with abPOA's modes, scoring and adaptive band (`plegma/kernel.mojo`). The consensus is then polished
  (`plegma/polish.mojo`). Reads may be anchored at both ends of a local assembly or at one.
- `plegma ref` is the MSA anchored on a reference, for pgrealign (`plegma/reference.mojo`). Each sequence is aligned
  to the reference alone at minimap2's asm5 costs, pinned as minimap2 pins it given the reference's flanks
  (`plegma/pins.mojo`), and its letters go in the reference letters' columns.

Both are calls of the library. The public API is what `plegma/__init__.mojo` exports. The CLI (`cli/`), the C API
(`capi/`) and Python (`python/plegma.py`, ctypes over the C API) are thin surfaces over it (stage 13).

## The pipeline

| # | Stage | Modules |
|---|---|---|
| 1 | Input and alphabet | `cli/records.mojo`, `plegma/alphabet.mojo`, `capi/plegma_capi.mojo` `_reads` |
| 2 | Guide order | `plegma/order.mojo`, `poa._ordered` |
| 3 | Graph and topology | `plegma/graph.mojo`, `plegma/topology.mojo`, `plegma/cigar.mojo` |
| 4 | Alignment kernel | `plegma/kernel.mojo`, `plegma/kernel_simd.mojo` |
| 5 | Seeds, chains, pins | `plegma/seeds.mojo`, `plegma/chain.mojo`, `plegma/pins.mojo` |
| 6 | Pinned alignment | `plegma/pinned.mojo` |
| 7 | Building the POA | `plegma/poa.mojo`, `plegma/anchored.mojo`, `plegma/join.mojo` |
| 8 | Consensus | `plegma/consensus.mojo`, `Graph.heaviest_path*` |
| 9 | Polishing | `plegma/polish.mojo`, `bands.mojo`, `likelihood.mojo`, `run_lengths.mojo`, `homopolymer.mojo` |
| 10 | Several consensus sequences | `clusters.mojo`, `clustered.mojo`, `phased.mojo`, `placement.mojo`, `runs.mojo` |
| 11 | pgphase's region rules | `plegma/region.mojo` |
| 12 | The reference MSA | `plegma/reference.mojo` (with stage 5) |
| 13 | Surfaces | `cli/`, `capi/`, `python/plegma.py` |
| 14 | Tracing and threads | `plegma/trace.mojo`, karan's `spread` |

### 1. Input and alphabet

- **What.** The CLI reads one FASTA or FASTQ file, gzip or not, once (`cli/records.mojo` `Records`, over sporos). It
  upper-cases every letter (`upper`) and keeps every other byte. Each header's words after the name may set
  `anchor=both|left|right` and `strand=0|1`. With `-l` the input lists files, each aligned on its own. The C API
  (`_reads`, `_letter`) keeps A, C, G and T in either case and makes any other byte N. In the library,
  `alphabet.encode_base` (and its 32-wide `encode_into`) and `base_code` map A, C, G and T in either case to 0–3 and
  every other byte to 4 (`N_CODE`). Since 24ec422 U is another letter there too, not T. `reverse_complement`
  still turns U (and u) into A.
- **Invariant.** Every map matches its table for all 256 bytes, and `encode_into` matches `encode_base` at every
  length around its vector width.
- **Tests.** `test_verify_kernel_graph.mojo` `test_alphabet_codes_every_byte` (the docstrings' tables);
  `test_alphabet.mojo`; `test_kernel_graph_bugs.mojo` `test_a_letter_the_kernel_matches_lands_on_its_node` (the
  kernel and `fuse_nodes` agree on U).
- **Known limitations.** The CLI keeps IUPAC letters (R, Y, U, ...) in the reads and so in the MSA and the
  consensus; the C API makes them N (no test in the tree; error-free reads with U or R at one place through
  `plegma poa -r 0` and `plegma_consensus` show it). N scores as a mismatch against everything (stage 4).
  `reverse_complement` turns U into A, though U is no base elsewhere (met only under `-s`; no test).

### 2. Guide order

- **What.** `guide_order(seqs, k=19, w=10)` keys each sequence by the 2-bit forward k-mers at its sporos minimizer
  positions (`_minimizer_keys`, a sorted multiset) and scores pairs by multiset Jaccard. The most similar pair goes
  first, then the sequence most similar in sum to those placed. Ties, and the order within the first pair, go by
  the sequences (longer first, then letter order), so the order does not depend on input order. `poa._ordered`
  applies `GUIDE_ORDER` (`-p`, the default), `LONGEST_FIRST` (`-L`, ties by input index) or `INPUT_ORDER` (`-n`) to
  the spanning reads.
- **Invariant.** A permutation, the same for any input order of the same sequences, and an identical pair first.
- **Tests.** `test_verify_kernel_graph.mojo` `test_guide_order_is_a_permutation_independent_of_input_order`
  (permutation oracle); `test_order_clusters.mojo` (parallel against serial); `test_kernel_graph_bugs.mojo`
  `test_guide_order_refuses_k_past_31` (fixed in 24ec422: k = 32 shifted a UInt64 by 64).
- **Known limitations.** `_minimizer_keys` returns no keys below k + w letters, though k + w − 1 letters hold a
  full window. Reads of 19–28 letters have similarity 0 to everything, so an identical pair of 28-letter reads is
  not placed first. No test in the tree; any 28-letter ACGT read at k 19, w 10 gives no keys.

### 3. Graph and topology

- **What.** `Graph` (`graph.mojo`) is flat arrays: per node a letter and a column, per edge a weight (the path
  steps over it), in- and out-edge lists in creation order, and each sequence's path. `add` appends a sequence as
  new nodes; `fuse_nodes` puts letter j on `aligned[j]` when the bytes are equal, else on the node with that byte in
  its column (made if needed), and an inserted letter on a new column; `add_twin_path` repeats an identical read's
  path. `from_msa` makes one column per MSA column and a node per distinct letter in it; `msa` writes each path over
  `column_order`. `Topology` (`topology.mojo`) holds a Kahn order (first in first out), each node's rank and
  `remaining` (the length of its heaviest out-edge path); `compute_allowed` restricts it to a node subset, and
  `compute`, `compute_allowed` and `recompute_remaining` work in place on reused buffers (`node_order_into`).
  `cigar.mojo` holds `cigar_runs` and the zero-allocation walkers `pairing_from_cigar`, `query_at` and
  `haplotype_at`, which take karan's CIGARs alone (=, X, M, I, D with lengths; stated in 24ec422).
- **Invariant.** After every fuse: nodes and columns acyclic, each path spells its sequence along edges, edge
  weights equal path steps, at most one node per letter in a column, every MSA row spells its sequence. `order` is
  a permutation with every edge forward and `rank` its inverse.
- **Tests** (`test_verify_kernel_graph.mojo`): `test_fused_graph_keeps_its_invariants` (from the paths alone),
  `test_topology_against_brute_force`, `test_from_msa_then_msa_keeps_every_column`,
  `test_cigar_walkers_against_the_columns` (SAM's column rules) and `test_cigar_walkers_agree_with_karans_rows`
  (karan). Also `test_graph.mojo`, `test_topology_simd.mojo`, `test_cigar.mojo`.
- **Known limitations.** `from_msa(rows).msa()` keeps every column's letters and every row, but moves columns that
  no row orders: `AC-G`/`AC-G` comes back as `A-CG`/`A-CG`. `plegma poa -i` builds its start graph with `from_msa`,
  so its MSA may reorder such columns. No test in the tree reproduces it;
  `test_from_msa_then_msa_keeps_every_column` checks only that columns and rows are kept.

### 4. The alignment kernel

- **What.** `Workspace.align` (`align_to_graph` over the whole graph, `align_between` between two nodes, `SOURCE`
  and `SINK` for the ends) runs abPOA's DP over the nodes in topological order. `Scoring` holds abPOA's scores
  (maximised): convex (two-piece) gaps when both opens are positive, affine when `open2` is 0, linear when `open1`
  is 0. Modes: `GLOBAL`, `LOCAL`, `EXTENSION` (abPOA's `-m 0/1/2`), and `PREFIX` and `SUFFIX` for reads fixed at
  the start or the end of a local assembly (letters past a sink, or before a source, free). Each row holds H and the
  two deletion states over its band; insertions are a prefix maximum across SIMD lanes (`kernel_simd.mojo`). Nodes
  with one predecessor take a fused path; others take each predecessor in turn, heaviest edge first. Rows use
  16-bit lanes when every score fits (`_fits_16_bits`) or, rebased per row (`base_of`), when the band is narrow
  enough (`_rebased_fits`, `REBASED_SPAN`); else 32 bits. Memory follows the band: a row goes back to the pool
  after its last successor, and the traceback keeps one byte per cell (three more at nodes with several
  predecessors). The adaptive band (`GLOBAL`, `PREFIX`, `SUFFIX` when `band_b >= 0`) reaches `b + f·m` letters, at
  most `band_max` (`Workspace.align`; the pinned windows too since aa104c2), either side of the predecessors' best
  cells and of the diagonal the heaviest remaining path leaves. A band that misses the end, or a one-sided read
  scoring under a third of `match·m`, is retried in a band of `2b + 10` and `2f`, uncapped. Ties: diagonal first, then KSW2's gap order, then
  the heavier (then earlier) edge.
- **Invariant.** Unbanded, the score equals a plain DP from the definitions in every mode and gap model; banded it
  is never above it and equal once the band is wider than the query. The traceback's alignment rescored from the
  scoring alone equals the DP's score. On one path, letters land where karan's `Ties.KSW2` puts them.
- **Tests** (`test_verify_kernel_graph.mojo`): `test_kernel_scores_equal_a_plain_graph_dp` and
  `test_kernel_edge_cases_equal_the_plain_dp` (scalar DP oracle),
  `test_alignment_between_two_nodes_equals_the_plain_dp`,
  `test_long_alignments_in_rebased_16_bit_lanes`, `test_traceback_scores_its_alignment_in_every_mode`,
  `test_scores_equal_abpoa` and `test_extension_takes_abpoas_best_cell_not_the_empty_extension` (abPOA 1.5.7
  fixtures, `experiments/validate/verify_kernel_graph_abpoa.py`), `test_single_path_alignment_takes_karans_ksw2_ties`
  (karan), `test_equal_moves_take_the_heavier_predecessor`. `test_kernel.mojo` checks the traceback rescored by
  `tests/checks.mojo` `rescored` under convex, affine and linear gaps.
- **Known limitations.**
  - N matches nothing, not even N, and scores as a mismatch; abPOA scores N 0 against anything, so scores differ on
    reads with N (`test_n_matches_nothing` records it).
  - `EXTENSION`'s docstring says "as far as it pays", but the mode takes abPOA `-m 2`'s best cell and never offers
    the empty extension, so its score can be below 0 (`test_extension_takes_abpoas_best_cell_not_the_empty_extension`).

### 5. Seeds, chains and pins

- **What.** A port of minimap2 2.31 at `-x asm5 -z200000,10000 -r2k`, as dipcall runs it. `seeds.sketch` is
  `mm_sketch` (w = k = 19); `ReferenceIndex` holds each hash's occurrences and `max_occ`, built once and read-only
  after (shared across `on_reference`'s threads, cached per consensus path in `WindowScratch`); `collect_anchors`
  applies minimap2's seed filters and makes forward anchors under one sorted `UInt64` key. `chain.rmq_chains` is
  `mg_lchain_rmq` plus backtrack, with minimap2's Float32 gap penalty, an outer segment tree and the inner window in
  a linked list over a count tree; `primary_chain` takes the best chain and re-chains at bw_long when minimap2's
  rescue test says so. `pins._pins_from_chain` follows `mm_align1`: bad-end and bad-seed filters, then pins at
  anchor ends − 9 once both sequences moved 200 letters. `pins_in_context` pins with flanks as seed context and
  crops to the pair. `pinned_pairing` aligns between pins with karan and shifts each gap left as minimap2's
  `mm_fix_cigar` does (`_left_aligned`).
- **Invariant.** Anchors are minimap2's as a set; the best chain is minimap2's `CN 0`; pins are minimap2's
  gap-fill points and strictly increase; the pairing costs what minimap2's CIGAR costs at asm5's scores as costs;
  thread count changes nothing. Positions must stay below 2^25.
- **Tests.** `test_verify_pins_reference.mojo` `test_chain_pins_and_pinned_cost_equal_minimap2_2_31` (20 frozen
  minimap2 2.31 cases, `tests/data/pins_reference/minimap2_2.31.tsv`),
  `test_pins_strictly_increase_and_context_crop_is_a_shift`, `test_seed_positions_at_the_2_25_boundary`,
  `test_threads_1_4_8_give_the_same_pinned_results`; `test_seeds_chain.mojo`.
  Stage-by-stage parity with minimap2 itself: `experiments/validate/pins_parity.py` with `pins_dump.mojo` and
  `minimap2_pins.patch` (800 cases at 1d359d5: seeds, best chains and pins equal; CIGARs differ only at equal cost).
  `experiments/validate/minimap2_cigars.py` compares `ref -F`'s CIGARs with minimap2's on a region.
- **Known limitations.** No input in the parity runs makes an exact RMQ tie, so that tie rule is unchecked
  (`design/pins_reference.md`).

### 6. Pinned alignment

- **What.** Under `-S` (the default; `-N` aligns to the whole graph), `align_pinned` (`pinned.mojo`) takes the
  heaviest path's letters, pins the read to them (`compute_pin_anchors`: `pins_with_index`, then `unique_pins`, which
  keeps a pin only where the 19-mer centred on it is ACGT only, equal in both and unique in each), and anchors each
  pinned letter on its path node. `_align_window` aligns each stretch between anchors to the nodes a path between
  them can visit (`window_nodes`), in parallel across windows when `threads > 1`. Only the first window takes a
  right-anchored read's `SUFFIX` mode and only the last a left-anchored read's `PREFIX`. Where no pin survives, the
  one window is the whole graph. `prefetch_pin_anchors` pins reads still to come once the consensus path stops
  changing; `align_pinned_snapshot` serves `--batch`.
- **Invariant.** The reported score is at most the score of its own path rescored, which is at most the full
  unbanded DP. Thread count changes nothing.
- **Tests.** `test_verify_pins_reference.mojo` `test_align_pinned_against_the_full_dp_on_repeats`,
  `test_threads_1_4_8_give_the_same_pinned_results`, `test_nested_spread_finishes_and_matches`; `test_pinned.mojo`
  (no better than its path or the full DP), `test_parallel_scratch.mojo`.
- **Known limitations.**
  - Fixed in aa104c2: `-B` (`PoaOptions.band_max`) did not reach the pinned windows (each got `b + f·m` uncapped,
    so reads over 5,400 letters at the defaults ignored the cap under `-S`). The windows' reach is now the whole
    read's, `_reach(b, f, band_max, m)`; `test_pins_bugs.mojo` checks that `-B 8` computes fewer cells than `-B 64`.
  - Pinning loses to the full DP on 0–12% of reads in repeats, by up to about 20% of the score
    (`experiments/validate/pinned_dp_loss.mojo`; the unpinned banded kernel reaches the optimum on those reads).

### 7. Building the POA

- **What.** `poa` / `poa_with_scratch` (`poa.mojo`) checks its arguments first (since a2670f7: `PoaOptions.check`,
  one anchor per read, `BOTH`, `LEFT` or `RIGHT` only). Then:
  1. **Ends** (`anchored.ends_checked`, when some read is one-sided): each spanning read's first and last
     `END_LETTERS` (100) are checked against the other spanning reads, else against the reads anchored at that end;
     a read whose end disagrees is anchored at its other end only, or at neither (a stray that builds nothing and
     joins the MSA last, `_add_strays`).
  2. **Spanning reads** (`_add_spanning`) in `_ordered` order: the first becomes the graph; an identical read is a
     twin path (`_twin`), the rest are aligned (pinned in `GLOBAL`, `PREFIX` and `SUFFIX`; `LOCAL` and `EXTENSION`
     always to the whole graph) and fused. Under `strand` (`-s`), a read
     scoring under `match · min(its length, path 0's) / 3` is tried reverse-complemented, the better kept. With
     `batch_size > 1`, after `_BATCH_WARMUP` (4) reads, batches are aligned against one read-only snapshot
     (`_align_snapshot_batch`, one worker loop since 7e99e1e) and fused in order; a failed read's error is raised
     after its batch.
  3. **Other copies' reads** (`anchored.find_foreign`, with 3 or more spanning reads): a one-sided read far from the
     spanning reads' consensus casts no vote.
  4. **One-sided reads** (`_add_anchored`), longest first (`_longest_first`): left reads in `PREFIX`, right in
     `SUFFIX`, aligned only to the part of the graph between the anchors (`_between_into`); pinned, letters landing
     outside it are inserted (`_past_anchor`); unpinned, the topology is restricted (`compute_allowed`).
  5. **No spanning read**: each side is assembled alone (`_one_side`; the two sides in a 2-worker `spread`,
     `build_side`). The left consensus is the forward heaviest path with its start voted over `ANCHOR_SPREAD`
     (16) nodes (`graph.mojo`'s module function `_spread_vote`), the right one the backward heaviest path with its
     end voted the same way. `join.join_sides` places the right side over
     the left's end (pins on 19-mers unique in both, and karan end overlaps), each candidate aligned out from its
     meeting point; inside a tandem array (`repeat_period`) the candidates are the copy numbers
     (`_same_phase`, `_copy_join`), taken only when every other is clearly worse. The graph is rebuilt on the
     joined backbone. One side alone is cut where fewer than `-c` (5) reads reach (`read_reach`,
     `trim_consensus`).
- **Invariant.** Every read's path spells it along edges and its MSA row spells it; the consensus is a walk of
  the graph (except an unjoined right part, below); under `GUIDE_ORDER` the result is the same for any input order
  of the spanning reads; for any batch size the result is the same at any thread count; a join is at the true copy
  number or declined.
- **Tests** (`test_verify_poa.mojo`): `test_rows_spell_reads_and_the_consensus_is_a_walk_for_every_shape`,
  `test_guide_order_gives_one_consensus_for_any_input_order` (permutation oracle),
  `test_thread_count_never_changes_the_result`, `test_large_read_sets_agree_across_threads`,
  `test_strand_check_inside_batches`, `test_a_failing_read_raises_after_its_batch`,
  `test_ends_checked_follows_the_ends_that_agree`, `test_join_sides_recovers_the_truth_or_declines`,
  `test_join_sides_declines_inside_identical_tandem_copies`, `test_join_sides_never_joins_at_a_wrong_copy` (the
  truth the sides were cut from), `test_read_reach_*` and `test_trim_consensus_matches_brute_force` (brute force),
  `test_build_side_threads_agree_and_finish`. Also `test_poa.mojo`, `test_anchored_join.mojo`,
  `test_poa_bugs.mojo` (the argument checks) and `experiments/validate/anchored_grid.py` (simulated local
  assemblies against their truth).
- **Known limitations.**
  - With no spanning read, one-sided reads tied on length are taken in input order (`_longest_first` breaks ties by
    index), so the consensus can depend on input order, against `-p`'s help text. The stage review found one case
    in 60 rotated read sets (two 801-letter left reads swapped, at b335063). No test in the tree.
  - `repeat_period` returns the first period whose tolerance window (±max(1, p // 20)) holds the most recurrences,
    not the unit length: 2 for a unit of 3, 96 for 100 (`test_repeat_period_within_its_tolerance_and_zero_on_random`
    records it). `_same_phase` searches half a period around each shift, and no wrong join from it was seen.
  - When the two sides stay apart, the right part comes from the right side's own graph and need not be a walk of
    the final graph (`test_unjoined_left_part_is_a_walk_and_the_right_part_recorded`). The CLI's `-r 4` path is a
    path of the final graph, so it is unaffected.

### 8. Consensus

- **What.** `consensus` (`consensus.mojo`) checks `ConsensusOptions.check` and the anchors and strands (`_check`),
  drops `INSIDE` reads, runs `poa_with_scratch` and `polished`. `polished` returns two unjoined parts as they are;
  polishes one part against every non-foreign read, each as built; or, when every read spans, polishes the graph's
  heaviest path (`Graph.heaviest_path`, abPOA's heaviest bundle) against every read. Polishing runs only in
  `GLOBAL` mode. A read reverse-complemented by `-s` has its strand flipped for the homopolymer model.
  `consensus_batch` runs independent loci in parallel. `ConsensusScratch` (with `PoaScratch` and `PolishScratch`)
  keeps workspaces across calls.
- **Invariant.** Invalid input raises; `INSIDE` reads do not change the consensus; the heaviest bundle equals
  abPOA's.
- **Tests.** `test_verify_poa.mojo` `test_consensus_checks_its_input`,
  `test_consensus_drops_inside_reads_before_the_poa`;
  `test_verify_kernel_graph.mojo` `test_heaviest_paths_follow_the_brute_force_bundle` (brute force) and
  `test_heaviest_paths_agree_with_abpoas_consensus` (abPOA 1.5.7 on 24 MSAs); `test_kernel_graph_bugs.mojo`
  `test_heaviest_path_into_a_partial_order_ignores_old_scratch` (fixed in 24ec422); `test_parallel_scratch.mojo`
  (batch calls bit-exact with single calls).

### 9. Polishing

- **What.** `polish` / `polish_with_scratch` (`polish.mojo`) polish a consensus against `members`, each aligned by
  its anchor (`bands._align_one`: `BOTH` global, `LEFT` prefix, `RIGHT` suffix, `INSIDE` infix since 85f6bd7) with
  karan at unit costs (`_Paths.fill`, kept while the consensus is unchanged by `_Realigned`). Identical members are
  grouped and weighed once; outliers (cost over 0.3 of their span) take no part. Three stages:
  1. **Edit distance** (`polish.mojo`, `bands.mojo`): sites where reads disagree; the consensus cut into segments
     outside a repeat mask; per segment and read, banded forward and backward unit-cost matrices score every
     one-letter edit and whole-unit edits at the two shortest periods; the best gains, apart, applied at once; a
     round that does not lower the summed distance is undone. Then `_lengthen_ties` takes evenly split runs one
     longer at no cost.
  2. **Pair-HMM likelihood** (`likelihood.mojo`): rates estimated from the alignments, scaled forward and backward
     matrices per segment, a segment's single best gain above `MIN_GAIN` taken. A read whose backward probability
     underflows gives no vote in that segment (85f6bd7). Segments some read covers only in part are left to stage 1.
  3. **Homopolymer runs** (`run_lengths.mojo`, `homopolymer.mojo`, with a model): each run takes
     `HomopolymerModel.most_likely`'s length given the reads' lengths and strands.
  Segments are scored in parallel; the serial copies of these loops were folded into the workers (8a4eb9d), as
  karan's `spread` runs one worker on the caller's thread.
- **Invariant.** An edit's gain equals the true change in summed distance when the bands cover the matrices and is
  a lower bound otherwise; the summed distance never rises; a likelihood gain equals an unbanded forward algorithm's
  change; the homopolymer stage changes run lengths only; the result is the same at any thread count.
- **Tests** (`test_verify_polish.mojo`): `test_edit_gains_equal_the_true_distance_change` and
  `test_edit_gains_never_overstate` (karan's distance; a plain DP with free ends for one-sided reads),
  `test_edit_stage_never_raises_the_summed_distance`, `test_likelihood_gains_equal_the_forward_oracle` (within
  1e-9 nats) with `test_oracle_likelihood_is_a_distribution`, `test_one_likelihood_round_never_lowers_the_likelihood`,
  `test_runs_change_only_run_lengths`, `test_most_likely_matches_a_brute_force_over_the_csv`,
  `test_periods_mask_and_sites_match_brute_force`, `test_polish_is_the_same_at_every_thread_count`. Also
  `test_polish.mojo`, `test_bands_runs.mojo`, `test_homopolymer.mojo`, and `test_polish_bugs.mojo` for the fixes
  of 85f6bd7 and 7c9d5d1 (the model's numbers parsed correctly rounded, by `atof`).
- **Known limitations.**
  - The model's table is n by m with `MAX_RUN` 1000, so one csv line with n = m = 1000 allocates gigabytes before
    the file is refused (the header and `A,0,*,*,1000,1000,1,1,-1` through `HomopolymerModel.parse`; no test in the
    tree; 1.58 GB peak measured at b335063).
  - The likelihood stage never undoes a round, so a likelihood rise is not guaranteed over several rounds.
  - `polish` checks the lengths of `anchors` and `strands` and the member indices, not their values: an unknown
    anchor aligns `GLOBAL` and an unknown strand counts as unknown (`consensus` checks both).

### 10. Several consensus sequences

- **What.** `cluster_rows` (`clusters.mojo`) splits an MSA's rows by k-modes over its heterozygous columns; a cluster
  under `min_freq` joins its nearest. It raises on rows of unequal width (354b75d). `clustered_consensus`
  (`clustered.mojo`) splits the spanning reads' POA rows (`_first_split`; with none spanning, one side's reads,
  `MISSING` past each one's far end), makes each cluster's consensus as `consensus` does (`_made`), moves reads to the
  consensus they fit best for up to 4 rounds, merges clusters that differ only by run lengths, one short tandem unit or
  nothing, and places every read. `phased_consensus` (`phased.mojo`) makes each haplotype from its labelled reads, then
  again with the unlabelled reads on the haplotype whose letters they carry (`_sides`). `placement.mojo` holds
  `Clustered`, `Placement` and `_placed`: each read's CIGAR and cost to its cluster's consensus at `alignment_costs`
  (twice the scores, so an odd match converts exactly), or the cheapest cluster with its `margin`. `runs.mojo` holds the
  homopolymer runs two consensus sequences differ by. `clustered.mojo` re-exports nothing of `phased`.
- **Invariant.** Clusters partition the reads; each CIGAR spells its read against its consensus and costs the
  cheapest global alignment; on simulated diploid reads each consensus is its haplotype; thread count changes
  nothing.
- **Tests** (`test_verify_clusters_region.mojo`): `test_cluster_rows_partitions_random_msas`,
  `test_cluster_rows_recovers_planted_groups`, `test_cluster_rows_missing_letters_split_nothing`,
  `test_clustered_two_haplotypes_against_the_oracles` and `test_clustered_affine_and_linear_scoring` (an
  independent five-state Gotoh DP and the simulated haplotypes), `test_clustered_three_haplotypes_max_clusters_3`,
  `test_phased_against_the_oracles`. Also `test_clustered.mojo`, `test_order_clusters.mojo`, and
  `test_region_bugs.mojo` `test_f_cluster_rows_refuses_rows_of_another_width`.
- **Known limitations.** With `options.poa.strand` (Mojo only), the POA turns poorly scoring reads and the
  consensus sequences come out right, but `clustered_consensus` and `phased_consensus` align and place each read in
  its original orientation: a reverse-complemented read lands at a high cost, whatever its haplotype. No test in
  the tree; `design/clusters_region_surfaces.md` gives the input.

### 11. pgphase's region rules

- **What.** `region.mojo` holds the read choice pgphase's MSA regions need, over `RegionReads`. `phased_region` takes a
  phase set's reads labelled 1, then 2, topped up with unlabelled reads when a haplotype has fewer than 8, and calls
  `phased_consensus`. `clustered_region` takes the spanning reads and calls `clustered_consensus`. On a call with
  exactly two clusters (354b75d: `max_clusters` 3 keeps a third untouched), a thin cluster must be borne out by the
  unplaced reads over one end (`_thin_unheld`: their phase labels, `_labels_split`, else a binomial test,
  `_thin_stands`), and a call whose smaller cluster has fewer than 10 reads, outside a homopolymer region, is made again
  with `phased_consensus` (`_polish_thin`). Pick costs follow the scoring's gap model and the binomial tail is summed in
  log space (99fd5d9). Only haplotype labels 1 and 2 count, and the 50,000-letter length guard checks every spanning
  read (354b75d).
- **Invariant.** The reads taken are exactly those the rules name; every spanning read stays in `reads`; each
  consensus is its haplotype on simulated reads.
- **Tests.** `test_verify_clusters_region.mojo` `test_phased_region_takes_the_reads_its_rules_say`,
  `test_clustered_region_two_haplotypes`, `test_clustered_region_thin_polish_keeps_both_haplotypes`,
  `test_binomial_tail_is_exact_below_1000` (an lgamma sum), `test_pick_costs_are_the_scoring_when_convex`;
  `test_region_bugs.mojo` (`test_j_*`, `test_c_*`, `test_h_*`, `test_k_*`, `test_g_*`); `test_region.mojo`. The
  region cases (`tests/data/regions`, run by `tests/run.sh` through `tests/region_cases.mojo`) are real HG002 regions
  scored against GIAB Q100 by Aardvark (`tests/score_regions.py`); a case made worse fails the run.

### 12. The reference MSA

- **What.** `on_reference` (`reference.mojo`): identical sequences aligned once; `_pairings` aligns each distinct
  sequence to the reference, exactly with karan at asm5's scores as costs (mismatch 40, a gap of k letters
  min(78 + 7k, 162 + 3k), ties left), or with flanks given (`-F`) pinned (`pinned_pairing_with_index` over one
  shared `ReferenceIndex`), longest first over `-t` threads. `_fall_back` (exact mode only) aligns again at
  pgrealign's costs the sequences that replace stretches of the reference when most do. `_on_reference_columns`
  puts each letter in its reference letter's column and aligns the runs inserted at one slot to each other
  (recursively, on the longest), slots in parallel.
- **Invariant.** Rows spell their sequences and share a length; exact pairs cost karan's optimum at asm5's costs
  (fallback pairs at theirs); pinned pairs cost no less than the optimum; thread count changes nothing.
- **Tests** (`test_verify_pins_reference.mojo`): `test_karan_optimum_equals_a_two_piece_dp`,
  `test_on_reference_exact_pairs_cost_the_optimum`, `test_on_reference_fallback_pairs_cost_the_fallback_optimum`,
  `test_on_reference_pinned_pairs_cost_at_least_the_optimum`; `test_reference.mojo` (minimap2's left shift on
  chr20:60,425,968). Genotyping: `experiments/chr20` (pgrealign's realignment with plegma, HG002 called with vg).
- **Known limitations.** Pinned pairs can cost more than the optimum (5 of 55 test pairs, in tandem copy-number
  changes and near-identical copies, in the stage review's run), as minimap2's do.

### 13. Surfaces

- **CLI** (`cli/`): `options.mojo` (usage, parsing, every value checked, then `ConsensusOptions.check`), `records.mojo`
  (stage 1), `gfa.mojo` (`-r 3`, `-r 4`), `plegma_cli.mojo` (each command and output). `plegma poa -r 0` writes
  `polished`'s consensus; `-d N` runs `cluster_rows` on the MSA rows and polishes each cluster's heaviest path (not
  `clustered_consensus`); `-a 1` takes each column's most frequent letter; `-d` and `-a` refuse reads anchored at one
  end. `plegma ref` runs `on_reference` and builds the graph from its MSA. `-l` aligns each listed file on its own,
  files in parallel. An error is one `plegma: ...` line on stderr and exit status 1.
- **C API** (`capi/plegma_capi.mojo`, `plegma.h`, `plegma.hpp`, `build/libplegma.so` and `libplegma.a`): consensus,
  clustered and phased calls and their batches over `plegma_options`, a model loaded once and shared; nothing
  raises across the boundary (an error comes back in the result). `plegma_options` is read up to its `size`, fields
  past it at their defaults. Since 81f8283 `plegma.h` maps `plegma_options_init` onto
  `plegma_options_init_sized(o, sizeof(plegma_options))`, and the bare symbol, which only older binaries call,
  fills 64 bytes. Since a657788 `band_f`, `two_lengths_db` and `min_freq`, carried as floats, reach the library as
  the shortest decimal that rounds to the float.
- **Python** (`python/plegma.py`): ctypes over the C API, the same struct.
- **Invariant.** The CLI (`-r 0`), the C API and Python give the same consensus and agree on each option field.
- **Tests.** `python/test_surfaces.py` (in `pixi run test-python`): `ClusteredInvariants` (placements through the C
  API and Python), `SurfacesAgree` (CLI, C API and Python agree; each flag marshalled; `-t` and `--batch` bit-exact;
  `-d` a partition), `CApiEdges` (`init_sized` at every size, a short struct, batch edge cases, bad arguments),
  `OptionsInit` and `FloatOptions` (the two fixes). Also `python/test_plegma.py`, `capi/test_capi.cpp`
  (`test-capi`, `test-static`) and `experiments/validate/fuzz.py` (`pixi run fuzz`).
- **Known limitations.** The CLI keeps IUPAC letters the C API makes N (stage 1). The CLI has no phased mode, and
  `-d` is not `clustered_consensus`.

### 14. Tracing and threads

- **Tracing.** `PLEGMA_TRACE` (comma-separated topics, or `all`) writes the decisions behind a result on stderr, one
  whole line each (`plegma[topic] ...`, `trace.mojo`): `poa`, `pins`, `polish`, `clustered`, `phased`, `reference`. The
  variable is read each time a `Trace()` is made: once per call of the traced functions (13 places), so three times per
  pinned read (`align_pinned`, `pins_with_index`, `_pins_from_chain`), once when its pins were prefetched. Messages are
  t-strings formatted only when their topic is on (7e99e1e); off, a trace point is one branch.
  `test_verify_kernel_graph.mojo` `test_trace_topics_from_the_environment` checks the topic parsing.

  ```sh
  PLEGMA_TRACE=poa,polish plegma poa -N reads.fa > /dev/null
  ```

- **Threads.** Every parallel stage uses karan's `spread` (`std.algorithm.parallelize`), which runs on the caller's
  thread, starting none, for one worker or one item, and keeps subnormal floats on every worker so results do not
  depend on where they ran. So a loop needs no serial copy beside its parallel one: 8a4eb9d folded the polishing
  loops' and `align_pinned`'s copies into their workers (`_align_window`), and 7e99e1e made the snapshot batch one
  worker loop that keeps a failed read's error and raises it. Elsewhere (`ends_checked`, `find_foreign`,
  `build_side`, `_placed`, the clustered and phased loops, the pinned windows, `_pairings`, `_fall_back`, the batch
  calls, `plegma -l`) an item whose worker raised is computed again on the caller's thread; the results are the
  same. Results are bit-exact across thread counts for any batch size (stages 6, 7, 9, 10 and 12 test this).
  Nested spreads (`build_side` running `align_pinned`'s spread inside a 2-worker spread; `on_reference` within
  workers) finish and match the serial results (`test_nested_spread_finishes_and_matches`); that is evidence
  against a deadlock, not proof.

## Verification

- **The gate** (`experiments/validate/gate.sh BASE OUT`), for a change meant to keep every output. It copies the
  working tree, builds the CLI, the C API and `region_cases`, writes `experiments/validate/golden.py`'s outputs
  (every command and library call over fixed random inputs, the POA at 1 and 4 threads and batches of 1 and 4, the
  library calls on 1 thread and 4, without a homopolymer model and with the HiFi one,
  `tests/data/regions/hifi_homopolymer_model.csv.gz`) and runs every captured HG002 region of chr21, chr20, chr18,
  chr19, chr12 and chr6 (345,451 regions, with the same model). Both are compared
  byte for byte with BASE, made before the change. `docs/refactor.md` holds the gate's rules and base.
- **The test suites.**
  - `pixi run test` (`tests/run.sh`): every `tests/test_*.mojo` built and run in parallel, then the region cases
    scored against GIAB Q100 by Aardvark (fails on any case made worse).
  - The oracle files `tests/test_verify_*.mojo`: each stage against an independent check (a plain DP from the
    definitions, brute force, karan, abPOA 1.5.7, minimap2 2.31, a Gotoh DP, an unbanded forward algorithm, the
    simulated truth).
  - The regression files `tests/test_*_bugs.mojo` (kernel and graph, POA, polishing, region): one test per bug the
    stage review found, each failing before its fix.
  - `pixi run test-all`: those, the C API (shared and static), Python (`python/test_plegma.py`,
    `python/test_surfaces.py`) and 300 fuzz cases (`experiments/validate/fuzz.py`).
- **Mutation checks.** b335063 records that every test in `test_verify_poa.mojo` and `test_verify_polish.mojo` was seen
  to fail under a deliberate mutation of the code it checks. `design/pins_reference.md` lists the one-line mutations of
  the pins stage, which tests caught each, and why the four that pass do. No script for them is kept, and they were not
  re-run since. The `test_*_bugs.mojo` tests play the same part for the fixes: each failed before its fix.
- **Accuracy and genotyping.** `experiments/msa/accuracy.py` (simulated and real VNTR read sets against abPOA, SPOA
  and others); `experiments/validate/anchored_grid.py` (simulated local assemblies); `experiments/chr20`
  (`plegma_arm.sh`, `evaluate.py`, `qc_loop.py`: pgrealign's realignment with plegma on chr20 of the HPRC graph,
  HG002 called with vg).

## Known limitations, all stages

Confirmed and not fixed. Each stage's file gives the detail.

| Limitation | Stage | Test or reproducer |
|---|---|---|
| `_minimizer_keys` gives no keys for 19–28-letter reads (guide order) | 2 | none; b |
| No spanning read: one-sided reads tied on length make the consensus depend on input order | 7 | none; c |
| `repeat_period` returns a period within its tolerance window, not the unit length | 7 | d |
| `from_msa(rows).msa()` moves columns no row orders (`plegma poa -i`) | 3 | none; e |
| The CLI keeps IUPAC letters (R, U, ...) where the C API makes them N | 1, 13 | none; f |
| With `options.poa.strand`, clustered and phased place reversed reads in their original orientation | 10 | none; g |
| One homopolymer-model line with n = m = 1000 allocates gigabytes | 9 | none; h |
| N scores as a mismatch where abPOA scores 0 | 4 | `test_n_matches_nothing` |
| `EXTENSION`'s docstring says "as far as it pays"; it matches abPOA `-m 2`, which can score below 0 | 4 | i |
| Pinning loses to the full DP on 0–12% of reads in repeats | 6 | j |

- b. Any 28-letter ACGT read at k 19, w 10 (`design/kernel_graph.md`).
- c. Two left reads of equal length swapped in the input, no spanning read, `-P 0,0` (`design/poa.md`).
- d. `test_verify_poa.mojo` `test_repeat_period_within_its_tolerance_and_zero_on_random` records it.
- e. `from_msa(["AC-G", "AC-G"]).msa()` gives `A-CG`; `test_from_msa_then_msa_keeps_every_column` checks only that
  columns and rows are kept.
- f. Error-free reads with U or R at one place through `plegma poa -r 0` and `plegma_consensus`.
- g. Two haplotypes' reads, some reverse-complemented, `options.poa.strand = True`
  (`design/clusters_region_surfaces.md`).
- h. The csv header and `A,0,*,*,1000,1000,1,1,-1` through `HomopolymerModel.parse` (`design/polish.md`).
- i. `test_verify_kernel_graph.mojo` `test_extension_takes_abpoas_best_cell_not_the_empty_extension` (TTTT on AAAA
  scores -4, as abPOA does).
- j. `test_verify_pins_reference.mojo` `test_align_pinned_against_the_full_dp_on_repeats` (the bound) and
  `experiments/validate/pinned_dp_loss.mojo` (the loss, measured at 7e99e1e).
