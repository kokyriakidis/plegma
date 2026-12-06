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

The code as described is `main` at 0752dbc (2026-12-06). Numbers the stage reviews measured and that were not
re-run since are marked with the commit they were measured at.

Since 88a8c4a (2026-12-05) the long functions were split along their phases, three speed fixes went in, a second
review's fixes went in (nine commits, each with its regression test), and block coverage was measured and raised
(`docs/refactor.md`, "Second round"). None of this moved a golden output or any of the 352,922 captured HG002
cases: the gate was run for each commit that touches the library, except six restructuring commits made elsewhere
(7582f6e to b030b42), which were gated together at b030b42.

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
| 2 | Guide order | `plegma/order.mojo`, `poa_types._ordered` |
| 3 | Graph and topology | `plegma/graph.mojo`, `plegma/topology.mojo`, `plegma/cigar.mojo` |
| 4 | Alignment kernel | `plegma/kernel.mojo`, `plegma/kernel_simd.mojo` |
| 5 | Seeds, chains, pins | `plegma/seeds.mojo`, `plegma/chain.mojo`, `plegma/pins.mojo` |
| 6 | Pinned alignment | `plegma/pinned.mojo` |
| 7 | Building the POA | `plegma/poa.mojo` (with `poa_types`, `poa_batch`, `poa_sides`), `anchored.mojo`, `join.mojo` |
| 8 | Consensus | `plegma/consensus.mojo`, `Graph.heaviest_path*` |
| 9 | Polishing | `plegma/polish.mojo`, `bands.mojo`, `likelihood.mojo`, `run_lengths.mojo`, `homopolymer.mojo` |
| 10 | Several consensus sequences | `clusters.mojo`, `clustered.mojo`, `phased.mojo`, `placement.mojo`, `runs.mojo` |
| 11 | pgphase's region rules | `plegma/region.mojo` |
| 12 | The reference MSA | `plegma/reference.mojo` (with stage 5) |
| 13 | Surfaces | `cli/`, `capi/`, `python/plegma.py` |
| 14 | Tracing and threads | `plegma/trace.mojo`, karan's `spread` |

### 1. Input and alphabet

- **What.** The CLI reads one FASTA or FASTQ file, gzip or not, once (`cli/records.mojo` `Records`, over sporos). It
  upper-cases every letter (`upper`). For `plegma poa` any letter other than A, C, G and T then becomes N (`acgt_or_n`,
  since 811e90b), as the C API reads it; `plegma ref` keeps its letters (a reference's IUPAC codes). Each header's words
  after the name may set `anchor=both|left|right` and `strand=0|1` (`_headers`; a FASTA header is a line that starts
  with `>`, as sporos reads it, since 47efdf3). With `-l` the input lists files, each aligned on its
  own. The C API (`_reads`, `_letter`) keeps A, C, G and T in either case and makes any other byte N. In the library,
  `alphabet.encode_base` (and its 32-wide `encode_into`) and `base_code` map A, C, G and T in either case to 0–3 and
  every other byte to 4 (`N_CODE`). Since 24ec422 U is another letter there too, not T, and since a6a25f2
  `reverse_complement` leaves U as it is.
- **Invariant.** Every map matches its table for all 256 bytes, and `encode_into` matches `encode_base` at every
  length around its vector width.
- **Tests.** `test_verify_kernel_graph.mojo` `test_alphabet_codes_every_byte` (the docstrings' tables);
  `test_alphabet.mojo`; `test_kernel_graph_bugs.mojo` `test_a_letter_the_kernel_matches_lands_on_its_node` (the
  kernel and `fuse_nodes` agree on U); `python/test_surfaces.py` `Letters.test_non_acgt_letters_read_alike`
  (`plegma poa -r 0` and the C API give one consensus on reads with U or R; fixed in 811e90b).
- **Fixed.**
  - a6a25f2: `reverse_complement` turned U into A (met only under `-s`). `test_alphabet.mojo`
    `test_reverse_complement_keeps_u_unconverted`.
  - 47efdf3: a `>` after a space was counted as a FASTA header, and later reads took the tags of the header before
    their own. `python/test_cover_surfaces.py` `CliRuns.test_a_header_starts_its_line`.
- **Known limitations.** N scores as a mismatch against everything (stage 4).

### 2. Guide order

- **What.** `guide_order(seqs, k=19, w=10)` checks k (1..31) and w (1 or more) first, then keys each sequence by the
  2-bit forward k-mers at its sporos minimizer positions (`_minimizer_keys`, a sorted multiset) and scores pairs by
  multiset Jaccard. The most similar pair goes
  first, then the sequence most similar in sum to those placed. Ties, and the order within the first pair, go by the
  sequences (longer first, then letter order), so the order does not depend on input order. The reads are ranked
  once by content (`_ranks`) and a tie compares two ranks (b643c85). `poa_types._ordered` applies
  `GUIDE_ORDER` (`-p`, the default), `LONGEST_FIRST` (`-L`, ties by letter order since 876ff1c) or `INPUT_ORDER` (`-n`)
  to the spanning reads.
- **Invariant.** A permutation, the same for any input order of the same sequences, and an identical pair first.
- **Tests.** `test_verify_kernel_graph.mojo` `test_guide_order_is_a_permutation_independent_of_input_order`
  (permutation oracle); `test_order_clusters.mojo` (parallel against serial); `test_kernel_graph_bugs.mojo`
  `test_guide_order_refuses_k_past_31` (fixed in 24ec422: k = 32 shifted a UInt64 by 64); `test_order_clusters.mojo`
  `test_ranks_are_the_content_order` (`_ranks` against `_before`).
- **Fixed.**
  - Since 779706f `_minimizer_keys` gives keys from k + w − 1 letters (one full window); before, reads of
    19–28 letters had similarity 0 to everything and an identical pair of them was not placed first.
    `test_kernel_graph_bugs.mojo` `test_one_full_window_has_a_minimizer`,
    `test_guide_order_puts_identical_short_reads_first`.
  - 6e5f261: with one or two reads `guide_order` returned before k and w were checked. `test_order_clusters.mojo`
    `test_guide_order_validates_k_and_w_on_small_inputs`.
- **Efficiency.** Before b643c85 every tie compared two reads letter by letter, and reads of one locus share long
  beginnings. With the two polishing fixes of stage 9 this took 7.8% of the instructions off pgphase's regions
  (b643c85's measurement on chr21); the order is the same (gate).

### 3. Graph and topology

- **What.** `Graph` (`graph.mojo`) is flat arrays: per node a letter and a column, per edge a weight (the path steps
  over it), in- and out-edge lists in creation order, and each sequence's path. `add` appends a sequence as new nodes;
  `fuse_nodes` puts letter j on `aligned[j]` when the bytes are equal, else on the node with that byte in its column
  (made if needed), and an inserted letter on a new column; `add_twin_path` repeats an identical read's path. `from_msa`
  makes one column per MSA column and a node per distinct letter in it; `msa` writes each path over `column_order`
  (Kahn's order of the columns; of the ready ones, the one made first, by a min-heap, since 081dae3). `Topology`
  (`topology.mojo`) holds a Kahn order (first in first out), each node's rank and `remaining` (the length of its
  heaviest out-edge path); `compute_allowed` restricts it to a node subset, and `compute`, `compute_allowed` and
  `recompute_remaining` work in place on reused buffers (`node_order_into`). `cigar.mojo` holds `cigar_runs` and the
  zero-allocation walkers `pairing_from_cigar`, `query_at` and `haplotype_at`, which take karan's CIGARs alone (=, X, M,
  I, D with lengths; stated in 24ec422).
- **Invariant.** After every fuse: nodes and columns acyclic, each path spells its sequence along edges, edge
  weights equal path steps, at most one node per letter in a column, every MSA row spells its sequence. `order` is
  a permutation with every edge forward and `rank` its inverse.
- **Tests** (`test_verify_kernel_graph.mojo`): `test_fused_graph_keeps_its_invariants` (from the paths alone),
  `test_topology_against_brute_force`, `test_from_msa_then_msa_keeps_every_column`,
  `test_cigar_walkers_against_the_columns` (SAM's column rules) and `test_cigar_walkers_agree_with_karans_rows`
  (karan). Also `test_graph.mojo`, `test_topology_simd.mojo`, `test_cigar.mojo`, and `test_cover_poa_polish.mojo`
  (`test_a_cycle_of_nodes_is_refused`, `test_columns_in_a_cycle_are_refused`, `test_from_msa_leaves_a_row_out`,
  `test_a_walk_from_the_end_skips_a_member_without_letters`: the rows themselves and the members' own paths as
  oracles).
- **Fixed.** Before 081dae3, `from_msa(rows).msa()` moved columns no row orders (`AC-G`/`AC-G` came back as
  `A-CG`/`A-CG`), so `plegma poa -i` could reorder its input MSA's columns. It round-trips now:
  `test_kernel_graph_bugs.mojo` `test_from_msa_then_msa_keeps_an_all_gap_column_in_place`,
  `test_from_msa_then_msa_keeps_unlinked_columns_in_place`.

### 4. The alignment kernel

- **What.** `Workspace.align` (`align_to_graph` over the whole graph, `align_between` between two nodes, `SOURCE`
  and `SINK` for the ends) runs abPOA's DP over the nodes in topological order. `Scoring` holds abPOA's scores
  (maximised): convex (two-piece) gaps when both opens are positive, affine when `open2` is 0, linear when `open1`
  is 0. Modes: `GLOBAL`, `LOCAL`, `EXTENSION` (abPOA's `-m 0/1/2`), and `PREFIX` and `SUFFIX` for reads fixed at
  the start or the end of a local assembly (letters past a sink, or before a source, free). A `PREFIX` read may also
  end before any node, every letter inserted, or with every letter free where the left end reaches the right one
  directly (7ae6684). Each row holds H and the
  two deletion states over its band; insertions are a prefix maximum across SIMD lanes (`kernel_simd.mojo`). Nodes
  with one predecessor take a fused path (`_single_pred_row`); others take each predecessor in turn, heaviest edge
  first (`_merge`). Since f6550ef and 65c98b3 `Workspace._align` (612 lines before) is the row loop over named parts:
  `_reset`, `_link_rows`, `_init_start_row`, `_band`, `_claim`, `_RowScan` (a row's cells, shared by both arms), `_End`
  (the best end), `_keep_choices`, `_release`, `_traceback`. Rows use
  16-bit lanes when every score fits (`_fits_16_bits`) or, rebased per row (`base_of`), when the band is narrow
  enough (`_rebased_fits`, `REBASED_SPAN`); else 32 bits. Memory follows the band: a row goes back to the pool
  after its last successor, and the traceback keeps one byte per cell (three more at nodes with several
  predecessors). The adaptive band (`GLOBAL`, `PREFIX`, `SUFFIX` when `band_b >= 0`) reaches `b + f·m` letters, at
  most `band_max` (`Workspace.align`; the pinned windows too since aa104c2), either side of the predecessors' best
  cells and of the diagonal the heaviest remaining path leaves. A band that misses the end, or a one-sided read
  scoring under a third of `match·m`, is retried in a band of `2b + 10` and `2f`, uncapped. Ties: diagonal first, then
  KSW2's gap order, then the heavier (then earlier) edge.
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
- **Fixed.** 7ae6684: in `PREFIX` the start row was no end unless there were no nodes, so an empty read was charged
  one node's deletion and a read between two nodes joined by an edge scored below 0. The scalar oracle
  (`_oracle_between` in `test_verify_kernel_graph.mojo`) had the same gap and was given the same rule in that commit;
  `test_kernel_graph_bugs.mojo` `test_prefix_empty_query_and_direct_edge` states the rule on its own. No golden
  output or captured case moved.
- **Known limitations.**
  - N matches nothing, not even N, and scores as a mismatch; abPOA scores N 0 against anything, so scores differ on
    reads with N (`test_n_matches_nothing` records it).
  - `EXTENSION`'s docstring says "as far as it pays", but the mode takes abPOA `-m 2`'s best cell and never offers
    the empty extension, so its score can be below 0 (`test_extension_takes_abpoas_best_cell_not_the_empty_extension`).

### 5. Seeds, chains and pins

- **What.** A port of minimap2 2.31 at `-x asm5 -z200000,10000 -r2k`, as dipcall runs it. `seeds.sketch` is
  `mm_sketch` (w = k = 19); `ReferenceIndex` holds each hash's occurrences (one flat array with offsets per hash
  since 481a791) and `max_occ`, built once and read-only
  after (shared across `on_reference`'s threads, cached per consensus path in `WindowScratch`); `collect_anchors`
  applies minimap2's seed filters and makes forward anchors under one sorted `UInt64` key. `chain.rmq_chains` is
  `mg_lchain_rmq` plus backtrack, with minimap2's Float32 gap penalty (read by the inner loop, `_walk`, from a table
  of 1,000 entries built at compile time), an outer segment tree and the inner window in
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
  `test_threads_1_4_8_give_the_same_pinned_results`; `test_seeds_chain.mojo`. `test_cover_pins_reference.mojo`
  `test_seeds_chain_and_pins_equal_minimap2_on_first_window_ties_and_frequent_minimizers` (17 more frozen minimap2
  2.31 cases, `tests/data/pins_reference/cover_minimap2_2.31.tsv`, written by
  `experiments/validate/cover_pins_cases.py`: minimizers tied in a first window, and reference minimizers past the
  500 and 4,095 occurrence caps) and its tests of `sketch`, `_Present` and the backtrack.
  Stage-by-stage parity with minimap2 itself: `experiments/validate/pins_parity.py` with `pins_dump.mojo` and
  `minimap2_pins.patch` (800 cases at 1d359d5: seeds, best chains and pins equal; CIGARs differ only at equal cost;
  not repeated since 481a791 restructured these modules, whose outputs the gate found identical).
  `experiments/validate/minimap2_cigars.py` compares `ref -F`'s CIGARs with minimap2's on a region.
- **Known limitations.** No input in the parity runs makes an exact RMQ tie, so that tie rule is unchecked
  (`design/pins_reference.md`).

### 6. Pinned alignment

- **What.** Under `-S` (the default; `-N` aligns to the whole graph), `align_pinned` (`pinned.mojo`) takes the
  heaviest path's letters, pins the read to them (`_resolve_anchors`: the prefetched anchors, else
  `compute_pin_anchors`: `pins_with_index`, then `unique_pins`, which
  keeps a pin only where the 19-mer centred on it is ACGT only, equal in both and unique in each), and anchors each
  pinned letter on its path node. `_align_window` aligns each stretch between anchors to the nodes a path between
  them can visit (`window_nodes`), in parallel across windows when `threads > 1` (`_align_windows_parallel`; a
  window whose worker raised is aligned by the one serial loop, 1e2c4ac). Only the first window takes a
  right-anchored read's `SUFFIX` mode and only the last a left-anchored read's `PREFIX`. Where no pin survives, the
  one window is the whole graph. `prefetch_pin_anchors` pins reads still to come once the consensus path stops
  changing; `align_pinned_snapshot` serves `--batch`.
- **Invariant.** The reported score is at most the score of its own path rescored, which is at most the full
  unbanded DP. Thread count changes nothing.
- **Tests.** `test_verify_pins_reference.mojo` `test_align_pinned_against_the_full_dp_on_repeats`,
  `test_threads_1_4_8_give_the_same_pinned_results`, `test_nested_spread_finishes_and_matches`; `test_pinned.mojo`
  (no better than its path or the full DP), `test_parallel_scratch.mojo`; `test_cover_pins_reference.mojo`
  `test_pins_on_adjacent_letters_score_the_gap_between_them_once`, `test_window_nodes_are_those_between_the_two_ends`,
  `test_prefetch_pin_anchors_computes_what_align_pinned_would_or_nothing`,
  `test_align_pinned_past_the_pins_reach_is_the_whole_dp`.
- **Fixed.** Before aa104c2, `-B` (`PoaOptions.band_max`) did not reach the pinned windows (each got `b + f·m`
  uncapped, so reads over 5,400 letters at the defaults ignored the cap under `-S`). The windows' reach is now the
  whole read's, `_reach(b, f, band_max, m)`: `test_pins_bugs.mojo` `test_band_max_reaches_the_pinned_windows`
  (`-B 8` computes fewer cells than `-B 64`).
- **Known limitations.**
  - Pinning loses to the full DP on 0–12% of reads in repeats, by up to about 20% of the score
    (`experiments/validate/pinned_dp_loss.mojo`; the unpinned banded kernel reaches the optimum on those reads).
  - On reads the size of shasta2's local assemblies, pinning costs time for the same result: over `timing.sh`'s
    2,094 local assemblies the pinned default runs 91.83 G instructions against 48.78 G with `-N` (at b030b42), for
    byte-identical consensus sequences. A third of the pinned run's samples are in chaining (`rmq_chains`, `_walk`;
    perf, at 956d444's library). Not changed: chaining less, or not pinning short reads, would change outputs.

### 7. Building the POA

- **What.** `poa` / `poa_with_scratch` (`poa.mojo`) checks its arguments first (since a2670f7: `PoaOptions.check`,
  one anchor per read, `BOTH`, `LEFT` or `RIGHT` only; since 40ccaec a starting MSA whose rows hold no letter is
  refused). After the ends are checked it runs one of two assemblies (1e2c4ac): `_with_spanning` (`poa.mojo`; steps
  2–4) when a read spans or there is a starting MSA, else `_without_spanning` (`poa_sides.mojo`; step 5). The types
  and the order helpers are in `poa_types.mojo`, the read-adding loops and the snapshot batch in `poa_batch.mojo`
  (9295c99). Then:
  1. **Ends** (`anchored.ends_checked`, when some read is one-sided): each spanning read's first and last
     `END_LETTERS` (100) are checked against the other spanning reads, else against the reads anchored at that end;
     a read whose end disagrees is anchored at its other end only, or at neither (a stray that builds nothing and
     joins the MSA last, `_add_strays`).
  2. **Spanning reads** (`poa_batch._add_spanning`) in `_ordered` order: the first becomes the graph; an identical
     read is a twin path (`_twin`), the rest are aligned (pinned in `GLOBAL`, `PREFIX` and `SUFFIX`; `LOCAL` and
     `EXTENSION` always to the whole graph) and fused. Under `strand` (`-s`), a read
     scoring under `match · min(its length, path 0's) / 3` is tried reverse-complemented, the better kept. With
     `batch_size > 1`, after `_BATCH_WARMUP` (4) reads, batches are aligned against one read-only snapshot
     (`_align_snapshot_batch`, one worker loop since 7e99e1e) and fused in order; a failed read's error is raised
     after its batch.
  3. **Other copies' reads** (`anchored.find_foreign`, with 3 or more spanning reads): a one-sided read far from the
     spanning reads' consensus casts no vote.
  4. **One-sided reads** (`_add_anchored`), longest first, ties by letter order (`_longest_first`, which uses
     `order._before` since 876ff1c): left reads in `PREFIX`, right in
     `SUFFIX`, aligned only to the part of the graph between the anchors (`_between_into`); pinned, letters landing
     outside it are inserted (`_past_anchor`); unpinned, the topology is restricted (`compute_allowed`).
  5. **No spanning read**: each side is assembled alone (`_one_side`, its consensus by `_side_consensus`; the two
     sides in a 2-worker `spread`, `_two_sides`' `build_side`). The left consensus is the forward heaviest path with
     its start voted over `ANCHOR_SPREAD`
     (16) nodes (`graph.mojo`'s module function `_spread_vote`), the right one the backward heaviest path with its
     end voted the same way. `join.join_sides` places the right side over
     the left's end (pins on 19-mers unique in both, `_pin_candidates`, and karan end overlaps,
     `_end_overlap_candidates`), each candidate aligned out from its
     meeting point; inside a tandem array (`repeat_period`) the candidates are the copy numbers
     (`_tandem_candidates`, `_copy_join`), taken only when every other is clearly worse; elsewhere a join another
     placement rivals is declined (`_pick_unambiguous`). The graph is rebuilt on the
     joined backbone. One side alone is cut where fewer than `-c` (5) reads reach (`read_reach`,
     `trim_consensus`).
- **Invariant.** Every read's path spells it along edges and its MSA row spells it; the consensus is a walk of
  the graph (except an unjoined right part, below); the result is the same for any input order of the spanning reads
  under `GUIDE_ORDER`, and of the one-sided reads in any mode (876ff1c); for any batch size the result is the same at
  any thread count; a join is at the true copy number or declined.
- **Tests** (`test_verify_poa.mojo`): `test_rows_spell_reads_and_the_consensus_is_a_walk_for_every_shape`,
  `test_guide_order_gives_one_consensus_for_any_input_order` (permutation oracle),
  `test_thread_count_never_changes_the_result`, `test_large_read_sets_agree_across_threads`,
  `test_strand_check_inside_batches`, `test_a_failing_read_raises_after_its_batch`,
  `test_ends_checked_follows_the_ends_that_agree`, `test_join_sides_recovers_the_truth_or_declines`,
  `test_join_sides_declines_inside_identical_tandem_copies`, `test_join_sides_never_joins_at_a_wrong_copy` (the truth
  the sides were cut from), `test_read_reach_*` and `test_trim_consensus_matches_brute_force` (brute force),
  `test_build_side_threads_agree_and_finish`. Also `test_poa.mojo`, `test_anchored_join.mojo`, `test_poa_bugs.mojo` (the
  argument checks, the tie order, `repeat_period`'s unit, the starting MSA without letters),
  `test_cover_poa_polish.mojo` (`test_poa_options_name_the_value_they_refuse`,
  `test_tracing_changes_nothing_poa_makes`, `test_a_right_side_that_cannot_be_aligned_raises_from_its_worker`,
  `test_a_starting_row_of_gaps_changes_nothing`), `test_cover_pins_reference.mojo`
  (`test_join_sides_between_two_placements_and_past_a_refused_one`,
  `test_reads_the_aligner_refuses_raise_from_the_end_checks_and_the_foreign_search`) and
  `experiments/validate/anchored_grid.py` (simulated local assemblies against their truth).
- **Fixed.**
  - 876ff1c: with no spanning read, one-sided reads tied on length were taken in input order, so the consensus
    could depend on input order, against `-p`'s help text. Ties now go by letter order:
    `test_poa_bugs.mojo` `test_one_sided_reads_give_one_consensus_in_any_input_order`.
  - a0bae53: `repeat_period` returned the first period whose tolerance window (±max(1, p // 20)) won, not the unit
    (2 for a unit of 3, 96 for 100). It now returns the distance inside that window where most k-mers recur:
    `test_poa_bugs.mojo` `test_repeat_period_is_the_unit_length`.
  - 40ccaec: a starting MSA whose rows hold no letter (`-i` with rows of gaps alone) gave an empty consensus. It
    raises: `test_poa_bugs.mojo` `test_a_starting_msa_without_a_letter_is_refused`.
- **Known limitations.**
  - When the two sides stay apart, the right part comes from the right side's own graph and need not be a walk of
    the final graph (`test_unjoined_left_part_is_a_walk_and_the_right_part_recorded`). The CLI's `-r 4` path is a
    path of the final graph, so it is unaffected.

### 8. Consensus

- **What.** `consensus` (`consensus.mojo`) checks `ConsensusOptions.check` and the anchors and strands (`_check`),
  drops `INSIDE` reads, runs `poa_with_scratch` and `polished`. `polished` returns two unjoined parts as they are;
  polishes one part against every non-foreign read, each as built; or, when every read spans, polishes the graph's
  heaviest path (`Graph.heaviest_path`, abPOA's heaviest bundle) against every read. Polishing runs only in
  `GLOBAL` mode. A read reverse-complemented by `-s` has its strand flipped for the homopolymer model.
  `consensus_batch` runs independent loci in parallel (`_run_locus`). `ConsensusScratch` (with `PoaScratch` and
  `PolishScratch`) keeps workspaces across calls.
- **Invariant.** Invalid input raises; `INSIDE` reads do not change the consensus; the heaviest bundle equals
  abPOA's.
- **Tests.** `test_verify_poa.mojo` `test_consensus_checks_its_input`,
  `test_consensus_drops_inside_reads_before_the_poa`;
  `test_verify_kernel_graph.mojo` `test_heaviest_paths_follow_the_brute_force_bundle` (brute force) and
  `test_heaviest_paths_agree_with_abpoas_consensus` (abPOA 1.5.7 on 24 MSAs); `test_kernel_graph_bugs.mojo`
  `test_heaviest_path_into_a_partial_order_ignores_old_scratch` (fixed in 24ec422); `test_parallel_scratch.mojo`
  (batch calls bit-exact with single calls); `test_cover_poa_polish.mojo`
  `test_consensus_keeps_each_reads_strand_through_inside_reads_and_turned_reads`,
  `test_consensus_batch_checks_its_lists_and_raises_a_locus_error`.

### 9. Polishing

- **What.** `polish` / `polish_with_scratch` (`polish.mojo`) polish a consensus against `members`, each aligned by
  its anchor (`bands._align_one`: `BOTH` global, `LEFT` prefix, `RIGHT` suffix, `INSIDE` infix since 85f6bd7) with
  karan at unit costs (`_Paths.fill`: `_align_missing`, then `_unpack`; kept while the consensus is unchanged by
  `_Realigned`). Identical members are grouped and weighed once (`run_lengths._groups`); outliers (cost over 0.3 of
  their span) take no part (`_without_outliers`). `polish_with_scratch` (450 lines before 5b6f23b) is now `_check`,
  the grouping, the outliers, then three stages:
  1. **Edit distance** (`_edit_rounds` in `polish.mojo`, with `bands.mojo`): sites where reads disagree; the
     consensus cut into segments outside a repeat mask; the active segments (`_active_segments`); per segment and
     read, banded forward and backward unit-cost matrices score every one-letter edit and whole-unit edits at the
     two shortest periods (`_edits_by_task` or `_edits_by_segment`); the best gains, apart, applied at once
     (`_SegmentEdits`, `_applied`); a round that does not lower the summed distance is undone. Then `_lengthen_ties`
     takes evenly split runs one longer at no cost.
  2. **Pair-HMM likelihood** (`_likely` in `likelihood.mojo`, 468 lines before f897e9a): rates estimated from the
     alignments, scaled forward and backward matrices per segment (`_likely_edits_by_task` or
     `_likely_edits_by_segment`), a segment's single best gain above `MIN_GAIN` taken. A read whose backward
     probability underflows gives no vote in that segment (85f6bd7). Segments some read covers only in part are left
     to stage 1.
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
  of 85f6bd7, 7c9d5d1 (the model's numbers correctly rounded) and 88a8c4a (`MAX_RUN` 200, so one
  csv line with n = m = 1000 no longer allocates gigabytes: `test_b6_one_model_line_stays_small`), and
  `test_decimal_is_atof_on_both_paths`. `test_cover_poa_polish.mojo`:
  `test_a_round_that_does_not_lower_the_distance_is_taken_back` (karan's summed distance and a brute-force search),
  `test_tracing_changes_nothing_polish_makes`, the model's parsing and its values outside its rows.
- **Efficiency** (outputs identical by the gate).
  - 0882faa: a model's numbers are read in place. Up to 15 digits without an exponent (every number of shasta2's
    models) are an exact integer over an exact power of ten, whose quotient is `atof`'s value; anything else goes
    to `atof`. A one-file `plegma poa -H` with the 7.3 MB ONT model went from 635M to 381M instructions.
  - 702fff1: when `_unpack` runs on one worker it tallies straight into `discord` and `cover`.
  - c1caa14: `_groups` finds identical members by hash; the band and segment helpers both kinds of round use exist
    once, in `bands.mojo`; scratch buffers are reused across rounds.
- **Known limitations.**
  - The likelihood stage never undoes a round, so a likelihood rise is not guaranteed over several rounds.
  - `polish` checks the lengths of `anchors` and `strands` and the member indices, not their values: an unknown
    anchor aligns `GLOBAL` and an unknown strand counts as unknown (`consensus` checks both).

### 10. Several consensus sequences

- **What.** `cluster_rows` (`clusters.mojo`) splits an MSA's rows by k-modes over its heterozygous columns
  (`_het_columns`, `_first_mode`, `_modes`, `_k_modes`, split out in 7582f6e); modes start only from the rows with the
  fewest `MISSING` letters there (`_whole`, 1be02c3); a cluster
  under `min_freq` joins its nearest. It raises on rows of unequal width (354b75d). `clustered_consensus`
  (`clustered.mojo`) splits the spanning reads' POA rows (`_first_split`; with none spanning, one side's reads,
  `MISSING` past each one's far end), makes each cluster's consensus as `consensus` does (`_made`), moves reads to the
  consensus they fit best for up to 4 rounds (`_assign_builders`, `_place_dropped`), merges clusters that differ only
  by run lengths, one short tandem unit or nothing (`_reconcile_and_merge_pairs`, `_compact_clusters`), and places
  every read. `phased_consensus` (`phased.mojo`) makes each haplotype from its labelled reads (`_build_pair`), then
  again with the unlabelled reads on the haplotype whose letters they carry (`_sides`); a haplotype no read is
  labelled with starts as the unlabelled reads' consensus (e788541). `placement.mojo` holds
  `Clustered`, `Placement` and `_placed`: each read's CIGAR and cost to its cluster's consensus at `alignment_costs`
  (twice the scores, so an odd match converts exactly), or the cheapest cluster with its `margin`. `runs.mojo` holds the
  homopolymer runs two consensus sequences differ by (`_apart_by_runs_alone`, `_run_pairs`, `_two_lengths_from`).
  `clustered.mojo` re-exports nothing of `phased`.
- **Invariant.** Clusters partition the reads; each CIGAR spells its read against its consensus and costs the
  cheapest global alignment; on simulated diploid reads each consensus is its haplotype; thread count changes
  nothing.
- **Tests** (`test_verify_clusters_region.mojo`): `test_cluster_rows_partitions_random_msas`,
  `test_cluster_rows_recovers_planted_groups`, `test_cluster_rows_missing_letters_split_nothing`,
  `test_clustered_two_haplotypes_against_the_oracles` and `test_clustered_affine_and_linear_scoring` (an
  independent five-state Gotoh DP and the simulated haplotypes), `test_clustered_three_haplotypes_max_clusters_3`,
  `test_phased_against_the_oracles`. Also `test_clustered.mojo`, `test_order_clusters.mojo`,
  `test_region_bugs.mojo` `test_f_cluster_rows_refuses_rows_of_another_width`, `test_clusters_bugs.mojo` and
  `test_runs_bugs.mojo` (the second review's fixes, below), and `test_cover_clusters.mojo` (19 tests against
  haplotypes written in the test: dropped clusters, the merges, reads all `INSIDE`, the strand, a failed worker,
  the batch calls against the single ones).
- **Fixed** (2026-12-06; each test failed at e7a04f3, and the gate moved nothing).
  - 1be02c3: a row `MISSING` at every heterozygous column was nearest every row, became the first mode and left no
    second, so one short read undid a split of one-sided reads. `test_clusters_bugs.mojo`
    `test_a_row_missing_at_every_heterozygous_column_undoes_the_split`,
    `test_one_short_read_at_one_end_undoes_the_split_of_one_sided_reads`,
    `test_one_empty_read_at_one_end_undoes_the_split_of_one_sided_reads`.
  - 1c199c7: `_apart_by_runs_alone` answered differently for a pair and its swap, so a merge could turn on the
    clusters' order; it aligns the pair in content order. At `noise_run` 1 a run that goes altogether is no run's
    change. With a model the shorter run of a pair holds two letters at least (T against TTT joined two clusters at
    `noise_run` 2). `test_runs_bugs.mojo` `test_apart_by_runs_alone_is_the_same_for_a_pair_and_its_swap`,
    `test_apart_by_runs_alone_at_noise_run_1_treats_a_run_dropped_and_a_run_added_alike`; `test_clusters_bugs.mojo`
    `test_one_letter_against_a_run_joins_the_clusters_at_noise_run_2_with_a_model`. The default `noise_run` is 3.
  - e788541: a haplotype without labelled reads started as the labelled one's copy, every unlabelled read went to
    both, and three labelled reads were outvoted in their own haplotype by six of the other.
    `test_clusters_bugs.mojo`
    `test_phased_labelled_haplotype_outnumbered_by_unlabelled_reads_keeps_its_consensus`,
    `test_phased_region_loses_a_thinly_labelled_haplotype_to_the_unlabelled_reads`.
- **Strand** (208d6d9). Under `options.poa.strand` (Mojo only), `clustered_consensus` and `phased_consensus` first
  turn every spanning read to the longest spanning read's strand (`placement._oriented`: the reverse complement is
  taken where it is nearer by unit edit distance, and the read's strand entry is swapped), then run with the strand
  check off. `Placement.reversed` records which reads were turned. Before, the reads were placed as given, a
  reverse-complemented one at a high cost whatever its haplotype: `test_region_bugs.mojo`
  `test_i_strand_checked_reads_are_placed_on_their_strand`, `test_i_phased_places_strand_checked_reads_as_given`.

### 11. pgphase's region rules

- **What.** `region.mojo` holds the read choice pgphase's MSA regions need, over `RegionReads`. `phased_region` takes a
  phase set's reads labelled 1, then 2, topped up with unlabelled reads when a haplotype has fewer than 8, and calls
  `phased_consensus`. `clustered_region` takes the spanning reads and calls `clustered_consensus`. On a call with
  exactly two clusters (354b75d: `max_clusters` 3 keeps a third untouched), a thin cluster must be borne out by the
  unplaced reads over one end (`_thin_unheld`: their phase labels, `_labels_split`, else a binomial test,
  `_thin_stands`), and a call whose smaller cluster has fewer than 10 reads, outside a homopolymer region, is made again
  with `phased_consensus` (`_polish_thin`). Pick costs follow the scoring's gap model and the binomial tail is summed in
  log space (99fd5d9; 0 past n at any p since 1be02c3). Only haplotype labels 1 and 2 count, and the 50,000-letter
  length guard checks every spanning read (354b75d).
- **Invariant.** The reads taken are exactly those the rules name; every spanning read stays in `reads`; each
  consensus is its haplotype on simulated reads.
- **Tests.** `test_verify_clusters_region.mojo` `test_phased_region_takes_the_reads_its_rules_say`,
  `test_clustered_region_two_haplotypes`, `test_clustered_region_thin_polish_keeps_both_haplotypes`,
  `test_binomial_tail_is_exact_below_1000` (an lgamma sum), `test_pick_costs_are_the_scoring_when_convex`;
  `test_region_bugs.mojo` (`test_j_*`, `test_c_*`, `test_h_*`, `test_k_*`, `test_g_*`); `test_region.mojo`;
  `test_clusters_bugs.mojo` `test_binomial_tail_at_p_1_is_0_past_n`; `test_cover_clusters.mojo`
  (`test_phased_region_makes_nothing_without_labelled_reads_or_past_the_length`,
  `test_thin_rules_read_a_letter_that_is_not_acgt_as_no_letter`, `test_binomial_tail_at_the_ends_of_p`). The
  region cases (`tests/data/regions`, run by `tests/run.sh` through `tests/region_cases.mojo`) are real HG002 regions
  scored against GIAB Q100 by Aardvark (`tests/score_regions.py`); a case made worse fails the run.

### 12. The reference MSA

- **What.** `on_reference` (`reference.mojo`): identical sequences aligned once; `_pairings` aligns each distinct
  sequence to the reference, exactly with karan at asm5's scores as costs (mismatch 40, a gap of k letters
  min(78 + 7k, 162 + 3k), ties left), or with flanks given (`-F`) pinned (`pinned_pairing_with_index` over one
  shared `ReferenceIndex`), longest first over `-t` threads. `_fall_back` (exact mode only) aligns again at
  pgrealign's costs the sequences that replace stretches of the reference when most do. `_on_reference_columns`
  puts each letter in its reference letter's column and aligns the runs inserted at one slot to each other
  (recursively, on the longest; `_collect_slot_jobs`, `_apply_slot_sub`), slots in parallel. karan may hold 2 GiB
  for a pair (`REFERENCE_MEMORY`; `PIN_MEMORY` for a pinned window), a cap on its search as it grows since karan
  a77801a.
- **Invariant.** Rows spell their sequences and share a length; exact pairs cost karan's optimum at asm5's costs
  (fallback pairs at theirs); pinned pairs cost no less than the optimum; thread count changes nothing.
- **Tests** (`test_verify_pins_reference.mojo`): `test_karan_optimum_equals_a_two_piece_dp`,
  `test_on_reference_exact_pairs_cost_the_optimum`, `test_on_reference_fallback_pairs_cost_the_fallback_optimum`,
  `test_on_reference_pinned_pairs_cost_at_least_the_optimum`; `test_reference.mojo` (minimap2's left shift on
  chr20:60,425,968); `test_cover_pins_reference.mojo` (`test_on_reference_of_nothing_and_of_empty_sequences`,
  `test_a_sequence_the_aligner_refuses_raises_from_every_worker`,
  `test_trace_tells_what_on_reference_did_and_changes_no_row`, `test_past_the_pins_reach_raises_or_pins_nothing`).
  Genotyping: `experiments/chr20` (pgrealign's realignment with plegma, HG002 called with vg).
- **Fixed.** a69b092 (karan a77801a): `on_reference` refused long alike pairs from their lengths alone, before karan
  searched: two sequences of 80,900 letters one substitution apart, and a pinned window of 164 kb of reference
  against 6 kb. karan caps its rings at `max_memory` as they grow and refuses only a pair that passes it. Gate
  identical. `test_reference_bugs.mojo` `test_an_exact_pair_of_161_800_letters_one_substitution_apart_aligns`.
- **Where the time goes.** A perf profile of `plegma ref -F` on the largest repeat of `timing.sh`'s 300 chr20
  regions (at 956d444's library) has 80% of its samples in karan's exact aligner inside the pinned windows and 4% in
  `rmq_chains`. `ref` moved least of the four workloads in the second round (−1.2% instructions): its time is
  karan's.
- **Known limitations.** Pinned pairs can cost more than the optimum (5 of 55 test pairs, in tandem copy-number
  changes and near-identical copies, in the stage review's run), as minimap2's do.

### 13. Surfaces

- **CLI** (`cli/`): `options.mojo` (usage, parsing, every value checked, then `ConsensusOptions.check`), `records.mojo`
  (stage 1), `gfa.mojo` (`-r 3`, `-r 4`), `plegma_cli.mojo` (`_poa` and `_ref`, the commands; `_write` with
  `_write_clustered_fasta` and `_write_gfa_output`, the outputs; `_run`, one file; `_main`). `plegma poa -r 0` writes
  `polished`'s consensus; `-d N` runs `cluster_rows` on the MSA rows and polishes each cluster's heaviest path (not
  `clustered_consensus`); `-a 1` takes each column's most frequent letter; `-d` and `-a` refuse reads anchored at one
  end. `plegma ref` runs `on_reference` and builds the graph from its MSA. `-l` aligns each listed file on its own,
  files in parallel. An error is one `plegma: ...` line on stderr and exit status 1.
- **C API** (`capi/plegma_capi.mojo`, `plegma.h`, `plegma.hpp`, `build/libplegma.so` and `libplegma.a`): consensus,
  clustered and phased calls and their batches (one dispatcher, `_run_batch`) over `plegma_options`, a model loaded
  once and shared; nothing raises across the boundary (an error comes back in the result). `plegma_options` is read
  up to its `size`, fields past it at their defaults. Since 81f8283 `plegma.h` maps `plegma_options_init` onto
  `plegma_options_init_sized(o, sizeof(plegma_options))`, and the bare symbol, which only older binaries call,
  fills 64 bytes. Since a657788 `band_f`, `two_lengths_db` and `min_freq`, carried as floats, reach the library as
  the shortest decimal that rounds to the float.
- **Python** (`python/plegma.py`): ctypes over the C API, the same struct.
- **Invariant.** The CLI (`-r 0`), the C API and Python give the same consensus and agree on each option field.
- **Tests.** `python/test_surfaces.py` (in `pixi run test-python`): `ClusteredInvariants` (placements through the C
  API and Python), `SurfacesAgree` (CLI, C API and Python agree; each flag marshalled; `-t` and `--batch` bit-exact;
  `-d` a partition), `CApiEdges` (`init_sized` at every size, a short struct, batch edge cases, bad arguments),
  `OptionsInit`, `FloatOptions` and `Letters` (the fixes). `python/test_cover_surfaces.py` (19 tests, f015751, also in
  `test-python`): `CliOptions` and `CliRuns` (refused values, `-S` after `-N`, `-l` on threads, a file without
  records, header tags in FASTQ with blank lines and CRLF, `-i` with `-d 2`, `-s` with `-H`), `CApiArguments`,
  `CApiModelAndScratch` and `CApiBatchLoci` (null and missing arguments, a model and a scratch through every call,
  broken loci among good ones) and `Traces` (the clustered and phased trace lines against the result), each against
  the other surface or the single call. Also `python/test_plegma.py`, `capi/test_capi.cpp`
  (`test-capi`, `test-static`) and `experiments/validate/fuzz.py` (`pixi run fuzz`).
- **Fixed.** Two application threads that called the shared library at once, each with `threads > 1`, could hang
  or crash. karan 6df18c3 fixed it (stage 14); `python/test_surfaces.py`
  `ConcurrentCallers.test_callers_at_once_each_with_threads_finish`.
- **Known limitations.** The CLI has no phased mode, and `-d` is not `clustered_consensus`. Since 811e90b
  `plegma poa` reads letters other than ACGT as N, as the C API does (`Letters`, stage 1).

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

- **Threads.** Every parallel stage uses karan's `spread`, which since karan 6df18c3 runs on threads it starts
  itself (pthreads: the caller's own and as many more as it needs), not on the runtime's
  `std.algorithm.parallelize`. It runs on the caller's
  thread, starting none, for one worker or one item, and keeps subnormal floats on every worker so results do not
  depend on where they ran. So a loop needs no serial copy beside its parallel one: 8a4eb9d folded the polishing
  loops' and `align_pinned`'s copies into their workers (`_align_window`), and 7e99e1e made the snapshot batch one
  worker loop that keeps a failed read's error and raises it. Elsewhere (`ends_checked`, `find_foreign`,
  `build_side`, `_placed`, the clustered and phased loops, the pinned windows, `_pairings`, `_fall_back`, the batch
  calls, `plegma -l`) an item whose worker raised is computed again on the caller's thread; the results are the
  same. Results are bit-exact across thread counts for any batch size (stages 6, 7, 9, 10 and 12 test this).
  Nested spreads from one caller (`build_side` running `align_pinned`'s spread inside a 2-worker spread;
  `on_reference` within workers) finish and match the serial results (`test_nested_spread_finishes_and_matches`);
  that is evidence against a deadlock there, not proof. Since karan 6df18c3 a nested spread starts threads of its
  own, so outer times inner threads run at once where the runtime's pool held them to its size.
- **Several callers at once (fixed).** Two application threads that called the shared library at the same time,
  each with `threads > 1`, could hang or crash (found 2026-12-06): with
  /mnt/sdb/plegma-bench/widen/concurrent_callers.py (Python threads over `python/plegma.py`), 1 caller with 4
  threads and 4 callers with 1 thread each finished, and 2 callers with 2 threads each left one caller hung. The
  cause was the runtime's `parallelize` entered from two foreign threads at once, which leaves one blocked for
  good. karan 6df18c3 has `spread` start its own threads, and plegma's `deps/karan` is at it. With it the
  reproducer finishes 200 calls a caller at 1 × 4, 4 × 1, 2 × 2 (clustered, consensus, phased), 4 × 4 (phased) and
  8 × 2 (clustered); the gate is identical (golden and all 352,922 cases against w0). Regression test:
  `python/test_surfaces.py` `ConcurrentCallers.test_callers_at_once_each_with_threads_finish` (a process of its
  own: 2 callers with 2 threads clustered and consensus, 4 with 4 phased, 40 calls each, every result one caller's;
  it times out on a library built before the fix). There is no limit on callers' threads any more.

## Verification

- **The gate** (`experiments/validate/gate.sh BASE OUT`), for a change meant to keep every output. It copies the
  working tree, builds the CLI, the C API and `region_cases`, writes `experiments/validate/golden.py`'s outputs and
  runs every captured HG002 case of chr21, chr20, chr18, chr19, chr12 and chr6 (352,922 cases, with the HiFi model,
  `tests/data/regions/hifi_homopolymer_model.csv.gz`). Both are compared byte for byte with BASE, made before the
  change; the base is now /mnt/sdb/plegma-bench/refactor/w3. `golden.py` writes every command and library
  call over 200 fixed random inputs, the POA at 1 and 4 threads and batches of 1 and 4, the library calls on 1
  thread and 4, without a homopolymer model and with the HiFi one. d7b2520 widened it by what coverage showed the
  gate did not run, from 9,805 command runs to 13,453: further options of both commands, the records gzipped, as
  FASTQ and with CRLF, lists of files, diploid sets and local assemblies of one to three haplotypes, references
  whose sequences replace a stretch, long rearranged sequences pinned, the command line's refusals (`cli_*`),
  `PLEGMA_TRACE`'s lines (`trace_*`, `library_trace`), the library's other arguments (`library_more`) and the C API
  called as no wrapper calls it (`library_capi`). The files it wrote before are the same bytes.
  `docs/refactor.md` holds the gate's rules.
- **The test suites.**
  - `pixi run test` (`tests/run.sh`): every `tests/test_*.mojo` (34 files) built and run in parallel, then the
    region cases (5,869) scored against GIAB Q100 by Aardvark (fails on any case made worse).
  - The oracle files `tests/test_verify_*.mojo`: each stage against an independent check (a plain DP from the
    definitions, brute force, karan, abPOA 1.5.7, minimap2 2.31, a Gotoh DP, an unbanded forward algorithm, the
    simulated truth).
  - The regression files `tests/test_*_bugs.mojo` (kernel and graph, pins, POA, polishing, region, and since the
    second review clusters, runs and the reference MSA): one test per bug a review found, each failing before its
    fix.
  - The coverage files (f015751): `tests/test_cover_pins_reference.mojo` (14 tests), `test_cover_poa_polish.mojo`
    (26), `test_cover_clusters.mojo` (19) and `python/test_cover_surfaces.py` (19). Each test reaches blocks no
    check ran at e7a04f3 and checks the result against something the code under test did not compute: minimap2
    2.31 (`tests/data/pins_reference/cover_minimap2_2.31.tsv`), a plain recomputation, haplotypes written in the
    test, karan's distance, the CLI against the library.
  - `pixi run test-all`: those, the C API (shared and static), Python (`python/test_plegma.py`,
    `python/test_surfaces.py`, `python/test_cover_surfaces.py`) and 300 fuzz cases (`experiments/validate/fuzz.py`).
- **Coverage** (`experiments/validate/coverage.py`, `coverage.sh OUT`). Mojo's toolchain measures none. `coverage.py`
  marks, in a copy of the tree, the first statement of every function and of every `if`, `elif`, `else`, `for`,
  `while`, `case`, `try`, `except` and `finally` block with a call that sets a byte in a table every process maps
  shared. `coverage.sh` builds the copy, runs `golden.py`, the regions and the tests with a table each, and lists
  the blocks the gate (golden + regions) does not run, which a byte-for-byte comparison cannot see change, and the
  blocks nothing runs. It cannot see which instantiation of a generic function ran (they share lines), one-line
  bodies (`if x: return`), conditional expressions and comprehensions, or what runs at compile time (a function a
  `comptime` value is made by and what it calls, a constructor callable with nothing).
  At e7a04f3 (2,786 blocks): `golden.py` ran 2,050 (73%), the regions of chr21 and chr19 1,457 (52%), the tests
  2,510 (90%); the gate missed 617 and every check together 262. f015751's four test files reached and checked 225
  of those 262, and d7b2520's wider `golden.py` took the gate's misses from 637 to 265 (the commit's measurement).
  At 7cc75af (2,823 blocks, /mnt/sdb/plegma-bench/cov3/report.txt): `golden.py` runs 2,486 (88%), the regions
  1,505 (53%), the tests 2,766 (97%); the gate misses 264 and every check together 46 (listed under "Known
  limitations, all stages").
- **Timing** (`experiments/validate/timing.sh DIR...`, inputs by `timing_inputs.py`): is one build slower than
  another? Three workloads, on 10 threads: `regions` (pgphase's path: `region_cases` over chr21's 24,742 cases),
  `la` and `la_pinned` (shasta2's path: `plegma poa -l` over 2,094 local assemblies, unpinned and pinned) and `ref`
  (pgrealign's path: `plegma ref -F` on 300 chr20 regions). Each run gives user-space instructions (perf), CPU
  seconds, wall seconds and peak memory, the builds in turn within a round. Instructions repeated to 0.01% and show
  any change in the work done, but not the same instructions running slower; CPU time shows that and repeated to
  0.5–3.5%; wall time to 1.6–7.6%, and both follow the machine's load. From 956d444 to b030b42, with every output
  byte-identical: `regions` 430.65 to 387.12 G instructions (−10.1%), `la` 50.86 to 48.78 G (−4.1%), `la_pinned`
  99.36 to 91.83 G (−7.6%), `ref` 1,194.10 to 1,179.67 G (−1.2%) (/mnt/sdb/plegma-bench/timing/out;
  `docs/refactor.md` has the table and what made the difference).
- **Mutation checks.** b335063 records that every test in `test_verify_poa.mojo` and `test_verify_polish.mojo` was seen
  to fail under a deliberate mutation of the code it checks. `design/pins_reference.md` lists the one-line mutations of
  the pins stage, which tests caught each, and why the four that pass do. The coverage files' main tests were each
  seen to fail under a mutation of the block they reach when they were written (f015751's review). No script for
  any of these is kept in the tree, and they were not re-run since. The `test_*_bugs.mojo` tests play the same part
  for the fixes: each failed before its fix.
- **Accuracy and genotyping.** `experiments/msa/accuracy.py` (simulated and real VNTR read sets against abPOA, SPOA
  and others); `experiments/validate/anchored_grid.py` (simulated local assemblies); `experiments/chr20`
  (`plegma_arm.sh`, `evaluate.py`, `qc_loop.py`: pgrealign's realignment with plegma on chr20 of the HPRC graph,
  HG002 called with vg).

## Known limitations, all stages

Confirmed and not fixed. Each stage's file gives the detail.

| Limitation | Stage | Test or reproducer |
|---|---|---|
| N scores as a mismatch where abPOA scores 0 (a deviation, by design) | 4 | `test_n_matches_nothing` |
| `EXTENSION`'s docstring says "as far as it pays"; it matches abPOA `-m 2`, which can score below 0 | 4 | a |
| Pinning loses to the full DP on 0–12% of reads in repeats | 6 | b |
| The RMQ chaining's tie rule is unchecked: no parity input makes an exact tie | 5 | c |

- a. `test_verify_kernel_graph.mojo` `test_extension_takes_abpoas_best_cell_not_the_empty_extension` (TTTT on AAAA
  scores -4, as abPOA does).
- b. `test_verify_pins_reference.mojo` `test_align_pinned_against_the_full_dp_on_repeats` (the bound) and
  `experiments/validate/pinned_dp_loss.mojo` (the loss, measured at 7e99e1e).
- c. Mutation M9 in `design/pins_reference.md` (ties to the lower leaf) passes the tests and the 800-case parity run.

Blocks no check runs: 46 of 2,823 at 7cc75af (/mnt/sdb/plegma-bench/cov3/all_missing.txt). A change in them passes
the gate and every test.

- **Worker failures: a fault must be injected (13 blocks).** The `except` arm of a worker and the serial second
  attempt after it, in `place_dropped` (`clustered.mojo`), `extract` and `guide_order`'s retry (`order.mojo`),
  `run_pin_windows` and the failed windows `_align_windows_parallel` returns (`pinned.mojo`), `fallback_worker` and
  `run_slot` with their retries in `_fall_back` and `_on_reference_columns` (`reference.mojo`), `polish_cluster`
  and `_write_clustered_fasta`'s retry (`cli/plegma_cli.mojo`), and the left side's retry in `_two_sides`
  (`poa_sides.mojo`). A byte karan refuses (0xFF) reaches the other workers' arms (the `test_cover_*` files), not
  these.
- **Argued dead, not deleted (14 blocks).** Guards the second review's readers argued cannot fire, still in the
  code: `chain._walk` (`dd > bw`: the difference is under 1,000), `pins._fix_bad_ends` (a chain of fewer than 3
  seeds), `pins._append_window_pairing` (a window without query letters, or without reference letters, 3 blocks:
  the serial loop takes those before it calls, and pins leave none between them),
  `pinned.compute_pin_anchors` (a pin not past the last), `join._copy_join` (`best < 0`), `join.repeat_period`
  (fewer than two k-mers), `polish._score_edit_read` (`f >= INF`), `polish._edit_rounds` (a reverted round once
  rounds take one edit a segment), `runs._run_beside` (the run ending just before), `region._polish_thin` (a phased
  call without two non-empty clusters), `cli/options._check` (`-t` under 1, which the library's check refuses
  first) and `plegma_cli._most_frequent` (no rows). The others on that list are gone: the symmetric k-mer check,
  the seed filter's arm past 4,095, the penalty past the table and `_fix_bad_ends`' long-join arms (481a791), the
  traceback's insertion at cell 0 (65c98b3, now a `debug_assert`) and the POA's branch for strays alone (9295c99).
- **The rest (19 blocks).** `WindowScratch.prepare_consensus` (`pinned.mojo`, 4 blocks: nothing called it, and it
  is deleted since, which leaves 42 in the tree); `cluster_rows` (fewer than two modes); `consensus._run_locus` (a
  batch with strands and no anchors); `_score_likely_read` (a column whose every cell is 0);
  `phased._score_run_lengths` (a length outside the model), `_reconcile_phased_runs` (the reads saying one letter,
  2 blocks) and `phased_consensus` (e788541's arm for an unlabelled haplotype no unlabelled read goes to);
  `poa_batch._maybe_prefetch` (no consensus path yet); `runs._runs_alone`, `_pair_runs` and `_best_length` (5
  blocks); `seeds.radix_sort`'s arms for 32 keys or fewer in the overload over pointers (2 blocks).

- **2842831..0752dbc (2026-12-06):** After 79aba14, four validation and edge-case commits (`2842831` kernel rebased
  padded span & `PREFIX` stopping underflow, `6509012` pins/chain/reference bounds and argument checks, `ecc3ff6` POA
  `names`/argument/`_pick_unambiguous` checks, and `0752dbc` empty-batch clustered checks, NULL empty CAPI members,
  Python `_handle_of` `TypeError` & `cigar is None`, and `<stdatomic.h>` `g_worker_count`) kept every chromosome's
  352,922 captured cases byte-identical against `/mnt/sdb/plegma-bench/refactor/w3` and shifted only the two empty-CIGAR
  `Placement.cluster` lines in `golden/library_more` (`-1 -> cluster`, fixed by `0752dbc`). `pixi run test-all`
  passes all 34 Mojo suites, 5,869 HG002 regions (`0 worse, 0 better`), C API shared & static (51 checks + 50 parallel
  runs), Python (10 + 22 + 20 tests), and 300 fuzz cases (1,200 runs).

Fixed since the stage review, each with its regression test (stage sections above, `docs/refactor.md`): `-B` in the
pinned windows (aa104c2), the guide order's short reads (779706f), the one-sided tie order (876ff1c), the unit from
`repeat_period` (a0bae53), `from_msa` round trips (081dae3), the CLI's IUPAC letters (811e90b), strand in clustered
and phased (208d6d9), and the homopolymer model's size (88a8c4a). By the second review (2026-12-06): the modes'
start from whole rows and the binomial tail past n (1be02c3), `reverse_complement` of U (a6a25f2), the guide
order's checks (6e5f261), `PREFIX` ending before any node (7ae6684), runs alone in content order (1c199c7), a
starting MSA without letters (40ccaec), FASTA headers (47efdf3), the unlabelled haplotype (e788541), and long alike
pairs in `on_reference` (a69b092, karan a77801a); and callers at once, each with threads (karan 6df18c3).


- **0.5.0 API & onboarding release (`f6b0a9d`, `8f1c45b`, 2026-12-06):** Extracted `plegma/gfa.mojo`, extended `plegma_options` to 84 bytes (`strand`, `order`, `mode` with 64/68/72-byte backward compatibility), added `msa`/`gfa`/`ref_msa` and `joined`/`margin`/`reversed` across C (`capi/plegma.h`), C++ (`capi/plegma.hpp`) and Python (`python/plegma.py`), added `capi/plegmaConfigVersion.cmake` and `pyproject.toml`, bumped version to `0.5.0`, and updated `README.md` with C++-first recipes and CMake/static linking instructions.
