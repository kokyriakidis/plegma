# The alignment kernel and the graph

This covers `plegma/alphabet.mojo`, `kernel.mojo`, `kernel_simd.mojo`, `topology.mojo`, `graph.mojo`, `cigar.mojo`,
`order.mojo` and `trace.mojo` as they stand. For each stage it says what the stage does, the invariant it must keep,
and the test that checks it. Unless a test name says otherwise, it is in `tests/test_verify_kernel_graph.mojo`. Bugs
the review confirmed have a failing test in `tests/repro_kernel_graph.mojo`, named under "Known defects" at the end.

## Letters (`alphabet.mojo`)

`encode_base` maps A, C, G and T, and also U, in either case to 0, 1, 2 and 3. Every other byte maps to `N_CODE`
(4). `encode_into` does the same 32 bytes at a time, and can write a chosen code in place of 4. `base_code` maps
A, C, G and T to 0–3 and every other byte to 4, U included. `reverse_complement` swaps A with T (U also becomes A)
and C with G, writing the complemented letters in upper case, and leaves other bytes as they are.

Invariant: each function matches its docstring's table for all 256 bytes, and `encode_into` matches `encode_base`
at every length around its vector width. Checked by `test_alphabet_codes_every_byte`.

The two maps disagree on U. The kernel scores letters through `encode_base`, while the minimap2 port's seeds
(`seeds.sketch`) and polishing (`bands._code`) read them through `base_code`. The graph compares raw bytes.
`plegma.consensus` documents that "any other letter matches none", and the C API maps U to N, so by plegma's own
contract `base_code` is right and the kernel's `encode_base` is the outlier. See defects 4 and 5.

## Scoring and modes (`kernel.mojo`)

`Scoring` holds abPOA's scores, which are maximised. A match earns `match` and a mismatch costs `mismatch`. A gap
of k letters costs `open1 + extend1·k`. When `open1` and `open2` are both positive, it costs the smaller of that and
`open2 + extend2·k` (convex). When `open2` is 0 the first form stands alone (affine). When `open1` is 0 it costs
`extend1·k` (linear). Only A, C, G and T (and U, through `encode_base`) can match. N matches nothing, not even N.
abPOA scores N 0 against anything, so on such letters plegma's scores differ from abPOA's
(`test_n_matches_nothing`).

There are five modes. Each is defined by where an alignment may start and end:

- `GLOBAL`: every query letter, along a path from a graph source to a graph sink.
- `LOCAL`: any part of the query against any part of a path. Every cell is floored at 0, so the empty alignment
  (score 0) is always available.
- `EXTENSION`: starts at the sources and the query's first letter, and ends at the best cell of any node row,
  including the cells at column 0 (nodes deleted, no letter used). The start row itself is not a candidate, so
  when the graph has nodes the empty extension is not offered and the best can be negative. This is abPOA's
  `-m 2`, whose `best_score` also starts at its minimum. When the graph has no nodes the score is 0.
- `PREFIX`: every query letter, from a source. The alignment ends at any node with the last letter, or at any
  cell of a sink, with the letters after it free.
- `SUFFIX`: the letters before a source are free (the start row is all 0). The alignment may also start at any node
  with no letter used (cell (node, 0) at least 0). It ends at a sink with the last letter.

Invariant: in every mode and gap model, the unbanded score equals that of a plain scalar DP written from these
definitions (`_oracle`). Checked on random fused-read graphs with several sources and sinks
(`test_kernel_scores_equal_a_plain_graph_dp`), and on the empty query, the empty graph and one-node graphs
(`test_kernel_edge_cases_equal_the_plain_dp`). The scores of `GLOBAL`, `LOCAL` and `EXTENSION` equal abPOA 1.5.7's
`best_score` (`-b -1`) under four gap models (`test_scores_equal_abpoa`). abPOA's `-m 2` example AAAA/TTTT scores
-4 in both (`test_extension_takes_abpoas_best_cell_not_the_empty_extension`).

## The DP (`kernel.mojo`, `kernel_simd.mojo`)

`align_to_graph` is `Workspace.align` over all nodes, from `SOURCE` to `SINK`. `Workspace.align(nodes, left,
right, ...)` aligns to the nodes strictly between node `left` and node `right`, given in topological order. Row 0
stands for `left`. A node with no predecessor among `nodes` (or `left`) follows row 0. An end is a node with an edge
to `right`, or, for `SINK`, a node with no successor among `nodes`. When there are no nodes, or an edge runs from
`left` to `right`, row 0 can end the alignment, all letters inserted.

Each row holds H and the two deletion states over its band, stored as scalars of 16 or 32 bits with `V` sentinel
cells on each side. Insertions are computed by a prefix maximum across SIMD lanes (`_prefix_max`, `_up`, `_last`).
Nodes with one predecessor, about 90%, take a fused path. Nodes with several predecessors take each predecessor in
turn, heaviest edge first (`_heaviest_first`), and record which one won each cell. A row's memory goes back to the
pool once its last successor has been computed. The traceback keeps one byte per cell, plus three predecessor
choices per cell at rows with several predecessors.

The band covers only `GLOBAL`, `PREFIX` and `SUFFIX`, and only when `band_b >= 0`. It reaches `b + f·m` letters
(at most `band_max`) on each side of the predecessors' best cells and of the diagonal that the node's heaviest
remaining path leaves (`Topology.remaining`). `PREFIX` follows the best cells alone, and `SUFFIX` the diagonal
alone. A `GLOBAL` (or `SUFFIX`) band that misses the end is doubled and tried again. A `PREFIX` or `SUFFIX`
alignment scoring under a third of `match·m` is retried once with the band doubled, and the better result is kept.
`PREFIX` stops computing rows once no open row can reach the best end, counting a match for every letter still
left.

The lane width depends on the scores. When every reachable score fits 16 bits (`_fits_16_bits`), 16-bit lanes are
used. When the band is narrow enough (`_rebased_fits`), 16-bit lanes are also used, with each row stored relative
to a base of its own (`base_of`), and a predecessor's scores are moved to the row's base as they are read
(`_moved`). A rebased row wider than `REBASED_SPAN` falls back to 32-bit lanes.

Invariants:

- Unbanded, the 32-bit lanes called directly and one `Workspace` reused across every alignment of every graph give
  the oracle's score, and `row_of` is left all -1 (`test_kernel_scores_equal_a_plain_graph_dp`).
- A banded score never exceeds the oracle's, and with a band wider than the query it equals it (same test).
- Between two nodes, or between a node and an end, the score is the oracle's over those nodes
  (`test_alignment_between_two_nodes_equals_the_plain_dp`).
- On reads of about 2,500 letters whose scores pass 16 bits, rebased 16-bit rows score the same as 32-bit rows in
  the same band, and no more than the oracle (`test_long_alignments_in_rebased_16_bit_lanes`). The existing
  `tests/test_kernel.mojo` covers 16- and 32-bit agreement, wide base gaps, and large mismatch penalties.

### Traceback and ties

The traceback walks back from the best end and assigns each query letter a node, or -1. Among equally good
alignments it takes the diagonal first, so gaps come first. Among equal gaps it follows KSW2's order: a deletion of
the first piece, then an insertion of it, then a deletion of the second piece, then an insertion of it. Among equal
predecessors it takes the one with the heavier edge, and the earlier edge when weights are equal.

Invariants:

- Unbanded, the alignment the traceback gives scores exactly the DP's score in every mode, as rescored from the
  scoring alone (`_rescored`). When no letter is placed, it scores the best gap-only alignment. Banded, it scores
  at least what the DP claims (`test_traceback_scores_its_alignment_in_every_mode`, and `tests/test_kernel.mojo`
  `test_traceback_spells_its_score` for `GLOBAL`).
- On a one-path graph, each letter lands where karan's `Ties.KSW2` alignment puts it, under the same scoring
  expressed as costs. Also checked with an N side branch beside every node, so every row takes the path for
  several predecessors (`test_single_path_alignment_takes_karans_ksw2_ties`).
- Of two equally good branches, the letter lands on the more-travelled one
  (`test_equal_moves_take_the_heavier_predecessor`).

The `at == 0` fallback in `_traceback`'s insertion state is not reached. Lane 0 of a row's first vector never holds
an insertion. To follow an "extends" flag into cell 0, the flag would have to be set on a cell whose H is within
`open` of the sentinel, which is an unreached cell. A mutation that aborts there was not hit in about 230,000
alignments (an enlarged copy of the suite's kernel tests, bands 0–3 and unbanded, all five modes). That is evidence,
not proof.

## Topology (`topology.mojo`)

`Topology(graph)` holds three things. `order` is a topological order (Kahn's, lowest ready node first). `rank` is
each node's place in it. `remaining` is the length of each node's path along its heaviest out-edges, with ties going
to the longer path. `Topology(graph, allowed)` restricts `order` to the allowed nodes and computes `remaining`
through allowed nodes only (0 outside them), while `rank` stays the whole graph's. `compute`, `compute_allowed` and
`recompute_remaining` redo this in place.

Invariants: `order` is a permutation in which every edge points forward, and `rank` is its inverse. `remaining`
equals a recursive computation from the docstring's rule. The in-place versions equal fresh ones
(`test_topology_against_brute_force`; reuse across graphs also in `tests/test_topology_simd.mojo`).

## The graph (`graph.mojo`)

The graph is stored as flat arrays. Each node has a letter and a column. Each edge has a weight (the number of path
steps that take it) and lists of in- and out-edges in creation order. Each sequence's path is a list of nodes.

- `add` appends a sequence as new nodes, each in a column of its own.
- `fuse_nodes(name, seq, aligned)` places letter j on node `aligned[j]` if the bytes are equal. Otherwise it uses
  the node with that byte in `aligned[j]`'s column, creating one if needed. An inserted letter (-1) gets a node in a
  column of its own.
- `add_twin_path` repeats an existing path, adding weight to its edges.
- `from_msa` makes one column per MSA column and one node per distinct letter in it. Each row's path runs through
  those nodes. Rows of unequal length, or fewer names than rows, raise.
- `msa` writes each path as a row over `column_order`, a topological order of the columns (Kahn's, columns in index
  order among those ready).

Invariants, checked after every read joins (reads fused along alignments in all five modes, and twins), from the
paths alone: the nodes and the columns stay acyclic; each path spells its sequence and steps along edges; each
edge's weight is the number of path steps over it; degrees are counted correctly; a column holds at most one node
per letter; every MSA row spells its sequence (`test_fused_graph_keeps_its_invariants`).

`from_msa(rows).msa()` keeps every input column (each column's letters by row) and the rows' sequences. When every
pair of consecutive columns shares a row with letters in both, it returns the rows themselves
(`test_from_msa_then_msa_keeps_every_column`). Otherwise columns that the rows leave unordered can move (defect 2).

### Heaviest bundle

`heaviest_path(order)` is abPOA's heaviest bundle. Walking the nodes in reverse order, each node chooses its
heaviest candidate: an out-edge weighted by its paths, or the virtual sink, weighted by the paths that end at the
node. Among equal weights it prefers the heavier rest of the walk, and among full ties the later candidate (abPOA's
`<=`). A node's score is its chosen weight plus its successor's score. The walk starts at the node where the most
paths start, ties going to the higher score and then to the earlier node in `order`. The variants are:

- `heaviest_path(order, members, spread)`: only `members` weigh edges, starts and ends.
- `heaviest_path_backward`: the mirror image, over in-edges.
- `heaviest_path_spanning`: every path weighs edges, scaled by the number of paths plus one, plus the spanning
  paths. Ends weigh (paths + 1) for each spanning path that ends there, and starts come from spanning paths only.
  With `bounded`, edges into nodes from which no end is reachable weigh 0.
- `_spread_vote`: the head is the median start of the run of `spread` nodes that holds the most starts.
- `heaviest_path_into`: `heaviest_path` with caller-owned scratch.

Invariants: every variant equals a recursive brute force over the graph, which uses no topological order and
counts edge weights from the paths. Where the rule allows several heads, any of them is accepted, and the rest of
the walk must match. `heaviest_path_into` with reused scratch equals `heaviest_path` on full orders
(`test_heaviest_paths_follow_the_brute_force_bundle`). `heaviest_path` spells abPOA 1.5.7's consensus of 24 random
MSAs (`test_heaviest_paths_agree_with_abpoas_consensus`). Given a partial order after a full one,
`heaviest_path_into` reads stale scratch (defect 1).

## CIGAR walkers (`cigar.mojo`)

`cigar_runs` parses a CIGAR into ops and lengths, and raises on an op without a length or a trailing length.
`pairing_from_cigar` and `append_pairing_from_cigar` give each query letter its reference letter (-1 for an
insertion). `query_at` gives each reference letter the query letter it stands before, and `haplotype_at` does the
reverse. The walkers treat D and I by SAM and every other op as consuming both sequences. An op without a length
counts as one.

Invariant: for =, X, I and D, the walkers equal the SAM rules applied column by column to random alignments
(`test_cigar_walkers_against_the_columns`), and equal karan's own gapped rows (`test_cigar_walkers_agree_with_karans_rows`).
Every caller passes karan's `cigar`, which holds only =, X, I and D, always with lengths. The handling of S, H, N, P
and bare ops is therefore latent (defects 6 and 7).

## Guide order (`order.mojo`)

`guide_order(seqs, k=19, w=10)` keys each sequence by the 2-bit forward k-mers at its sporos minimizer positions,
kept as a sorted multiset. It scores each pair by multiset Jaccard similarity. The most similar pair goes first,
then repeatedly the sequence with the highest summed similarity to those already placed. Ties, and the order within
the first pair, are decided by the sequences themselves (longer first, then letter order), so the order does not
depend on input order.

Invariant: the result is a permutation, shuffling the input gives the same sequences in the same order, and an
identical pair goes first (`test_guide_order_is_a_permutation_independent_of_input_order`; parallel against serial
in `tests/test_order_clusters.mojo`). Sequences shorter than k + w get no keys (defect 3). With k ≥ 32, the mask
`1 << 2k` is undefined (defect 8).

## Tracing (`trace.mojo`)

`Trace()` reads `PLEGMA_TRACE` as comma-separated topic names, with spaces around them ignored. `all` or `1` turns
on every topic, and unknown names are ignored. `line` writes `plegma[topic] message` to stderr in one write.

Invariant: the topics match the module docstring's list (`test_trace_topics_from_the_environment`).

## Known defects (`tests/repro_kernel_graph.mojo`)

1. `heaviest_path_into` keeps `score`/`next` from an earlier call for nodes outside a partial `order`. The walk
   follows a stale `next` out of the part and returns 10 nodes where `heaviest_path` returns 6. This is latent:
   every caller passes a full order. Repro: `test_heaviest_path_into_a_partial_order_ignores_old_scratch`.
2. `from_msa(rows).msa()` moves columns that the rows leave unordered: AC-G/AC-G comes back as A-CG/A-CG, and
   AC-/--G as A-C/-G-. The result is an equivalent MSA, but not the input. `plegma poa -i` builds its start graph
   with `from_msa` and writes rows with `msa`, so its output may reorder such columns (not run). Repros: `test_from_msa_then_msa_keeps_an_all_gap_column_in_place`,
   `test_from_msa_then_msa_keeps_unlinked_columns_in_place`.
3. `_minimizer_keys` returns nothing below k + w letters, although k + w − 1 letters hold a full window and sporos
   returns its minimizer. Reads of 19–28 letters get similarity 0 to everything, and an identical pair of
   28-letter reads is no longer placed first. Repros: `test_one_full_window_has_a_minimizer`,
   `test_guide_order_puts_identical_short_reads_first`.
4. The kernel matches U to T (`encode_base`), but `fuse_nodes` compares bytes, so a U the kernel matched lands on a
   new node beside T's. Only matters for input holding U (the CLI upper-cases but keeps U). Repro: `test_a_letter_the_kernel_matches_lands_on_its_node`.
5. `seeds.sketch` reads U as no base (`base_code`), while minimap2 reads it as T: a T→U copy of a 1 kb sequence has
   no minimizers, against 93. A deviation from minimap2, a defect only if U is meant to be T (plegma's documented
   contract says it is not). Repro: `test_sketch_reads_u_as_minimap2_does`.
6. The walkers read S, H, N and P as consuming both sequences. This is latent. Repro:
   `test_pairing_from_cigar_follows_sam_clips_skips_and_pads`.
7. The walkers read an op without a length as one, where `cigar_runs` raises. This is latent. Repro:
   `test_cigar_walkers_refuse_a_run_without_length`.
8. `_minimizer_keys` at k = 32 computes `UInt64(1) << 64`, which is undefined (a mask of 21749712355328 in one
   run, and all keys 0 in another; the repro may not fail on every build). This is latent, since `guide_order` is only called with k = 19. Repro:
   `test_guide_order_keys_hold_k_letters_at_k_32`.
