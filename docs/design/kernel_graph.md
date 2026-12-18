# The alignment kernel and the graph

This covers `plegma/alphabet.mojo`, `kernel.mojo`, `kernel_simd.mojo`, `topology.mojo`, `graph.mojo`, `cigar.mojo`,
`order.mojo` and `trace.mojo` at be10f2a. For each stage it says what the stage does, the invariant it must keep,
and the test that checks it. Unless a test name says otherwise, it is in `tests/test_verify_kernel_graph.mojo`.
Defects fixed since the stage review have a regression test, most in `tests/test_kernel_graph_bugs.mojo` ("Fixed
since the review", at the end). What is still open is under "Known limitations".

The abPOA fixtures (16 random pairs; 24 random MSAs) were made with abPOA 1.5.7 by
`experiments/validate/verify_kernel_graph_abpoa.py` and are frozen in the test file.

## Letters (`alphabet.mojo`)

plegma is DNA only. `encode_base` maps A, C, G and T, in either case, to 0, 1, 2 and 3. Every other byte maps to
`N_CODE` (4), U included. `encode_into` does the same 32 bytes at a time, and can write a chosen code in place of 4.
`base_code` gives the same codes as `encode_base`, as an `Int`. `reverse_complement` swaps A with T and C with G,
writes the complemented letters in upper case, and keeps other bytes as they are, U among them (a6a25f2; U became
A before).

So the kernel (`encode_base`), the minimap2 port's seeds and polishing (`base_code`), the graph (raw bytes) and
`reverse_complement` agree: U is a letter of its own that matches nothing and has no complement.

Invariant: each function matches its docstring's table for all 256 bytes, and `encode_into` matches `encode_base`
at every length around its vector width. Checked by `test_alphabet_codes_every_byte` and
`tests/test_alphabet.mojo` (`test_reverse_complement_keeps_u_unconverted` for U).

## Scoring and modes (`kernel.mojo`)

`Scoring` holds abPOA's scores, which are maximised (defaults: match 2, mismatch 4, open 4 and 24, extend 2 and 1).
A match earns `match` and a mismatch costs `mismatch`. `Scoring.gap(k)` is `open1 + extend1·k`. When `open1` and
`open2` are both positive (`convex()`), it is the smaller of that and `open2 + extend2·k`. Otherwise the first form
stands alone: affine when `open2` is 0, linear (`extend1·k`) when `open1` is 0. Only A, C, G and T can match. N, U
and any other byte match nothing, not even themselves.

There are five modes. Each is defined by where an alignment may start and end:

- `GLOBAL`: every query letter, along a path from a graph source to a graph sink.
- `LOCAL`: any part of the query against any part of a path. Every cell is floored at 0, so the empty alignment
  (score 0) is always available.
- `EXTENSION`: starts at the sources and the query's first letter, and ends at the best cell of any node row,
  including column 0 (nodes deleted, no letter used). The start row is not a candidate, so when the graph has nodes
  the empty extension is not offered and the best can be negative. This is abPOA's `-m 2`, whose `best_score` also
  starts at its minimum. When the graph has no nodes the score is 0.
- `PREFIX`: every query letter, from a source. The alignment ends at any node with the last letter, or at any cell
  of a sink, with the letters after it free. It may also end before any node: on the start row with every letter
  inserted, and, where the left end reaches the right one directly (no node between them, or an edge from `left` to
  `right`), at any cell of the start row with the letters after it free, so the score is then 0 at least (7ae6684).
- `SUFFIX`: the letters before a source are free (the start row is all 0). The alignment may also start at any node
  with no letter used. It ends at a sink with the last letter.

Invariant: in every mode and gap model, the unbanded score equals that of a plain scalar DP written from these
definitions (`_oracle`). Checked on random fused-read graphs with several sources and sinks
(`test_kernel_scores_equal_a_plain_graph_dp`), and on the empty query, a one-letter query, the empty graph and
one-node graphs (`test_kernel_edge_cases_equal_the_plain_dp`). The scores of `GLOBAL`, `LOCAL` and `EXTENSION` equal
abPOA 1.5.7's `best_score` (`-b -1`) under four gap models (`test_scores_equal_abpoa`). abPOA's `-m 2` example,
graph AAAA and query TTTT, scores -4 in both (`test_extension_takes_abpoas_best_cell_not_the_empty_extension`).

The oracle's `PREFIX` rule changed with the kernel's in 7ae6684: `_oracle_between` now also lets `PREFIX` end on the
start row. Before, both charged an empty `PREFIX` read one node's deletion, so the oracle test could not see it;
`tests/test_kernel_graph_bugs.mojo` `test_prefix_empty_query_and_direct_edge` states the rule on its own (an empty
read scores 0; a read between two nodes joined by an edge scores 0 at least).

## The DP (`kernel.mojo`, `kernel_simd.mojo`)

`align_to_graph` is `align_between` over all nodes, from `SOURCE` to `SINK`, and `align_between` is
`Workspace.align` through a workspace of its own. Neither takes `band_max`; `Workspace.align` does (and `align_pinned`
passes it since aa104c2).
`Workspace.align(nodes, left, right, ...)` aligns to the nodes strictly between node `left` and node `right`, given
in topological order. Row 0 stands for `left`. A node with no predecessor among `nodes` (or `left`) follows row 0.
An end is a node with an edge to `right`, or, for `SINK`, a node with no successor among `nodes`. When there are no
nodes, or an edge runs from `left` to `right` (`_init_start_row` returns this as `direct`), row 0 can end the
alignment, all letters inserted. In `PREFIX` row 0 is an end in two more ways (7ae6684): with every letter inserted
when the band reaches the last letter, and, when `direct`, with every letter free (score 0).

Each row holds H and the two deletion states over its band, as 16- or 32-bit scalars with `V` sentinel cells on
each side. Insertions are computed by a prefix maximum across SIMD lanes (`_prefix_max`, `_up`, `_last`). A node
with one predecessor takes a fused path. A node with several takes each predecessor in turn, heaviest edge first and
the earlier edge among equals (`_heaviest_first`), and records which one won each cell. A row's memory goes back to
the pool once its last successor is computed. The traceback keeps one byte per cell, plus three predecessor choices
per cell at rows with several predecessors.

`Workspace._align` was one function of 612 lines; since f6550ef and 65c98b3 it is the row loop over these parts,
with the same outputs (gate) and 2% fewer instructions on shasta2's local assemblies (f6550ef's measurement):

- `_reset` sizes the workspace's arrays and builds the query profile; `_link_rows` lists each row's predecessor
  rows, heaviest edge first (`_heaviest_first`); `_init_start_row` fills row 0.
- `_band` gives a row's query positions, and `_claim` a pool slot for its scores.
- `_single_pred_row` is the fused path of a row with one predecessor. `_merge` (`_merge_pred_deletions`,
  `_merge_pred_diagonal`, `_merge_reduce`) takes the best of several predecessors per cell, and `_keep_choices`
  stores which one won.
- `_RowScan` (`begin`, `step`) finishes a row's cells a vector at a time for both arms: the insertions along the
  row, each cell's move, the row's best cell and, for `PREFIX`, its reach.
- `_End` (`kernel_simd.mojo`) holds the best end so far; `offer` takes a cell that beats it.
- `_release` returns the rows no successor still needs; `_traceback` walks back from the end.

The band covers only `GLOBAL`, `PREFIX` and `SUFFIX`, and only when `band_b >= 0`. Its reach is `b + f·m` letters
(`_reach`), at most `band_max` when that is not negative. `GLOBAL` covers that reach on each side of the
predecessors' best cells and of the diagonal the node's heaviest remaining path leaves (`Topology.remaining`).
`PREFIX` follows the best cells alone, and `SUFFIX` the diagonal alone. Two retries widen the band to
`2b + 10` and `2f`, uncapped:

- a `GLOBAL` or `SUFFIX` alignment whose band misses the end is aligned again;
- a `PREFIX` or `SUFFIX` alignment scoring under a third of `match·m` is aligned again once (`retry`), and the
  better result is kept.

`PREFIX` stops computing rows once no open row can reach the best end, counting a match for every letter still left.

The lane width depends on the scores. When every reachable score fits 16 bits (`_fits_16_bits`), 16-bit lanes are
used. When the band is narrow enough (`_rebased_fits`), 16-bit lanes are also used, with each row stored relative to
a base of its own (`base_of`, moved when the row's best passes `REBASE`, 1024). A predecessor's scores are moved to
the row's base as they are read (`_moved`). A rebased row wider than `REBASED_SPAN` (1025) gives up, and the
alignment is redone in 32-bit lanes.

Invariants:

- Unbanded, the 32-bit lanes called directly and one `Workspace` reused across every alignment of every graph give
  the oracle's score, and `row_of` is left all -1 (`test_kernel_scores_equal_a_plain_graph_dp`).
- A banded score never exceeds the oracle's, and with a band wider than the query it equals it (same test).
- Between two nodes, or between a node and an end, the score is the oracle's over those nodes
  (`test_alignment_between_two_nodes_equals_the_plain_dp`).
- On reads of about 2,500 letters whose scores pass 16 bits, rebased 16-bit rows score the same as 32-bit rows in
  the same band, and no more than the oracle (`test_long_alignments_in_rebased_16_bit_lanes`).
- `tests/test_kernel.mojo` covers 16- and 32-bit agreement, rows far apart in base, a large mismatch penalty, a
  capped band, a long deletion reaching the end, and `PREFIX`/`SUFFIX` placing partial reads.

### Traceback and ties

The traceback walks back from the best end and gives each query letter a node, or -1. Among equally good alignments
it takes the diagonal first, so gaps come first. Among equal gaps it follows KSW2's order: a deletion of the first
piece, then an insertion of it, then a deletion of the second piece, then an insertion of it. Among equal
predecessors it takes the heavier edge, and the earlier edge when weights are equal.

Invariants:

- Unbanded, the alignment the traceback gives scores exactly the DP's score in every mode and gap model, rescored
  from the scoring alone (`_rescored`). In a narrow band it scores at least what the DP claims
  (`test_traceback_scores_its_alignment_in_every_mode`). For `GLOBAL` under convex, affine and linear gaps, banded or
  not, it scores exactly the DP's score (`tests/test_kernel.mojo` `test_traceback_spells_its_score`, oracle
  `tests/checks.mojo` `rescored`).
- On a one-path graph each letter lands where karan's `Ties.KSW2` alignment puts it, under the same scoring as
  costs. Also checked with an N side branch beside every node, so every row takes the several-predecessor path
  (`test_single_path_alignment_takes_karans_ksw2_ties`).
- Of two equally good branches, the letter lands on the more-travelled one
  (`test_equal_moves_take_the_heavier_predecessor`).

`_traceback`'s insertion state never enters cell 0 of a row. Until 65c98b3 a branch there read whether the gap
extends from the scoring (`open > 0`) instead of the trace byte; the stage review (at b6413a9) found it unreached
in about 230,000 alignments (bands 0–3 and unbanded, all five modes), which is evidence, not proof. The branch is
now a `debug_assert(at > 0)`, which release builds (`-D ASSERT=none`) do not check.

## Topology (`topology.mojo`)

`Topology(graph)` holds `order` (Kahn's order through `Graph.node_order_into`: first in first out, the sources in
node order), `rank` (each node's place in it) and `remaining` (the length of each node's path along its heaviest
out-edges, ties to the longer path). `Topology(graph, allowed)` restricts `order` to the allowed nodes and computes
`remaining` through allowed nodes only (0 outside them), while `rank` stays the whole graph's. `compute`,
`compute_order`, `compute_allowed` and `recompute_remaining` redo this in place with caller-owned scratch.

Invariants: `order` is a permutation in which every edge points forward, and `rank` is its inverse. `remaining`
equals a recursive computation from the docstring's rule. The in-place versions equal fresh ones
(`test_topology_against_brute_force`; reuse across graphs also in `tests/test_topology_simd.mojo`).

## The graph (`graph.mojo`)

The graph is stored as flat arrays. Each node has a letter and a column. Each edge has a weight (the number of path
steps over it) and sits in lists of in- and out-edges in creation order. Each sequence's path is a list of nodes.

- `add` appends a sequence as new nodes, each in a column of its own.
- `fuse_nodes(name, seq, aligned)` places letter j on node `aligned[j]` if the bytes are equal. Otherwise it uses
  the node with that byte in `aligned[j]`'s column, making one if needed (`_lands`). An inserted letter (-1) gets a
  node in a column of its own.
- `add_twin_path` repeats an existing path, adding weight to its edges.
- `from_msa` makes one column per MSA column and one node per distinct letter in it. Each row's path runs through
  those nodes. Rows of unequal length, or fewer names than rows, raise.
- `msa` writes each path as a row over `column_order`: Kahn's order of the columns, taking of the ready columns the
  one made first (a min-heap of column ids, since 081dae3), so columns no path orders keep the order they were made
  in (`from_msa`'s: the MSA's).

Invariants, checked after every read joins (reads fused along alignments in all five modes, and twins), from the
paths alone: the nodes and the columns stay acyclic; each path spells its sequence and steps along edges; each
edge's weight counts the path steps over it; degrees are right; a column holds at most one node per letter; every
MSA row spells its sequence (`test_fused_graph_keeps_its_invariants`).

`from_msa(rows).msa()` keeps every input column (each column's letters by row) and the rows' sequences, in an order
every row reads left to right. When every pair of consecutive columns shares a row with letters in both, it returns
the rows themselves (`test_from_msa_then_msa_keeps_every_column`; also `tests/test_graph.mojo`
`test_from_msa_keeps_the_rows`). Since 081dae3 it also returns them when columns no row orders sit side by side
(`test_kernel_graph_bugs.mojo` `test_from_msa_then_msa_keeps_an_all_gap_column_in_place`,
`test_from_msa_then_msa_keeps_unlinked_columns_in_place`).

### Heaviest bundle

`heaviest_path(order)` is abPOA's heaviest bundle. Walking the nodes in reverse order, each node chooses its
heaviest candidate: an out-edge weighted by its paths, or the virtual sink, weighted by the paths that end at the
node. Among equal weights it prefers the heavier rest of the walk, and among full ties the later out-edge (abPOA's
`<=`). A node's score is its chosen weight plus its successor's score. The walk starts at the node where the most
paths start, ties to the higher score and then to the earlier node in `order`. The variants:

- `heaviest_path(order, members, spread)`: only `members` weigh edges, starts and ends. Without `spread`, no node
  when most members have none: a sequence of no letter is a path from the source straight to the sink, and where
  most are that no sequence is fewer edits from them all. Before, such members had no say, so one read of `T`
  beside eleven of no letter gave `T` (`test_empty_reads.mojo`, found in vg call's sites of 0 to 2 bases). With
  `spread` (reads fixed at one end) a member of no node says nothing.
- `heaviest_path_backward(order, members, spread)`: the mirror image, over in-edges.
- `heaviest_path_spanning(order, spanning, bounded)`: each edge weighs its paths times (paths + 1), plus its
  spanning paths. A node's end weighs (paths + 1) + 1 for each spanning path that ends there. Starts come from the
  spanning paths only. With `bounded`, edges into nodes from which no end is reachable weigh 0. No node when most
  of the spanning paths have none.
- `_spread_vote` (a module function): with `spread > 0`, the head is the median start of the run of `spread` nodes
  along the walk that holds the most starts (ties to the heavier walk).
- `heaviest_path_into`: `heaviest_path(order)` with caller-owned scratch, reset on every call.

Invariants: every variant equals a recursive brute force over the graph, which uses no topological order and counts
edge weights from the paths. Where the rule allows several heads, any of them is accepted, and the rest of the walk
must match. `heaviest_path_into` with reused scratch equals `heaviest_path` across graphs of every size
(`test_heaviest_paths_follow_the_brute_force_bundle`; also `tests/test_topology_simd.mojo`). Given a partial order
after a full one, it equals `heaviest_path` on that order
(`test_kernel_graph_bugs.mojo` `test_heaviest_path_into_a_partial_order_ignores_old_scratch`). `heaviest_path`
spells abPOA 1.5.7's consensus of 24 random MSAs (`test_heaviest_paths_agree_with_abpoas_consensus`).
`heaviest_path_spanning` past 32-bit weights: `tests/test_graph.mojo` `test_heaviest_path_spanning_counts_past_32_bits`.

## CIGAR walkers (`cigar.mojo`)

`cigar_runs` parses a CIGAR into ops and lengths, and raises on an op without a length or a trailing length.
`pairing_from_cigar` and `append_pairing_from_cigar` give each query letter its reference letter (-1 for an
insertion). `query_at` gives each reference letter the query letter it stands before, and `haplotype_at` does the
reverse. The walkers take karan's CIGARs alone: `=`, `X`, `M`, `I` and `D`, each with its length. This contract is
stated in `append_pairing_from_cigar`'s docstring. The walkers do not check it: any other op is read as consuming
both sequences, and an op without a length counts as one. Every caller passes karan's `cigar`, which holds only
`=`, `X`, `I` and `D`, always with lengths. A CIGAR from elsewhere should go through `cigar_runs` first.

Invariant: for =, X, I and D, the walkers equal the SAM rules applied column by column to random alignments
(`test_cigar_walkers_against_the_columns`), and equal karan's own gapped rows
(`test_cigar_walkers_agree_with_karans_rows`). Also `tests/test_cigar.mojo`.

## Guide order (`order.mojo`)

`guide_order(seqs, k=19, w=10, threads)` first checks k (1..31) and w (1 or more), whatever the number of reads
(6e5f261; with one or two reads it returned before `_minimizer_keys` could refuse them). It keys each sequence by the
2-bit forward k-mers at its sporos minimizer positions, as a sorted multiset (`_minimizer_keys`; a sequence of
k + w − 1 letters, one full window, has its minimizer since 779706f). It scores each pair by multiset
Jaccard similarity. The most similar pair goes first, then repeatedly the sequence with the highest summed
similarity to those already placed. Ties, and the order within the first pair, are decided by the sequences
themselves (`_before`: longer first, then letter order), so the order does not depend on input order. Keys and
similarities are computed in parallel from 8 and 16 sequences; a worker's failed key is recomputed serially.

Since b643c85 the reads are ranked once by content (`_ranks`: each read's place in `_before`'s order, found by
binary insertion, identical reads sharing a place), and every tie compares two ranks. Before, each tie compared two
reads letter by letter, and reads of one locus share long beginnings. The order is the same (gate);
`tests/test_order_clusters.mojo` `test_ranks_are_the_content_order` checks `ranks[i] < ranks[j]` against `_before`.

Invariant: the result is a permutation, shuffling the input gives the same sequences in the same order, and an
identical pair goes first (`test_guide_order_is_a_permutation_independent_of_input_order`; parallel against serial
in `tests/test_order_clusters.mojo`).

## Tracing (`trace.mojo`)

`Trace()` reads `PLEGMA_TRACE` when it is made: comma-separated topic names (`poa`, `pins`, `polish`, `clustered`,
`phased`, `reference`), spaces around them ignored. `all` or `1` turns on every topic; unknown names are ignored.
A `Trace()` is made once per call of the traced functions (13 places in `plegma/`), so a pinned read makes three
(`align_pinned`, `pins_with_index`, `_pins_from_chain`), or one when its pins were prefetched. `line[W: Writable]`
writes `plegma[topic] message` to stderr in one write, and only when the topic is on. Messages are t-strings, so
they are formatted only when tracing (7e99e1e); longer messages are built inside `if trace.on(...)`.

Invariant: the topics match the module docstring's list (`test_trace_topics_from_the_environment`).

The stage review measured `Trace()` at about 25 ns unset and 1.1 µs with 300 extra environment variables (getenv
scans the environment). Those numbers are from `docs/design/pins_reference.md`'s review and were not re-run.

## Known limitations

1. N scores as a mismatch against every letter, where abPOA 1.5.7 scores N 0 against anything, so scores and
   alignments differ from abPOA on reads with N. `test_n_matches_nothing` records it (12 here, 16 in abPOA).
2. The `EXTENSION` docstring says "as far as it pays". The empty extension is not offered and the best can be below
   0, as in abPOA `-m 2`, so the behaviour is right and the docstring is loose.
   `test_extension_takes_abpoas_best_cell_not_the_empty_extension` (TTTT on AAAA scores -4).

## Fixed since the review

Items 1–3 and 5–6 have a regression test in `tests/test_kernel_graph_bugs.mojo` that failed on c7b17d8. Items 1–4
are in 24ec422. Items 7–9 are the second review's (2026-12-06); each test failed at e7a04f3.

1. `heaviest_path_into` kept `score` and `next` from an earlier call for nodes outside a partial `order`, and walked
   off on them (latent: every caller passes a full order). Both are now reset on every call.
   `test_heaviest_path_into_a_partial_order_ignores_old_scratch`.
2. The kernel read U as T (`encode_base`), while `fuse_nodes` compares bytes, `base_code` (seeds, polishing) reads U
   as no base, and the C API makes it N. U is now another letter everywhere: `encode_base` and `encode_into` map it
   to 4. The seeds still read U as no base where minimap2 reads it as T; under the DNA-only contract that is
   intended. `test_a_letter_the_kernel_matches_lands_on_its_node`, and `test_alphabet_codes_every_byte`.
3. `_minimizer_keys` at k = 32 shifted a `UInt64` by 64, which is undefined. k outside 1..31 now raises.
   `test_guide_order_refuses_k_past_31`.
4. The CIGAR walkers read S, H, N and P as consuming both sequences, and an op without a length as one. The
   contract (karan's CIGARs alone) is now stated in `append_pairing_from_cigar`'s docstring; the code is unchanged,
   so there is no regression test.
5. 779706f. `_minimizer_keys` returned no keys below k + w letters (29 at the defaults), although k + w − 1 letters
   hold a full window, so reads of 19–28 letters had similarity 0 to everything in the guide order and two identical
   28-letter reads were not placed first. It gives keys from k + w − 1 letters now.
   `test_one_full_window_has_a_minimizer`, `test_guide_order_puts_identical_short_reads_first`.
6. 081dae3. `column_order` took ready columns first in, first out, so `from_msa(rows).msa()` moved columns no row
   orders: `AC-G`/`AC-G` came back as `A-CG`/`A-CG`, and `AC-`/`--G` as `A-C`/`-G-`, and `plegma poa -i` could
   reorder its input MSA's columns. Of the ready columns the first made goes first now. The gate saw the region runs
   and every consensus unchanged; 527 of `golden.py`'s MSAs (`-r 1`) moved, each the same rows with the same columns
   in another order. `test_from_msa_then_msa_keeps_an_all_gap_column_in_place`,
   `test_from_msa_then_msa_keeps_unlinked_columns_in_place`.
7. a6a25f2. `reverse_complement` turned U (either case) into A, though U is no base anywhere else; only reads holding
   U under `strand` met it. It leaves U as it is. `tests/test_alphabet.mojo`
   `test_reverse_complement_keeps_u_unconverted`.
8. 6e5f261. `guide_order` with one or two reads returned before k and w were checked, so k = 0 or w = 0 passed
   silently there. Both are checked first. `tests/test_order_clusters.mojo`
   `test_guide_order_validates_k_and_w_on_small_inputs`.
9. 7ae6684. In `PREFIX` the start row was no end unless there were no nodes: an empty read against a graph was
   charged one node's deletion, and a read between two nodes joined by an edge scored below 0 where leaving every
   letter free scores 0. The start row is an end now (see "Scoring and modes"), and the oracle `_oracle_between`
   was given the same rule in the same commit, since it had the same gap. The gate moved no golden output and no
   captured region. `test_prefix_empty_query_and_direct_edge`; the commit also added
   `test_prefix_rebased_16bit_matches_32bit_under_high_match_score` (rebased 16-bit rows against 32-bit rows in
   `PREFIX` at a match score of 110).
10. 2842831. Rebased 16-bit `_align` now checks `_rebased_span_fits(scoring, span + V)` per row (falling back to 32-bit
    lanes when SIMD padding would overflow 16-bit index/letter offsets), and `_RowScan.step` clamps `PREFIX` stopping's
    `value - self.letters_on` at `_neg` to prevent Int16 underflow wrapping positive. Gate identical.
    `test_rebased_16bit_fallback_when_padded_span_exceeds_limit_and_prefix_underflow`.
