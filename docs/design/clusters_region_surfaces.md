# Several consensus sequences, diploid regions, and the surfaces

The stages as the code stands on 2026-12-06, at be10f2a (354b75d holds the fixes to row widths, hap labels, the
length guard and three clusters; 811e90b the CLI's letters; 208d6d9 strand in clustered and phased; 1be02c3,
1c199c7, e788541 and 47efdf3 the second review's fixes; 7582f6e and b030b42 the splits of `cluster_rows`,
`clustered_consensus` and `phased_consensus` and the CLI's and C API's cleanups, outputs identical by the gate). For
each stage: what it does, the invariant it must keep, and the test that checks it.

Tests:

- `tests/test_verify_clusters_region.mojo`: oracles written in the test (a partition check, an edit-distance DP, a
  CIGAR replay, the placement cost recomputed from the scoring, a two-piece Gotoh DP for the cheapest cost, an
  exact binomial tail by `lgamma`).
- `tests/test_region_bugs.mojo`: one regression test per defect the stage review found; each failed before its fix.
- `tests/test_clusters_bugs.mojo` (7 tests) and `tests/test_runs_bugs.mojo` (2): the second review's regression
  tests; each failed at e7a04f3.
- `tests/test_cover_clusters.mojo` (19 tests) and `python/test_cover_surfaces.py` (19; f015751): blocks no check
  ran, each reached with an input whose outcome is known beforehand (reads drawn from haplotypes written in the
  test, a CIGAR replayed, a batch against the single calls, one thread against four, the C API against the command
  line, a trace line against the result it describes).
- `python/test_surfaces.py` (run by `pixi run test-python`, with `test_cover_surfaces.py`): the CLI, the C API
  through raw ctypes, and `python/plegma.py` against each other and against oracles.
- Older unit tests: `tests/test_clustered.mojo`, `tests/test_region.mojo`, `tests/test_order_clusters.mojo`,
  `tests/test_parallel_scratch.mojo`, `python/test_plegma.py`.

The stage review's reproducers were not kept. The defects they held are fixed (below, each with its regression
test) or listed under "Known limitations" with the input that shows them. (The docstrings of
`tests/test_cover_clusters.mojo`, `tests/test_cover_poa_polish.mojo` and `python/test_cover_surfaces.py` still name
the second review's `tests/repro_clusters.mojo` and `tests/repro_poa_polish.mojo`, which are not in the tree; what
they held is in the `_bugs` files.)

## `cluster_rows` (`plegma/clusters.mojo`)

It takes the rows of an MSA: `ACGT-`, and `.` (`MISSING`) where a read anchored at one end has no letter.

- With no rows, or `max_clusters < 2`, it returns one cluster of every row (`[[]]` for no rows).
- Rows of another width than row 0 raise ("not one MSA"). The check runs after that early return.
- A column is heterozygous when its second commonest letter is held by at least
  `floor = max(1, Int(min_freq n + 0.999999))` rows. `MISSING` counts for nothing. A column where neither of the two
  letters is a gap weighs `SUBSTITUTION_WEIGHT` (3); one with a gap weighs 1.
- Over those columns it runs k-modes:
  - only the rows with the fewest `MISSING` letters at those columns may start a mode (`_whole`, since 1be02c3). A
    row with more is nearer every other for what it lacks, and one lacking every column is at distance 0 from all;
  - the first mode is the one of those rows with the least summed distance to all rows (`_first_mode`);
  - each next mode is the one of those rows furthest from the modes so far, its distance times the number of rows
    identical to it over these columns (`_modes`);
  - each row joins its nearest mode, and each mode becomes its rows' commonest letter per column. This repeats until
    no row moves, for at most `MAX_ROUNDS` (50) rounds (`_k_modes`).
- A cluster under the floor joins its nearest large one. The clusters come out in order of their first rows.
- With no heterozygous column, fewer than two modes or fewer than two large clusters, it returns one cluster.
- With `threads > 1`, `n >= 32` and 4 or more columns, the all-pairs distances are computed in parallel.
- The function is its steps since 7582f6e: `_het_columns`, `_whole`, `_first_mode`, `_modes`, `_k_modes`. b030b42
  computes each pair's distance once for both rows and keeps each row's distance to the modes so far as modes are
  added, where both were recomputed; the clusters are the same (gate).

Invariants and tests:

- The output partitions rows 0..n-1. Each cluster is ascending and non-empty, the clusters are in order of first
  row, and there are at most max(1, max_clusters). The result is the same for any `threads`.
  `test_cluster_rows_partitions_random_msas`: 20 random MSAs × max_clusters 0–4 × five `min_freq` values, and
  threads 1 against 4. Also `test_order_clusters.mojo::test_cluster_rows_parallel_matches_serial`.
- Groups well apart are recovered exactly, and a group under the floor is merged:
  `test_cluster_rows_recovers_planted_groups`. Rows apart only at `MISSING` letters stay one cluster:
  `test_cluster_rows_missing_letters_split_nothing`.
- Rows of unequal width raise: `test_region_bugs.mojo::test_f_cluster_rows_refuses_rows_of_another_width`.
- A row `MISSING` at every heterozygous column changes no split:
  `test_clusters_bugs.mojo::test_a_row_missing_at_every_heterozygous_column_undoes_the_split`, and through
  `clustered_consensus`, `test_one_short_read_at_one_end_undoes_the_split_of_one_sided_reads` and
  `test_one_empty_read_at_one_end_undoes_the_split_of_one_sided_reads`.

## `clustered_consensus` (`plegma/clustered.mojo`)

It checks `options` (`ConsensusOptions.check`), `max_clusters >= 1`, `0 <= min_freq <= 1`, and the anchor and strand
counts (`consensus._check`).

Under `options.poa.strand` (Mojo only; `plegma_options` has no strand field), since 208d6d9, it first turns every
spanning read to the longest spanning read's strand (`placement._oriented`): a read's reverse complement is taken
where it is nearer the longest by unit edit distance, and its `strands` entry (0 or 1) is swapped. One-sided reads
stay as given, as `poa`'s strand check leaves them. The rest runs with the strand check off, so the moving rounds and
the placements see every read on one strand. `Placement.reversed` records which reads were turned (the CIGAR is the
reverse complement's). `phased_consensus` does the same.

1. **First split** (`_first_split`). The builders are the reads not `INSIDE` (every read, as `BOTH`, when all are
   `INSIDE`). With `max_clusters >= 2` and two or more spanning builders, the spanning reads get a POA
   (`options.poa`) and its MSA rows are split by `cluster_rows`. With none spanning and every builder on one side,
   that side's reads are split, with `MISSING` past each one's far end.
2. **Each cluster's consensus** (`_made`, `placement._consensus_of`): made as `consensus` makes one. Where its two
   sides were not joined, the longer side is kept and `joined` is False. Clusters run in parallel when
   `threads > 1`, each with `threads // workers` threads.
3. **Moving rounds**, up to `MAX_REFINEMENTS` (4): each builder read moves to the consensus it aligns to more
   cheaply at `MOVING_COSTS` (`_assign_builders`, one read by `_assign_builder_read`; one-sided reads in `PREFIX` or
   `SUFFIX` against the consensus sequences cut to a common end, `_cut`). Clusters whose telling reads fall under
   the floor are dropped. After the last round a dropped cluster's reads join their nearest cluster
   (`_place_dropped`).
4. **Merges** (`_reconcile_and_merge_pairs`, then `_compact_clusters`). Two clusters become one when:
   - their consensus sequences are equal;
   - they differ by one unit (2 to 6 letters, not all one letter) of a tandem repeat and the smaller holds under
     `MIN_UNIT_SPLIT_FREQ` (0.3) of the telling reads;
   - without a model, they differ only by single letters in runs of `noise_run` or more
     (`runs._apart_by_runs_alone`, below);
   - with a model, they differ only by run lengths (`runs._run_pairs`) and the model does not find two lengths
     `two_lengths_db` better (`_two_lengths_from`).
5. **Placement** (`placement._placed`): every read, `INSIDE` ones included, is aligned to a consensus with karan,
   `Ties.LEFT`, in the mode its anchor gives (`GLOBAL`, `PREFIX`, `SUFFIX`, `INFIX`). A read the clustering assigned
   keeps its cluster; any other read goes to the cheapest consensus, with `margin` the cost gap to the next. The
   costs are `alignment_costs`: twice the scores, so a mismatch costs 2 (mismatch + match) and a gap of k letters
   2 open + k (2 extend + match). It is two-piece when `Scoring.convex()` (both openings positive) and
   2 extend2 + match > 0; otherwise affine on the first piece.

Threads: the moving rounds, the dropped reads and the placements run in parallel over reads, one karan `Aligner` per
worker. A read whose alignment raises in a worker is aligned again on the caller's aligner, so the error, if it
recurs, is raised there. `clustered_consensus_batch` runs loci in parallel the same way.

`clustered.mojo` imports `Clustered`, `alignment_costs` and the placement helpers from `placement.mojo`, so
`from plegma.clustered import Clustered` works (the C API uses it). It does not re-export `phased_consensus`.

### Runs two consensus sequences differ by (`plegma/runs.mojo`)

`_apart_by_runs_alone(a, b, noise_run)` says whether two sequences differ only by letters added to or dropped from
runs of one letter at least `noise_run` long. Their unit-cost alignment decides (`Ties.LEFT`). Since 1c199c7:

- The pair is aligned in content order (`order._before`; `_runs_alone` does the work), so the answer is the same
  for a pair and its swap. Aligned as given, AACAC against ACAACC was apart by runs alone and ACAACC against AACAC
  was not, so whether two clusters joined could turn on which came first.
- The letters one sequence lacks must leave a run behind (`_run_gap`: `noise_run − 1` letters, and one at least). At
  `noise_run` 1 a run that went altogether counted (CAT against CT) while the same run coming did not.
- With a model, `_pair_runs` pairs two runs only when the shorter holds two letters at least, since a homopolymer
  model reads no length under 2. Before, at `noise_run` 2, T against TTT was a run pair, the two-lengths test
  could not tell 1 from 3, and the two clusters joined.

Tests: `test_runs_bugs.mojo::test_apart_by_runs_alone_is_the_same_for_a_pair_and_its_swap` (every pair of sequences
of A and C up to 8 letters at `noise_run` 2, up to 10 at 3),
`test_apart_by_runs_alone_at_noise_run_1_treats_a_run_dropped_and_a_run_added_alike`, and
`test_clusters_bugs.mojo::test_one_letter_against_a_run_joins_the_clusters_at_noise_run_2_with_a_model`. Also
`test_cover_poa_polish.mojo`: `test_apart_by_runs_alone_matches_the_run_length_encodings`,
`test_run_pairs_reproduce_the_other_sequence`, `test_run_at_counts_the_run_from_any_letter_of_it`,
`test_best_shared_length_searches_only_the_models_lengths`, `test_two_lengths_need_two_reads_and_a_letter`. The
default `noise_run` is 3, where none of the three defects shows; the gate moved nothing.

Invariants and tests:

- Members cover every read exactly once, and `placements[r].cluster` names the cluster holding r. Each CIGAR,
  replayed, spells its read whole against its cluster's consensus (`=` letters equal, `X` letters differ), ending at
  both sequences' ends. Its cost equals the scoring applied to that CIGAR and equals the cheapest global cost by an
  independent Gotoh DP with one gap state per piece and direction. On simulated diploid reads each consensus equals
  its haplotype (0 edits; at most 1 under affine or linear scoring), and each read sits in its haplotype's cluster.
  - `test_clustered_two_haplotypes_against_the_oracles`: unpinned, and pinned on 4 threads.
  - `test_clustered_affine_and_linear_scoring`: `open2 = 0` and `open1 = 0`.
  - `test_clustered_three_haplotypes_max_clusters_3`: three haplotypes give three clusters, one per haplotype; two
    haplotypes at max_clusters 3 give two.
  - `ClusteredInvariants.test_two_haplotypes`, `test_three_haplotypes_max_clusters_3` and
    `test_affine_and_linear_costs` in `python/test_surfaces.py`: the same through the C API, except that the cost is
    checked against its CIGAR only, not against the cheapest-cost DP.
- The result does not depend on `threads` or on scratch reuse:
  `test_parallel_scratch.mojo::test_clustered_and_phased_parallel_and_scratch_bit_exact`.
- The homopolymer-model paths (merges by run length, two lengths) are checked by `tests/test_clustered.mojo` with toy
  models (`test_homopolymer_lengths_far_apart_stay_two`, `test_runs_longer_than_the_model_keep_their_length`,
  `test_run_repair_of_two_haplotypes_lengthens_no_run_twice`), not by the oracle file.
- `tests/test_cover_clusters.mojo` covers the rarer branches against known haplotypes: a cluster dropped in a moving
  round (`test_a_cluster_dropped_in_a_moving_round_leaves_the_others`,
  `test_reads_of_a_cluster_dropped_in_the_last_round_join_their_nearest`), the merges
  (`test_clusters_apart_by_single_letters_in_runs_are_one_without_a_model`,
  `test_two_of_three_clusters_join_and_the_third_stays`), reads all `INSIDE`
  (`test_clustered_reads_all_inside_build_as_spanning`), the strand
  (`test_strand_turns_reads_to_the_longest_spanning_reads_strand`), a failed worker
  (`test_a_failed_worker_raises_what_one_thread_raises`) and the batch calls
  (`test_clustered_batch_is_the_single_calls`, `test_phased_batch_is_the_single_calls`).

## `phased_consensus` (`plegma/phased.mojo`)

Labels are 0, 1 or -1, and anything else raises. Each haplotype is made from its labelled, non-`INSIDE` reads
(`_build_pair`; the two in parallel when `threads > 1`). With no labelled read, both haplotypes are made from the
unlabelled reads. When only one haplotype has labelled reads and there are unlabelled ones, the other starts as the
unlabelled reads' consensus (e788541); if no unlabelled read then goes to it, it is the labelled one's copy, as it
is with no unlabelled read at all (no check runs that arm). The unlabelled reads are sorted by `_sides`
(`_spell_all_builders`, `_vote_by_sites`): each goes to the haplotype whose letters it carries where the two
consensus sequences differ (`_differences`), to both where it covers no difference, or to neither. Each haplotype
that gained reads is made again. With a model, each run the two differ by takes one length from both haplotypes'
reads together, unless their own lengths score `two_lengths_db` better (`_reconcile_phased_runs`). It always returns
two consensus sequences. Labelled reads are placed on their label; unlabelled ones go to the cheaper consensus.

Before e788541 a haplotype without labelled reads started as the labelled one's copy. The two then differed
nowhere, every unlabelled read went to both, and the labelled haplotype was made again from all of them: three
reads labelled 0 from haplotype A and six unlabelled reads from haplotype B gave B twice.

Invariants and tests:

- As for `clustered_consensus`. On 12 labelled and 4 unlabelled simulated reads, each consensus is its haplotype
  exactly and each labelled read is placed on its label: `test_phased_against_the_oracles`, and
  `ClusteredInvariants.test_phased` (C API).
- A label outside 0, 1, -1 is an error through the C API: `CApiEdges.test_bad_arguments_are_errors`; in Mojo,
  `test_cover_clusters.mojo::test_phased_checks_the_label_count_and_values`.
- A haplotype without labels is its unlabelled reads' consensus, and the labelled one keeps its own:
  `test_clusters_bugs.mojo::test_phased_labelled_haplotype_outnumbered_by_unlabelled_reads_keeps_its_consensus`,
  `test_phased_region_loses_a_thinly_labelled_haplotype_to_the_unlabelled_reads` (the same through `phased_region`,
  which adds the unlabelled reads when a haplotype has fewer than 8 labelled), and
  `test_cover_clusters.mojo::test_phased_haplotype_0_without_labels_is_its_unlabelled_reads`.

## `phased_region` (`plegma/region.mojo`)

It takes phase set `phase_set`'s non-empty reads labelled 1, then those labelled 2 (only spanning ones with
`spanning_only`). Other labels are not taken. When either haplotype has fewer than `MIN_LABELLED_PER_HAP` (8)
labelled reads, it adds every unlabelled (`haps == 0`) read, from any phase set, that is not `INSIDE`, is shorter
than `MAX_READ_SEGMENT` (50,000) and, with `spanning_only`, spans. It calls `phased_consensus` at
`PHASED_TWO_LENGTHS_DB` (5). `reads` lists the reads taken and `labelled` counts the labelled ones. It makes nothing
when no read is labelled or any labelled read is 50,000 letters or longer.

- **Invariant.** `reads` is exactly the labelled reads in that order, then the unlabelled reads: never another phase
  set's labelled reads, never `INSIDE` unlabelled ones. There is one placement per read, each on its label (the
  unlabelled ones on the haplotype they carry), and each consensus is its haplotype:
  `test_phased_region_takes_the_reads_its_rules_say`. Also `test_region.mojo`'s
  `test_phased_region_tops_up_thin_haplotypes_with_unlabelled_reads`.

## `clustered_region` (`plegma/region.mojo`)

It takes the non-empty spanning (`BOTH`) reads and makes nothing when there are none or any of them is
`MAX_READ_SEGMENT` (50,000) letters or longer. It calls `clustered_consensus` at `CLUSTERED_TWO_LENGTHS_DB` (18).
The two rules below run only when that call gives exactly two clusters; at `max_clusters = 3` a three-cluster call is
kept as it is.

- **Thin check** (`_thin_unheld`). It runs when `max_clusters > 1` and `MIN_HAP_READS / n > min_freq`. When a
  cluster has fewer than `MIN_HAP_READS` (2) mapped reads, the mapped reads over one end that are not placed vote:
  each for the consensus it fits better by `AMBIGUITY_MARGIN` (24), by karan's prefix or suffix distance at
  `_pick_costs` (`_pick_consensus`). Votes from reads labelled 1 or 2, in the phase set with the most such votes,
  are counted by label. A cluster stands (`_thin_stands`) when the labels split the clusters onto two haplotypes
  (`_labels_split`, `LABEL_SHARE` 0.8), or else when the binomial test at `FOREIGN_COPY_ALPHA` (1e-3) does not reject
  even haplotypes. A cluster that does not stand sends the spanning reads to be clustered again at a floor of
  `MIN_HAP_READS` reads.
- **Pick costs** (`_pick_costs`): the scoring's penalties as karan costs, not doubled. Two-piece when
  `Scoring.convex()`, otherwise affine on the first piece (linear when `open1` is 0 too). The second consensus is
  pruned when its forced overflow gap, `Scoring.gap(k)`, alone passes the margin.
- **Binomial tail** (`_binomial_upper_tail`): one minus the terms below k, each carried as a logarithm; 0 for
  k past n at any p (1be02c3: at p = 1 it returned 1; no caller passes a p other than 1/2).
- **Thin polish** (`_polish_thin`). A two-cluster call whose smaller cluster has fewer than `THIN_SPAN_POLISH_MAX`
  (10) reads, outside a `homopolymer` region, is made again with `phased_consensus`. The two clusters' reads keep
  their labels, and the reads over one end each take the consensus they fit by the margin. The new call replaces the
  old only when such reads fit each consensus and both new clusters have reads.

Invariants and tests:

- With no thin cluster and no polish, `reads` is exactly the spanning reads and the clusters are the haplotypes:
  `test_clustered_region_two_haplotypes`.
- After a polish that ran (reads grew), every spanning read is still present, every read sits with the haplotype it
  was drawn from, and both consensus sequences are the haplotypes:
  `test_clustered_region_thin_polish_keeps_both_haplotypes`.
- At `max_clusters = 3` with three haplotypes and reads over an end, all 18 spanning reads stay in `reads`:
  `test_region_bugs.mojo::test_g_three_clusters_keep_every_spanning_read`.
- The length rule holds for any read, in any order: `test_k_a_long_read_makes_no_consensus_in_any_position`.
- Only labels 1 and 2 count: `test_h_a_hap_label_past_2_counts_for_the_other_cluster`.
- The pick costs equal `Scoring.gap(k)`: at convex scoring, `test_pick_costs_are_the_scoring_when_convex`; at affine
  scoring, `test_c_pick_costs_follow_the_scoring_when_affine`. Affine scoring with `extend2 = 0`, which `check()`
  accepts, runs: `test_c_affine_scoring_with_extend2_zero_raises_in_the_thin_check`.
- `_binomial_upper_tail` is exact to 1e-9 for n ≤ 1000 (`test_binomial_tail_is_exact_below_1000`) and to 1e-6 for
  n 1000–1100, where `_thin_stands(1, 550, 550)` holds (`test_j_thin_stands_even_votes_past_1074_reads`). At the
  ends of p: `test_clusters_bugs.mojo::test_binomial_tail_at_p_1_is_0_past_n`,
  `test_cover_clusters.mojo::test_binomial_tail_at_the_ends_of_p`.
- `test_cover_clusters.mojo::test_phased_region_makes_nothing_without_labelled_reads_or_past_the_length` and
  `test_thin_rules_read_a_letter_that_is_not_acgt_as_no_letter`.
- `test_region.mojo` covers the rules on fixed cases: `test_region_thin_rules`,
  `test_clustered_region_a_lone_read_no_flank_bears_out_is_clustered_again`, `test_thin_cluster_needs_its_share`,
  `test_polish_needs_both_consensuses`, `test_pick_consensus_length_order_symmetry`.

## Surfaces

### CLI (`cli/`)

- `plegma poa` runs `poa_with_scratch` with abPOA's flags. With `-r 0` or `-r 2`, `-d 1` and `-a 0`, or with
  one-sided reads, it writes `plegma.consensus`'s polished consensus (`polished`).
- `-d N` does not call `clustered_consensus`. It runs `cluster_rows` on the MSA rows, then takes each cluster's
  heaviest path, polished against the cluster's reads. Each header lists the cluster's records. `-d` and `-a` refuse
  reads anchored at one end. The CLI has no phased mode.
- Records are upper-cased (`records.upper`). For `plegma poa`, any letter other than A, C, G and T then becomes N
  (`records.acgt_or_n`, since 811e90b), as the C API reads it; `plegma ref` keeps its letters (a reference's IUPAC
  codes). Test: `Letters.test_non_acgt_letters_read_alike`.
- Each record's header gives its `anchor=` and `strand=` tags (`records._headers`). A FASTA header is a line that
  starts with `>`, as sporos reads it (47efdf3): a `>` after a space is sequence. Before, `_headers` counted it as
  a header, and every later record took the tags of the header before its own. Test:
  `python/test_cover_surfaces.py` `CliRuns.test_a_header_starts_its_line`; FASTQ with blank lines and CRLF:
  `test_header_tags_in_fastq_with_blank_lines_and_crlf`.
- `plegma_cli.mojo` is `_poa` and `_ref` (the two commands), `_write` (the outputs `-r` asks for, with
  `_write_clustered_fasta` for `-d` and `_write_gfa_output`), `_run` (one file) and `_main` (`-l`'s files over the
  threads, `run_file`). b030b42 split the writers out; the golden outputs are identical.
- `plegma ref` (`_ref`) aligns every record to the first at minimap2's asm5 scores as costs (`on_reference`, `-F`
  flanks), falling back to pgrealign's costs, and builds the graph from the MSA. `test_surfaces.py` does not run it.
- Tests: `SurfacesAgree.test_cli_flags` (`--version`, `-h`, `-v` to stderr only, bad values exit 1 with
  `plegma: ...`), `test_threads_and_batch_are_bit_exact` (`-t 4`, `--batch 4`, both, and the C API at threads 4
  and batch 4), `test_cli_d_writes_a_partition` (a partition in order of first read; each consensus its haplotype)
  and `test_min_cover_one_sided` (`-c` against `min_cover`). `python/test_cover_surfaces.py`: `CliOptions`
  (`test_malformed_options_say_what_is_wrong`, `test_no_input_file_prints_the_usage`,
  `test_S_pins_again_after_N`) and `CliRuns` (`test_listed_files_on_several_threads`,
  `test_a_listed_file_that_fails_fails_the_run`, `test_a_file_without_records`,
  `test_a_cluster_of_a_starting_msas_rows_alone`, `test_a_read_turned_by_s_is_on_the_other_strand_for_the_model`),
  each against the C API or the output it must equal.

### C API (`capi/plegma_capi.mojo`, `capi/plegma.h`, `capi/plegma.hpp`)

- `plegma_options` is read only up to its `size`; fields past it take the defaults (`_Options`). A size under 4 or
  over 4096 is an error. Test: `CApiEdges.test_a_short_options_struct_takes_defaults_past_its_size`.
- `plegma_options` (`84` bytes in 0.5.0) appends `strand`, `order` (`PLEGMA_ORDER_*`) and `mode` (`PLEGMA_MODE_*`),
  with `plegma_options_init_sized(o, s)` writing `min(s, 84)` bytes and nothing under 4
  (`CApiEdges.test_init_sized_writes_only_its_size`; `test_capi.cpp` verifies 64/68/72-byte struct compatibility).
- `plegma.h` defines `plegma_options_init(o)` as `plegma_options_init_sized(o, sizeof(plegma_options))`. The exported
  `plegma_options_init` symbol, which only binaries built against an older `plegma.h` call, writes 64 bytes, the
  struct of 0.3 and before. Test: `OptionsInit.test_the_bare_init_symbol_writes_only_an_older_callers_64_bytes` (64-
  and 68-byte callers). The C++ header's `Options()` calls `init_sized(sizeof)`.
- `band_f`, `two_lengths_db` (in `plegma_options`) and `min_freq` (an argument of the clustered calls) are C floats.
  The library reads each as the decimal with the fewest places, up to 9, that rounds to that float (`_decimal`), so
  0.01 is 0.01 as `plegma poa -f 0.01` reads it. Tests: `FloatOptions`'s
  `test_band_f_reaches_the_library_as_the_cli_reads_it`, `test_band_f_at_the_default_band` and
  `test_min_freq_reaches_the_library_as_the_cli_reads_it`. No test covers `two_lengths_db`.
- Read letters: A, C, G and T in either case are taken; any other byte becomes N (`_letter`).
- Batch calls: a null `results` does nothing; null `loci`, bad options or missing haplotypes give an error result
  per locus (`CApiEdges.test_batch_edges`). Bad `max_clusters`, `min_freq` or haplotype labels give error results
  (`CApiEdges.test_bad_arguments_are_errors`).
- A model loads from a file, parses from text and agrees with `plegma poa -H`
  (`SurfacesAgree.test_model_load_parse_and_cli`).
- The three batch calls share one dispatcher (`_run_batch`).
- 0.5.0 adds `plegma_msa*`, `plegma_gfa*` (via `plegma/gfa.mojo`), `plegma_ref_msa` (`on_reference`, optional flank
  pair), and `plegma_result_{joined,margin,reversed}` across `capi/plegma.h`, `capi/plegma.hpp`, and
  `python/plegma.py`, plus `capi/plegmaConfigVersion.cmake` and `pyproject.toml`.
- `python/test_cover_surfaces.py`: `CApiArguments` (null and missing arguments, a read without letters, a result
  asked past its parts), `CApiModelAndScratch` (the single and batch calls with a model and a reused scratch),
  `CApiBatchLoci` (empty and broken loci among good ones, on 1 and 4 threads) and `Traces` (the clustered and phased
  trace lines against the result they describe).
- **Threads.** A call is re-entrant, and several application threads may call at once, each with any `threads`.
  Until karan 6df18c3 two such callers with `threads > 1` each could hang or crash (found 2026-12-06): with
  /mnt/sdb/plegma-bench/widen/concurrent_callers.py, one caller with 4 threads and four callers with 1 thread
  each finished, and two callers with 2 threads each left one caller hung. The cause was the runtime's
  `parallelize` entered from two foreign threads at once; karan's `spread` now starts its own threads. Test:
  `ConcurrentCallers.test_callers_at_once_each_with_threads_finish` in `python/test_surfaces.py` (2 callers with 2
  threads, clustered and consensus, and 4 with 4, phased, in a process of its own; each result is one caller's).

### Python (`python/plegma.py`)

A ctypes wrapper over the C API, with the same struct and the same float fields. Raw ctypes and the wrapper agree on
consensus, members and placements, and the batch calls equal the single calls
(`SurfacesAgree.test_clustered_and_phased_capi_python`). `python/test_plegma.py` holds the wrapper's own tests.

### Agreement

The CLI (`-r 0`), the C API (options from init, and NULL) and Python give the same consensus on four sets of noisy
reads (lengths 271–1,333; `SurfacesAgree.test_consensus_cli_capi_python`). They also agree for each flag with a
`plegma_options` field (`test_options_marshalled`). On its four 15%-error reads, `-M -X`, `-O -E`, `-B -b` and `-P`
move the consensus off `-P 0,0`'s, so those cases tell their fields apart; `-O 4,0`, `-B -1` and `-N` do not (the
test asserts which cases move). The scoring fields are also told apart by the placement costs
(`ClusteredInvariants.test_affine_and_linear_costs`, raw ctypes and `plegma.py`).

## Known limitations

- **`cluster_rows` checks row widths only when it clusters.** With `max_clusters < 2`, rows of unequal width
  return one cluster without an error. Read from the code; harmless, as no row is read.
- **Worker failures are recomputed serially** in `_placed`, the moving rounds, `_made`, `_sides`, `_build_pair`
  and the batch calls, on the caller's scratch (unlike `poa`'s snapshot batch since 7e99e1e, which keeps and
  raises the error). The results are the same; only the retry costs time. A read karan refuses (a 0xFF byte)
  reaches some of these `except` arms (`test_cover_clusters.mojo::test_a_failed_worker_raises_what_one_thread_raises`);
  the rest need a fault injected (`docs/design.md`, "Known limitations, all stages").

## Fixed since the review

- **81f8283.** The exported `plegma_options_init` wrote 72 bytes, past a 64- or 68-byte struct of an older
  caller. `plegma.h` now maps the name onto `init_sized`; the symbol writes 64 bytes. Test:
  `OptionsInit.test_the_bare_init_symbol_writes_only_an_older_callers_64_bytes`.
- **a657788.** `band_f`, `two_lengths_db` and `min_freq` reached the library as their float32 values: 0.01 as
  0.0099999998 (a band a letter narrower at 100 letters), 0.3 as 0.30000001 (a 27-of-90 cluster dropped). They are
  read as the decimals the caller wrote. Tests: `FloatOptions.*` (`two_lengths_db` has no test).
- **99fd5d9.** `_pick_costs` built two-piece costs whatever the scoring: at affine scoring a 30-letter gap cost 30
  against the scoring's 64, and `extend2 = 0` made karan raise in the thin check. Tests:
  `test_c_pick_costs_follow_the_scoring_when_affine`,
  `test_c_affine_scoring_with_extend2_zero_raises_in_the_thin_check`.
- **99fd5d9.** `_binomial_upper_tail` summed from (1/2)^n, which is 0 at n ≥ 1075, so `_thin_stands(1, 550, 550)`
  was False where the tail is 0.488. The terms are now carried as logarithms. Test:
  `test_j_thin_stands_even_votes_past_1074_reads`.
- **354b75d.** `cluster_rows` read past a shorter row's end. It raises now. Test:
  `test_f_cluster_rows_refuses_rows_of_another_width`.
- **354b75d.** A region read labelled 3 counted as cluster 1's haplotype 1; one of cluster 1 wrote past the
  4-element `labels`. Only labels 1 and 2 count. Test: `test_h_a_hap_label_past_2_counts_for_the_other_cluster`.
- **354b75d.** `clustered_region` checked only the first spanning read against `MAX_READ_SEGMENT`. It checks every
  one. Test: `test_k_a_long_read_makes_no_consensus_in_any_position`.
- **354b75d.** At `max_clusters = 3` the thin rules treated a three-cluster call as two, and a successful polish
  dropped the third cluster's spanning reads (12 of 18 kept). The rules now run only on exactly two clusters. Test:
  `test_g_three_clusters_keep_every_spanning_read`.

- **811e90b.** `plegma poa` kept letters other than ACGT (R, Y, U, ...) in reads, the MSA and the consensus, where
  the C API, which promises `plegma poa -r 0`'s result, makes them N. They are N now; `plegma ref` keeps its letters.
  Gate identical. Test: `Letters.test_non_acgt_letters_read_alike`.
- **208d6d9.** Under `options.poa.strand` the POA turned poorly scoring reads, but clustered's moving rounds and the
  placements of clustered and phased aligned each read as given: the stage review saw every reverse-complemented
  500-letter read land in cluster 0 at a cost of about 2,970, whatever its haplotype (at d4ed78f). Spanning reads
  are turned to one strand first now, and `Placement.reversed` says which. Gate identical. Tests:
  `test_region_bugs.mojo` `test_i_strand_checked_reads_are_placed_on_their_strand`,
  `test_i_phased_places_strand_checked_reads_as_given`.

### The second review (2026-12-06)

Each test failed at e7a04f3; the gate moved no golden output and no captured region for any of them.

- **1be02c3.** `cluster_rows`: a row `MISSING` at every heterozygous column was at distance 0 from every row, became
  the first mode and left no second, so one read too short to reach the first difference undid a split of
  one-sided reads (twelve reads of two haplotypes in two clusters of six became one cluster of thirteen). Modes
  start from the rows with the fewest `MISSING` letters. Tests: `test_clusters_bugs.mojo`
  `test_a_row_missing_at_every_heterozygous_column_undoes_the_split`,
  `test_one_short_read_at_one_end_undoes_the_split_of_one_sided_reads`,
  `test_one_empty_read_at_one_end_undoes_the_split_of_one_sided_reads`.
- **1be02c3.** `_binomial_upper_tail(k, n, 1)` returned 1 for k past n, where the tail is 0. No caller passes a p
  other than 1/2. Test: `test_binomial_tail_at_p_1_is_0_past_n`.
- **1c199c7.** `_apart_by_runs_alone` answered differently for a pair and its swap; at `noise_run` 1 a run that
  went altogether counted as run noise; with a model at `noise_run` 2 one letter against a run of three was a run
  pair and the clusters joined ("Runs two consensus sequences differ by", above). Tests: `test_runs_bugs.mojo` (two)
  and `test_clusters_bugs.mojo` `test_one_letter_against_a_run_joins_the_clusters_at_noise_run_2_with_a_model`.
- **e788541.** `phased_consensus`: a haplotype no read is labelled with started as the labelled one's copy, every
  unlabelled read went to both, and three labelled reads were outvoted in their own haplotype by six unlabelled
  reads of the other. It starts as the unlabelled reads' consensus. Tests: `test_clusters_bugs.mojo`
  `test_phased_labelled_haplotype_outnumbered_by_unlabelled_reads_keeps_its_consensus`,
  `test_phased_region_loses_a_thinly_labelled_haplotype_to_the_unlabelled_reads`.
- **47efdf3.** `plegma poa` counted a `>` after a space as a FASTA header, and later reads took the tags of the
  header before their own. Test: `python/test_cover_surfaces.py` `CliRuns.test_a_header_starts_its_line`.
- **karan 6df18c3.** Two application threads calling the shared library at once, each with `threads > 1`, could
  hang or crash (C API, "Threads"). `spread` runs on threads it starts itself. Gate identical. Test:
  `python/test_surfaces.py` `ConcurrentCallers.test_callers_at_once_each_with_threads_finish`.
- **0752dbc.** Validation and wrapper edge cases: `clustered_consensus_batch` now validates `max_clusters` and
  `min_freq` before returning early on an empty batch (`test_region_bugs.mojo::test_clustered_consensus_batch_validates_on_empty_batch`);
  `plegma_result_members` sets `*reads = NULL` when `len(members) == 0` (`capi/test_capi.cpp`);
  `capi/plegma_static_runtime.c` guards `g_worker_count` with C11 `<stdatomic.h>`; and `python/plegma.py` raises
  `TypeError` (not `AttributeError`) for non-handle objects in `_handle_of` and checks `cigar is None` so an empty
  CIGAR keeps its placed cluster (`python/test_cover_surfaces.py` and the two fixed lines in `golden/library_more`).

## Not covered by the oracle tests

`clustered_region`'s `homopolymer` flag and `phased_region`'s `spanning_only` flag; `plegma ref` through the CLI
(the gate's `golden.py` runs it, and `tests/test_reference*.mojo` the library under it); the C++ header
(`plegma.hpp`) and the static library (those run in `pixi run test-capi` and `test-static`, not here).
