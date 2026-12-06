# Several consensus sequences, diploid regions, and the surfaces

The stages as the code stands on 2026-12-05, at 88a8c4a (354b75d holds the fixes to row widths, hap labels, the
length guard and three clusters; 811e90b the CLI's letters; 208d6d9 strand in clustered and phased). For each
stage: what it does, the invariant it must keep, and the test that checks it.

Tests:

- `tests/test_verify_clusters_region.mojo`: oracles written in the test (a partition check, an edit-distance DP, a
  CIGAR replay, the placement cost recomputed from the scoring, a two-piece Gotoh DP for the cheapest cost, an
  exact binomial tail by `lgamma`).
- `tests/test_region_bugs.mojo`: one regression test per defect the stage review found; each failed before its fix.
- `python/test_surfaces.py` (run by `pixi run test-python`): the CLI, the C API through raw ctypes, and
  `python/plegma.py` against each other and against oracles.
- Older unit tests: `tests/test_clustered.mojo`, `tests/test_region.mojo`, `tests/test_order_clusters.mojo`,
  `tests/test_parallel_scratch.mojo`, `python/test_plegma.py`.

The stage review's reproducers were not kept. The defects they held are fixed (below, each with its regression
test) or listed under "Known limitations" with the input that shows them. (`python/test_surfaces.py`'s docstring
still names the review's `python/repro_surfaces.py`, which is not in the tree.)

## `cluster_rows` (`plegma/clusters.mojo`)

It takes the rows of an MSA: `ACGT-`, and `.` (`MISSING`) where a read anchored at one end has no letter.

- With no rows, or `max_clusters < 2`, it returns one cluster of every row (`[[]]` for no rows).
- Rows of another width than row 0 raise ("not one MSA"). The check runs after that early return.
- A column is heterozygous when its second commonest letter is held by at least
  `floor = max(1, Int(min_freq n + 0.999999))` rows. `MISSING` counts for nothing. A column where neither of the two
  letters is a gap weighs `SUBSTITUTION_WEIGHT` (3); one with a gap weighs 1.
- Over those columns it runs k-modes:
  - the first mode is the row with the least summed distance to all rows;
  - each next mode is the row furthest from the modes so far, its distance times the number of rows identical to it
    over these columns;
  - each row joins its nearest mode, and each mode becomes its rows' commonest letter per column. This repeats until
    no row moves, for at most `MAX_ROUNDS` (50) rounds.
- A cluster under the floor joins its nearest large one. The clusters come out in order of their first rows.
- With no heterozygous column, fewer than two modes or fewer than two large clusters, it returns one cluster.
- With `threads > 1`, `n >= 32` and 4 or more columns, the all-pairs distances are computed in parallel.

Invariants and tests:

- The output partitions rows 0..n-1. Each cluster is ascending and non-empty, the clusters are in order of first
  row, and there are at most max(1, max_clusters). The result is the same for any `threads`.
  `test_cluster_rows_partitions_random_msas`: 20 random MSAs × max_clusters 0–4 × five `min_freq` values, and
  threads 1 against 4. Also `test_order_clusters.mojo::test_cluster_rows_parallel_matches_serial`.
- Groups well apart are recovered exactly, and a group under the floor is merged:
  `test_cluster_rows_recovers_planted_groups`. Rows apart only at `MISSING` letters stay one cluster:
  `test_cluster_rows_missing_letters_split_nothing`.
- Rows of unequal width raise: `test_region_bugs.mojo::test_f_cluster_rows_refuses_rows_of_another_width`.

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
   cheaply at `MOVING_COSTS` (one-sided reads in `PREFIX` or `SUFFIX` against the consensus sequences cut to a common
   end, `_cut`). Clusters whose telling reads fall under the floor are dropped. After the last round a dropped
   cluster's reads join their nearest cluster.
4. **Merges.** Two clusters become one when:
   - their consensus sequences are equal;
   - they differ by one unit (2 to 6 letters, not all one letter) of a tandem repeat and the smaller holds under
     `MIN_UNIT_SPLIT_FREQ` (0.3) of the telling reads;
   - without a model, they differ only by single letters in runs of `noise_run` or more;
   - with a model, they differ only by run lengths and the model does not find two lengths `two_lengths_db` better
     (`runs.mojo`).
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

## `phased_consensus` (`plegma/phased.mojo`)

Labels are 0, 1 or -1, and anything else raises. Each haplotype is made from its labelled, non-`INSIDE` reads
(`_build_pair`; the two in parallel when `threads > 1`). With no labelled read, both haplotypes are made from the
unlabelled reads. Otherwise the unlabelled reads are sorted by `_sides`: each goes to the haplotype whose letters it
carries where the two consensus sequences differ (`_differences`), to both where it covers no difference, or to
neither. Each haplotype that gained reads is made again. With a model, each run the two differ by takes one length
from both haplotypes' reads together, unless their own lengths score `two_lengths_db` better. It always returns two
consensus sequences. Labelled reads are placed on their label; unlabelled ones go to the cheaper consensus.

Invariants and tests:

- As for `clustered_consensus`. On 12 labelled and 4 unlabelled simulated reads, each consensus is its haplotype
  exactly and each labelled read is placed on its label: `test_phased_against_the_oracles`, and
  `ClusteredInvariants.test_phased` (C API).
- A label outside 0, 1, -1 is an error through the C API: `CApiEdges.test_bad_arguments_are_errors`.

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
- **Binomial tail** (`_binomial_upper_tail`): one minus the terms below k, each carried as a logarithm.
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
  n 1000–1100, where `_thin_stands(1, 550, 550)` holds (`test_j_thin_stands_even_votes_past_1074_reads`).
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
- `plegma ref` (`_ref`) aligns every record to the first at minimap2's asm5 scores as costs (`on_reference`, `-F`
  flanks), falling back to pgrealign's costs, and builds the graph from the MSA. `test_surfaces.py` does not run it.
- Tests: `SurfacesAgree.test_cli_flags` (`--version`, `-h`, `-v` to stderr only, bad values exit 1 with
  `plegma: ...`), `test_threads_and_batch_are_bit_exact` (`-t 4`, `--batch 4`, both, and the C API at threads 4
  and batch 4), `test_cli_d_writes_a_partition` (a partition in order of first read; each consensus its haplotype)
  and `test_min_cover_one_sided` (`-c` against `min_cover`).

### C API (`capi/plegma_capi.mojo`, `capi/plegma.h`, `capi/plegma.hpp`)

- `plegma_options` is read only up to its `size`; fields past it take the defaults (`_Options`). A size under 4 or
  over 4096 is an error. Test: `CApiEdges.test_a_short_options_struct_takes_defaults_past_its_size`.
- `plegma_options_init_sized(o, s)` writes `min(s, 72)` bytes, and nothing under 4:
  `CApiEdges.test_init_sized_writes_only_its_size`.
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
  raises the error). The results are the same; only the retry costs time. Read from the code.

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

## Not covered by the oracle tests

`clustered_region`'s `homopolymer` flag and `phased_region`'s `spanning_only` flag; `plegma ref` through the CLI; the
C++ header (`plegma.hpp`) and the static library (those run in `pixi run test-capi` and `test-static`, not here).
