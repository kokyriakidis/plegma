# Several consensus sequences, diploid regions, and the surfaces

The stages as the code stands: the working tree of ~/plegma on 2026-12-05 (HEAD 3b9c71b plus uncommitted edits to clustered, phased, region and others). For each: what it does, the invariant it
must keep, and the test that checks it. Tests: `tests/test_verify_clusters_region.mojo` (Mojo, passes),
`python/test_surfaces.py` (CLI, C API, Python; passes), `tests/repro_clusters_region.mojo`,
`tests/repro_clusters_region.sh` and `python/repro_surfaces.py` (one per confirmed bug; they fail).

## `cluster_rows` (plegma/clusters.mojo)

Takes the rows of an MSA (`ACGT-`, and `.` for `MISSING`, where a read anchored at one end has no letter). It finds
the heterozygous columns: those whose second commonest letter is held by at least `floor = max(1, Int(min_freq n +
0.999999))` rows. A column where both letters are substitutions weighs 3 and one with a gap weighs 1; `MISSING`
counts for nothing. Then it runs k-modes over those columns:

- the first mode is the row with the least summed distance;
- each next mode is the row furthest from the modes so far, weighted by how many rows share its letters;
- each row joins its nearest mode, and each mode becomes the commonest letter per column. This repeats until no row
  moves, for at most 50 rounds.

A cluster under the floor joins its nearest large one. The clusters come out in order of their first rows. With
`max_clusters < 2`, no heterozygous column, fewer than two modes or fewer than two large clusters, it returns one
cluster of every row. With no rows, that cluster is empty.

- **Invariant.** The output partitions rows 0..n-1, each cluster ascending and non-empty, in order of first row,
  with at most max(1, max_clusters) clusters. It is the same for any `threads`. (No rows: `[[]]`.)
  `test_cluster_rows_partitions_random_msas` checks this on 20 random MSAs × max_clusters 0–4 × five `min_freq`
  values, with threads 1 and 4.
- **Invariant.** Groups that are well apart are recovered exactly, and a group under the floor is merged:
  `test_cluster_rows_recovers_planted_groups`. Rows apart only at `MISSING` letters stay one cluster:
  `test_cluster_rows_missing_letters_split_nothing`.
- **Precondition (unchecked).** Every row is as wide as the first. A shorter row is read past its end: an assert
  abort in default builds, silent garbage under `ASSERT=none`. See `repro_clusters_region.sh`, case f.

## `clustered_consensus` (plegma/clustered.mojo)

1. The spanning reads (with none spanning, one side's reads) get a POA (`options.poa`), and its MSA rows are split
   by `cluster_rows` (`_first_split`).
2. Each cluster's consensus is made as `consensus` makes one (`_made`).
3. Up to `MAX_REFINEMENTS` (4) rounds move each builder read to the consensus it aligns to more cheaply, at
   `MOVING_COSTS`. Clusters whose telling reads fall under the floor are dropped, and those reads go to their nearest
   cluster.
4. Clusters are merged when they have the same consensus, differ by one short tandem unit with the smaller under
   `MIN_UNIT_SPLIT_FREQ`, or (without a model) differ only by single letters in runs of `noise_run` or more.
5. Every read, `INSIDE` ones included, is placed (`placement._placed`). A read the clustering assigned keeps its
   cluster; any other read goes to the cheapest consensus. The CIGAR and cost are at `alignment_costs`: twice the
   scores, so a mismatch costs 2 (mismatch + match), and a gap of k letters costs the least over the pieces of
   2 open + k (2 extend + match). There is one piece unless both openings are positive.

- **Invariant.** Members cover every read exactly once, and `placements[r].cluster` names the cluster holding r.
  Each CIGAR spells its read whole against its cluster's consensus: replayed, `=` letters are equal and `X` letters
  differ, ending at both sequences' ends. The cost equals the scoring applied to that CIGAR and equals the cheapest
  global cost (an independent five-state Gotoh DP). On simulated diploid reads each consensus equals its haplotype
  (0 edits; at most 1 under affine or linear scoring), and each read sits in its haplotype's cluster.
  - `test_clustered_two_haplotypes_against_the_oracles` checks this unpinned, and pinned on 4 threads.
  - `test_clustered_affine_and_linear_scoring` checks `open2 = 0` and `open1 = 0`.
  - `test_clustered_three_haplotypes_max_clusters_3` checks three haplotypes giving three clusters, one per
    haplotype, and two haplotypes at max_clusters 3 giving two.
  - `ClusteredInvariants` in `python/test_surfaces.py` checks the same through the C API.
- **Not kept: strand.** With `options.poa.strand` (Mojo only; not in `plegma_options`), the POA reverse-complements
  reads that score poorly and the consensus sequences come out right. The moving rounds and placements, though, align
  each read as given: every reverse-complemented read lands in cluster 0 at cost ~2,970 (500 letters), whatever its
  haplotype. Reproducer: `test_i_strand_checked_reads_are_placed_on_their_strand`.

## `phased_consensus` (plegma/phased.mojo)

Labels are 0, 1 or -1, and anything else raises. Each haplotype is made from its labelled reads (`_build_pair`).
Unlabelled reads join the haplotype whose letters they carry where the two consensus sequences differ, or both where
they cover no difference (`_sides`), and both are made again. With a model, runs the two differ by take lengths from
both haplotypes' reads together, unless their own lengths are `two_lengths_db` better. It always returns two parts,
and labelled reads are placed on their label.

- **Invariant.** As for `clustered_consensus`. On simulated reads, 12 labelled and 4 unlabelled, each consensus is
  its haplotype exactly and each labelled read is placed on its label: `test_phased_against_the_oracles`, and
  `ClusteredInvariants.test_phased` (C API).
- **Not kept: strand.** With `options.poa.strand`, both haplotypes come out right, but reverse-complemented reads
  are placed as given, at cost ~2,970: `test_i_phased_places_strand_checked_reads_as_given`.

## `phased_region` (plegma/region.mojo)

It takes phase set `phase_set`'s reads labelled 1, then those labelled 2 (only the spanning ones with
`spanning_only`). When either haplotype has fewer than `MIN_LABELLED_PER_HAP` (8) labelled reads, it adds every
unlabelled (`haps == 0`) read that is not `INSIDE` and is under `MAX_READ_SEGMENT`, from any phase set. It calls
`phased_consensus` at `PHASED_TWO_LENGTHS_DB`. `reads` lists the reads taken and `labelled` counts the labelled ones.
It makes nothing when no read is labelled or any labelled read is 50,000 letters or longer.

- **Invariant.** `reads` is exactly the labelled reads in that order, then the unlabelled reads: never another phase
  set's labelled reads, never `INSIDE` unlabelled ones. One placement per read, each on its label (the unlabelled
  ones on the haplotype they carry), each consensus its haplotype: `test_phased_region_takes_the_reads_its_rules_say`.

## `clustered_region` (plegma/region.mojo)

It takes the spanning (`BOTH`) reads and makes nothing when the first of them is 50,000 letters or longer. It calls
`clustered_consensus` at `CLUSTERED_TWO_LENGTHS_DB`.

- **Thin check.** It runs on a two-cluster call when `max_clusters > 1` and `MIN_HAP_READS / n > min_freq`
  (`_thin_unheld`). A cluster with fewer than `MIN_HAP_READS` mapped reads must be borne out by the mapped reads
  over one end that are not placed. Each such read votes for the consensus it fits better by `AMBIGUITY_MARGIN`
  (24), as karan prefix or suffix distance at `_pick_costs`. The labels of the most-voted phase set can split the
  clusters onto two haplotypes (`_labels_split`); failing that, the binomial test at `FOREIGN_COPY_ALPHA` decides
  (`_thin_stands`). A cluster that is not borne out sends the spanning reads to be clustered again at a floor of
  `MIN_HAP_READS` reads.
- **Thin polish.** A two-cluster call whose smaller cluster has fewer than `THIN_SPAN_POLISH_MAX` (10) reads, outside
  a homopolymer, is made again with `phased_consensus`. The two clusters' reads keep their labels, and the reads
  over one end each fit one consensus by the margin. The new call replaces the old only when such reads fit each
  consensus and both new clusters have reads (`_polish_thin`).

Invariants:

- **Kept.** With no thin cluster and no polish, `reads` is exactly the spanning reads and the clusters are the
  haplotypes: `test_clustered_region_two_haplotypes`. After a polish that ran (reads grew), every spanning read is
  still present, every read sits with the haplotype it was drawn from, and both consensus sequences are the
  haplotypes: `test_clustered_region_thin_polish_keeps_both_haplotypes`. The pick costs equal `Scoring.gap(k)` at
  convex scoring: `test_pick_costs_are_the_scoring_when_convex`. `_binomial_upper_tail` is exact to 1e-9 for
  n ≤ 1000: `test_binomial_tail_is_exact_below_1000`.
- **Not kept: every read is a consensus's.** At `max_clusters = 3`, `n_cons = min(clusters, 2)` and `_members`
  ignores cluster 2, so the thin check and polish treat a three-cluster call as a two-cluster one. A polish that
  succeeds replaces the call with two consensus sequences, and the third cluster's spanning reads vanish from
  `reads`: 12 of 18 are kept (`test_g_three_clusters_keep_every_spanning_read`).
- **Not kept: the length rule.** Only the first spanning read is checked against `MAX_READ_SEGMENT`, so the same
  reads in another order do make a consensus (`test_k_a_long_read_makes_no_consensus_in_any_position`).
- **Not kept: pick costs equal the scoring.** `_pick_costs` (and `_gap_cost`) ignore `Scoring.convex()`. At
  affine scoring a 30-letter gap costs 30 there against the scoring's 64
  (`test_c_pick_costs_follow_the_scoring_when_affine`). With `extend2 = 0`, which `check()` accepts when
  `open2 = 0`, karan raises inside the thin check
  (`test_c_affine_scoring_with_extend2_zero_raises_in_the_thin_check`).
- **Not kept: labels other than 1 and 2.** These are not rejected. A bearer of cluster 0 labelled 3 counts as
  cluster 1's haplotype 1 (`test_h_a_hap_label_past_2_counts_for_the_other_cluster`). One of cluster 1 indexes
  `labels[4]` of four: an assert abort, or under `ASSERT=none` a write past the list (`repro_clusters_region.sh`,
  case h).
- **Not kept: the binomial test.** It sums from `(1/2)^n`, which is 0 at n ≥ 1075, so the tail is 1 and
  `_thin_stands(1, 550, 550)` is False. The exact tail is 0.488. P(X > n/2) is within 1e-6 up to n = 1074 and
  first wrong at 1075 (`test_j_thin_stands_even_votes_past_1074_reads`).

## Surfaces

- **CLI (`cli/`).**
  - `plegma poa` runs `poa_with_scratch` with abPOA's flags. `-r 0` with `-d 1` writes `plegma.consensus`'s
    polished consensus (`polished`).
  - `-d N` does not call `clustered_consensus`: it runs `cluster_rows` on the MSA rows, then takes each cluster's
    heaviest path, polished. Each header lists the cluster's records. The CLI has no phased mode.
  - Records are upper-cased and other letters kept (`records.upper`).
  - `-t` and `--batch` are bit-exact against one thread.
  - `-v` writes timings to stderr only.
  - `--version` and `-h` exit 0. Bad values exit 1 with `plegma: ...` on stderr.
  - `plegma ref` (`_ref`) aligns every record to the first at minimap2's asm5 costs (`on_reference`, `-F` flanks),
    falling back to pgrealign's costs, and builds the graph from the MSA. Not tested here.
  - Checked by `SurfacesAgree.test_cli_flags`, `test_threads_and_batch_are_bit_exact`,
    `test_cli_d_writes_a_partition` (a partition in order of first read; each consensus is its haplotype) and
    `test_min_cover_one_sided`.
- **C API (`capi/plegma_capi.mojo`, `plegma.h`, `plegma.hpp`).**
  - `plegma_options` is read only up to its `size`, and fields past it take the defaults (`_Options`).
    `test_a_short_options_struct_takes_defaults_past_its_size` checks this.
  - `plegma_options_init_sized(s)` writes `min(s, 72)` bytes (nothing under 4): `test_init_sized_writes_only_its_size`.
  - `plegma_options_init` always writes 72 bytes, which overruns a struct built against a 0.4.0 (64-byte) or
    68-byte header: `test_a_options_init_overruns_an_older_callers_struct`.
  - Read letters: A, C, G and T in either case are taken; any other byte becomes N.
  - `band_f`, `two_lengths_db` and `min_freq` are 32-bit floats widened to Float64.
  - Batch calls: a null `results` does nothing; null `loci`, bad options or missing haplotypes give an error result
    per locus (`test_batch_edges`). Bad `max_clusters`, `min_freq` or haplotype labels give error results
    (`test_bad_arguments_are_errors`).
  - A model loads from a file, parses from text and agrees with `plegma poa -H`
    (`test_model_load_parse_and_cli`).
  - The C++ header's `Options()` calls `init_sized(sizeof)`.
- **Python (`python/plegma.py`).** A ctypes wrapper over the C API, with the same struct and the same Float32 fields.
  Raw ctypes and the wrapper agree on consensus, members and placements, and the batch calls equal the single calls
  (`test_clustered_and_phased_capi_python`).
- **Agreement.** The CLI (`-r 0`), the C API (both init'd options and NULL) and Python give the same consensus on
  four sets of noisy reads (lengths 271–1,333, none a multiple of 50; `test_consensus_cli_capi_python`). They also
  agree for each flag with a `plegma_options` field (`test_options_marshalled`). On its four 15%-error reads,
  `-M -X`, `-O -E`, `-B -b` and `-P` move the consensus, so those cases tell their fields apart; `-O 4,0`, `-B -1`
  and `-N` do not. The scoring fields are told apart by the placement costs as well
  (`ClusteredInvariants.test_affine_and_linear_costs`, raw ctypes and plegma.py). They disagree in three places:
  - **`band_f`.** `Int(Float32(0.01) × 100) = 0`, so the band is a letter narrower for reads whose length is a
    multiple of 100. This shows with `-b 0`, and at the default band with polishing off. A search of 400 read
    sets, each run four ways, found 2 sets (both 1,000 letters), only with `-P 0,0`; with polishing on, it found
    none in 800 runs. `plegma poa -f 0.009999999776482582` reproduces the C API exactly
    (`test_b_band_f_through_float32_gives_another_consensus`, `test_b_band_f_at_the_default_band`).
  - **`min_freq`.** 0.3 arrives as 0.30000001, so at 90 reads the floor is 28, not 27, and a 27-read cluster (0.3
    exactly) is dropped by the C API and kept by `plegma poa -d 2 -q 0.3`
    (`test_min_freq_through_float32_drops_a_cluster_at_its_share`).
  - **Non-ACGT letters.** On error-free reads with U or R at one place, the CLI writes U or R and the C API writes N
    (`test_e_non_acgt_letters_read_alike`). N and lower-case ACGT agree.

## Not covered here

The homopolymer-model paths of clustered, phased and region (`runs.mojo`, `two_lengths_db`); `clustered_region`'s
`homopolymer` and `phased_region`'s `spanning_only` flags; `plegma ref`; the C++ header (`plegma.hpp`) and the static
library.
