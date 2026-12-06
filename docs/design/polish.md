# Consensus polishing

`polish` and `polish_with_scratch` (`plegma/polish.mojo`) take a consensus, the sequences, the `members` to polish
against, and optional per-sequence `anchors` and `strands`. They run up to three stages: edit distance, pair-HMM
likelihood, and homopolymer run lengths. This file describes each stage as the code is now (be10f2a), the invariant
it must keep, and the test that checks it.

`polish_with_scratch` was one function of 450 lines and `_likely` one of 468. Since 5b6f23b, f897e9a, 533f364 and
c1caa14 each is its stages by name, with the same outputs (gate): the checks (`_check`), the grouping (`_groups`),
the outliers left out (`_without_outliers`), the edit rounds (`_edit_rounds`), the ties (`_lengthen_ties`), the
likelihood rounds (`_likely`) and the runs (`_runs`). A round of either kind finds its active segments
(`bands._active_segments`), scores their edits by task or by segment (`_edits_by_task`, `_edits_by_segment`;
`_likely_edits_by_task`, `_likely_edits_by_segment`) and applies them (`bands._SegmentEdits`, `_applied`,
`_mark_dirty`).

Test files:

- `tests/test_verify_polish.mojo`: the stage review's oracle tests (named below without a file).
- `tests/test_polish.mojo`, `tests/test_bands_runs.mojo`, `tests/test_homopolymer.mojo`,
  `tests/test_parallel_scratch.mojo`: unit tests.
- `tests/test_polish_bugs.mojo`: one regression test per defect the review found. Each failed before its fix.
- `tests/test_cover_poa_polish.mojo` (f015751): blocks no check ran, each reached and checked (named `cover:`).

## Setup (`polish_with_scratch`, `_check`, `run_lengths._groups`, `bands._Paths`)

- Arguments are checked first (`_check`). A non-empty `anchors` or `strands` must have one entry per sequence, and
  every member must index a sequence; otherwise it raises. Anchor and strand values are not checked: an anchor other
  than `LEFT`, `RIGHT` or `INSIDE` is aligned `GLOBAL`, and a strand other than 0 or 1 counts as unknown.
- With no members, or no rounds of either kind and no model, the consensus comes back unchanged.
- `_groups` merges members that have the same letters and the same anchor. Since c1caa14 it finds a member's group
  by a hash of its anchor and letters (`_hash_member_seq`, FNV-1a), comparing letters only within a bucket.
  - `unique` holds the first member of each group and `weight` the group's size.
  - `same_as` maps every sequence to the first member of its group, so alignments are shared.
- `_Paths.fill` aligns each distinct member to the consensus with karan at unit costs (`Ties.LEFT`), in two steps
  since f897e9a. `_align_missing` finds the alignments `_Realigned` does not hold, in parallel, longest read first,
  when at least two are missing and more than one worker is available; a worker's failure is aligned again on the
  caller's aligner. `_unpack` walks each alignment into the tables below. `_Realigned` keeps the alignments while
  the consensus is the same.
- How each anchor is aligned (`bands._align_one`):
  - `BOTH` (and any other value) is aligned `GLOBAL`.
  - `LEFT` is aligned `PREFIX`, and `RIGHT` `SUFFIX`. Where the read running past the consensus's other end could
    still be cheaper (`len(consensus) - len(read) < cost`), `past_the_end` is tried too and the cheaper is kept.
  - `INSIDE` is aligned `INFIX`, as `placement` places it.
- Each alignment is unpacked into `enter` and `leave`: per consensus boundary, the read offsets where the path
  enters and leaves it. The same pass fills `discord` (insertions, deletions and substitutions per boundary), `cover`
  (how many reads span the boundary), `span_start` and `span_end`, and the summed counts `total` (the cost),
  `spanned`, `matched`, `substituted`, `inserted`, `deleted` and `copying`. The unpacking runs on one worker below 8
  distinct reads or 128 consensus letters. One worker tallies straight into `discord` and `cover`; several each
  tally into a block of their own, summed after (702fff1: before, one worker also filled a block that was then
  added to zeros; outputs identical).
- Outliers (`_without_outliers`): a distinct read whose cost exceeds `OUTLIER` (0.3) times the longer of its two
  aligned spans takes no part in any stage, unless every read is an outlier.

Tests: `test_bands_runs.mojo::test_paths_fill_weights_anchors_and_parallel`; the argument checks and `INSIDE` in
`test_polish_bugs.mojo` (below); cover: `test_polish_checks_strands_and_returns_a_consensus_no_read_polishes`,
`test_a_byte_karan_refuses_raises_from_every_thread_count` (a worker's failed alignment raises as one thread's
does) and `test_tracing_changes_nothing_polish_makes`.

## Stage 1: edit distance (`polish.mojo`, `bands.mojo`)

Each of up to `rounds` rounds (`_edit_rounds`) works as follows.

1. `paths.fill`. If the summed distance is not below the previous round's, the round's edits are undone. The first
   time this happens, later rounds take one edit per segment. The second time, the stage stops.
2. `_sites` (in `likelihood.mojo`): a boundary is a site when, within two letters, at least `support` (2) reads
   disagree and at least `share` (0.5) of the reads covering it disagree.
3. `RepeatMask(consensus, REPEAT_K = 12, REPEAT_DISTANCE = 500)` masks every 12-mer that recurs within 500 letters.
   `_segments` cuts the consensus into segments of at least `SEGMENT` (64) letters. Each boundary lies outside the
   masked k-mers, at the least discord (summed over ±4 letters) among the next 32 such positions.
4. A segment is active when it holds a site and a dirty position (`bands._active_segments`). At first every
   position is dirty; after a round, only positions within `2 * SEGMENT` of an edit are (`_mark_dirty`).
5. `_score_edit_read`, per active segment and per distinct read:
   - It fills banded forward and backward unit-cost matrices, `BAND` (24) read letters either side of the read's
     path, with the read pinned at its offsets at the segment's two ends.
   - A read whose span starts or ends inside the segment has that end free.
   - From these matrices it scores nine edits (`SLOTS`) at every site: insert A, C, G or T before the letter,
     delete it, or substitute A, C, G or T for it.
   - It also scores deleting or copying a whole unit at each of the two shortest periods `_periods` finds: the p
     letters before the boundary (inside the segment) and the p after it differ at no more than p // 6 places, with p
     from 2 to `MAX_PERIOD` (24, equal to `BAND`).
   - A read with both ends pinned that equals the consensus over the segment takes a shortcut: every edit costs it
     its weight (p for a unit), and substituting a letter for itself costs nothing.
6. `_pick_segment_edits` keeps the positive gains, highest first, ties to the lower index. The edits it keeps are at
   least `APART` (64) letters apart. It keeps a single edit in a segment holding a masked k-mer, and in every segment
   once a round has been undone.
7. All the chosen edits are applied at once (`_SegmentEdits`, `_applied`).
8. After the last round, the consensus is realigned and kept only if it beat the previous one.

### Threads

There are two paths. Neither has a serial copy: `spread` runs one worker on the caller's thread.

- **Flattened** (`_edits_by_task`), when `threads > 1`, `1 <= active < 2 * threads` and
  `active * distinct reads >= 4` (`bands._use_flat_tasks`): the (segment, read) pairs are the tasks, longest segment
  first. Each worker sums its gains in its own Int32 buffers, and the buffers are added after. Integer sums are
  exact in any order.
- **Per segment** (`_edits_by_segment`) otherwise: each segment is one task, longest first, over
  `thread_count(threads, active)` workers.

### Invariants and tests

- **Gain equals the true change when the model is exact.** On a single segment whose reads' bands cover their whole
  matrices, each edit's gain (weighted by duplicates) equals the reads' summed karan distance before the edit minus
  after it, for all nine one-letter edits and both unit edits: `test_edit_gains_equal_the_true_distance_change`.
- **Gain is a lower bound in general.** With many segments, reads pinned at segment ends, bands, and `LEFT` or
  `RIGHT` reads, the true drop in summed distance is at least the gain. The oracle is karan's distance for `BOTH`
  reads; for one-sided reads it is a plain DP in which the consensus past the read's end, or the read past the
  consensus's end, is free (`test_edit_gains_never_overstate`; the oracle itself:
  `test_oracle_distance_agrees_with_karan_and_the_free_ends`).
- **The summed distance never rises.** The stage's output never has a higher summed distance than its input:
  `test_edit_stage_never_raises_the_summed_distance`, and
  `test_polish.mojo::test_polish_never_raises_the_summed_distance`.
  The round-level undo is the safety net. The review saw a mutation that makes free starts score everywhere break
  the lower bound but not this test. cover: `test_a_round_that_does_not_lower_the_distance_is_taken_back` builds
  the case (two unit deletions in one segment that each lower the distance and together do not) and checks the
  round is undone, against karan's summed distance and a brute-force search.

### `_lengthen_ties` (`run_lengths.mojo`, only when `rounds > 0`)

- It looks at runs of one letter (A, C, G or T) at least `TIE_RUN` (4) long where the reads that hold the run
  cleanly (`_run_lengths`) are evenly split, by weight, between longer and not longer.
- Each such run is tried one letter longer and kept if the summed distance is unchanged.
- Invariant: the summed distance is unchanged, and an evenly split run comes out longer:
  `test_a_tied_run_is_taken_longer_at_no_cost`.
- Cost note: when the last candidate is rejected, `_Realigned` is left on that candidate, so the likelihood stage's
  first fill realigns every read. The review measured this in 19 of 30 tie-heavy cases (6 reads, 3 kb), about
  0.2 ms each against a 90 ms `polish` (measured at b335063, not re-run).

## Stage 2: pair-HMM likelihood (`likelihood.mojo`)

Each of up to `likely_rounds` rounds, over the voters (the members that are not outliers), works as follows.

1. Fill the paths. Stop if at least `MIN_INSERTED` (20) letters are inserted and more than `MAX_COPYING` (70%) of
   them copy a neighbour.
2. Estimate the rates, each clamped to [1e-4, 0.3]:
   - `pd = deleted / spanned`
   - `ps = substituted / (matched + substituted)`
   - `pi = q / (1 + q)`, where `q = inserted / (spanned + reads)`
3. The model:
   - Before each consensus letter and after the last, the read has k inserted letters with probability
     `(pi / 4)^k (1 - pi)`.
   - Each letter is deleted with probability `pd`.
   - Otherwise it is read as itself with probability `(1 - pd)(1 - ps)`, or as each other letter with
     `(1 - pd) ps / 3`.
   - The read starts at the consensus's start and ends at its end; there are no free ends.
4. Find the sites and segments as in stage 1. A segment is active when it holds a site and a dirty position and no
   voter covers only part of it (`_active_segments` with `skip_partial`). A segment some read covers only part of
   is left to stage 1.
5. `_score_likely_read`, per segment and per distinct read:
   - It fills scaled forward and backward matrices in the same bands, with the read pinned at the segment's ends.
   - Each column is divided by its maximum, and the log of that maximum is kept.
   - If the read's whole backward probability underflows to 0, the read gives no vote in that segment.
   - Each edit's gain is log P(after) minus log P(before) for the segment.
6. `_pick_likely_edit` takes a segment's single best gain above `MIN_GAIN` (0.01). An insertion that lengthens a run
   needs at least `RUN_GAIN` (1.0).
7. The stage stops when no edit is taken, or when the new consensus equals the one two rounds back. It never undoes
   a round.

Threads: the same two paths as stage 1, with the same conditions (`_likely_edits_by_task`,
`_likely_edits_by_segment`). Each distinct read's gains are scored once, into its own slot, and then summed over the
members in member order, so the Float64 sums do not depend on the thread count.

### Invariants and tests

- **Gains equal the forward oracle.** On one segment whose reads' bands cover their whole matrices, each edit's gain
  equals the change in summed log-likelihood under an unbanded forward algorithm (`_log_likelihood`), within 1e-9
  nats, at random rates: `test_likelihood_gains_equal_the_forward_oracle`. The oracle is itself checked: the
  probabilities of every read up to 5 letters sum to at most 1, and to within 1e-4 of it
  (`test_oracle_likelihood_is_a_distribution`).
- **The likelihood does not fall in one round.** After one round, the reads' summed log-likelihood, under the rates
  that round estimates, is not below the input's: `test_one_likelihood_round_never_lowers_the_likelihood`. Over
  many rounds nothing guarantees it, since nothing undoes a round. The review saw 150 random cases at 20 rounds
  never fall, judged under the input's rates (measured at b335063, not re-run).
- **A read that underflows casts no vote.**
  `test_polish_bugs.mojo::test_b4_a_long_insertion_at_the_start_underflows_the_likelihood`.
- `test_polish.mojo::test_likelihood_alone_mends_a_letter_and_a_unit`.

## Stage 3: homopolymer run lengths (`run_lengths._runs`, `homopolymer.mojo`, only when a model is loaded)

- Each run of at least two copies of one of A, C, G or T is handled separately. Other letters, such as N, are left
  alone.
- `_run_lengths` collects the length each voter reports. A voter counts when its alignment spans the run and one
  letter either side, its letters between the flanks are the run's letter alone, and the letters at the flanks
  differ from it. Its strand comes from `strands`, or `STRAND_UNKNOWN` when `strands` is empty.
- If `reads_say_one` holds (at least `ONE_LETTER_READS` (3) lengths of 0 or more, with a lower median of 1), the run
  becomes one letter. Lengths of -1 do not count.
- Otherwise, if the model covers the median length, the run takes `most_likely`'s length when that is 2 or more.
- Invariant: the output, run-length compressed, equals the input run-length compressed, because only run lengths
  change: `test_runs_change_only_run_lengths`. Also
  `test_homopolymer.mojo::test_polish_takes_the_runs_most_likely_length`
  and `test_reads_say_one_counts_only_reads_with_a_length`.

### `HomopolymerModel`

`parse` reads shasta2's csv:

- One header line, then one line per (base, strand, left, right, n, m). The fields are read in place, byte by
  byte (`_Fields`). A number of at most 15 digits without an exponent, which is every number of shasta2's models,
  is its digits as an integer over a power of ten: both are exact doubles, so the quotient is the correctly rounded
  value, the one `atof` gives. Any other number goes to `atof` (0882faa; before, every number went to `atof`). A
  one-file `plegma poa -H` with shasta2's 7.3 MB ONT model went from 635M to 381M instructions (0882faa's
  measurement), and the gate is identical.
- n and m past `MAX_RUN` (200 since 88a8c4a; shasta2's models stop at 50–60) are refused. The table is flat, of
  size `4 * 2 * 25 * n_count * m_count`.
- Every row must be whole, every flank row must have its `*` row, and every base and strand must have `*` rows.
  These checks run after the table is allocated.
- The prior is the `*` rows' counts per n, pooled over bases and strands, plus one for each n present.
- `by_n` and `start` are precomputed for strands 0, 1 and unknown. Unknown averages the two strands' probabilities.

`most_likely` chooses n as follows:

- It returns the argmax over the possible n of log P(n) plus the sum of log P(m | n), taking the shorter n on ties.
  An n is possible when both strands have a row for it, the flanks' own or the `*` row.
- A length of -1 (the read has no length there) is skipped. Lengths past the largest m are clamped to it.
- A valley rule then overrides the argmax. It needs at least 3 lengths and one length seen 3 times or more. If the
  argmax has no reads while both sides have a length seen twice or more, or it is a sharp dip (the model's
  P(m = n | n) at least 6 dB above its neighbours' and the argmax's count under both neighbours' and at most a third
  of the peak), the best-scoring n held by at least 2 reads and half the peak count wins instead. The docstring does
  not mention this rule.

Invariants and tests:

- **`most_likely` matches a brute-force search.** On 3,000 random inputs it equals a brute-force argmax over a model
  that the test parses itself: Mojo's `atof`, the prior and the flank fallback written from the documentation, all
  strands. The inputs are chosen so the valley rule cannot fire, and near ties are skipped:
  `test_most_likely_matches_a_brute_force_over_the_csv`. The valley rule:
  `test_homopolymer.mojo::test_most_likely_avoids_bimodal_valley`.
- **Parsing.** Malformed lines raise for their reason (`test_homopolymer.mojo::test_malformed_model_lines_raise`;
  cover: `test_model_refuses_malformed_text`, `test_model_reads_windows_line_ends_and_blank_lines`), and values are
  correctly rounded (`test_polish_bugs.mojo::test_b5_model_values_are_correctly_rounded`). Both ways of reading a
  number give `atof`'s value bit for bit, signs and zeros too:
  `test_polish_bugs.mojo::test_decimal_is_atof_on_both_paths`.
- **Outside the model.** cover: `test_model_outside_its_rows_is_impossible` and
  `test_an_unknown_strand_halves_probabilities_too_small_for_a_double`.

## Helpers

`_periods`, `RepeatMask.covers`, `_segments` and `_sites` each match a brute-force version of their definition:
`test_periods_mask_and_sites_match_brute_force`. Also `test_bands_runs.mojo::test_repeat_mask_segments_and_periods`.

## Threads

`polish` gives the same letters at 1, 2, 4 and 8 threads, and `polish_with_scratch` gives the same with one reused
scratch and aligner, in every one of these cases (`test_polish_is_the_same_at_every_thread_count`):

- many segments;
- one tandem array that dominates a single segment, which takes the flattened path;
- reads with many run-length errors;
- one-sided reads and duplicates;
- the HiFi model with strands 0, 1 and unknown.

Also `test_parallel_scratch.mojo::test_polish_parallel_single_and_multi_segment_bit_exact` and
`test_audit_fixes_and_flattened_polish_bit_exact` (1 against 4 and 8 threads).

## Known limitations

- **`polish` does not check anchor or strand values.** An unknown anchor aligns `GLOBAL`, and an unknown strand
  counts as unknown. `consensus` checks both (`test_polish.mojo::test_consensus_checks_its_arguments`); `polish`
  checks only the lengths and the member indices.
- **`_Paths.fill`'s docstring** names `BOTH`, `LEFT` and `RIGHT` but not `INSIDE`, which `_align_one` aligns
  `INFIX`. Documentation only.

## Fixed since the review

Each test is in `tests/test_polish_bugs.mojo` and failed before its fix.

- **B1** (85f6bd7). `INSIDE` members were aligned `GLOBAL`, so polishing cut the consensus's ends toward them. They
  are aligned `INFIX` now. Test: `test_b1_inside_reads_are_aligned_whole`.
- **B2** (85f6bd7). No argument checks: a short `anchors` or a member past the end was read out of bounds.
  `polish_with_scratch` raises now. Tests: `test_b2_polish_checks_anchors_length`,
  `test_b2_polish_checks_member_indices`.
- **B3** (85f6bd7). `most_likely` read a length of -1 as m = 0: 50 such reads beside one 3 gave 50. A -1 is skipped
  now. Test: `test_b3_most_likely_counts_a_missing_length_as_zero`.
- **B4** (85f6bd7). A read with 152–172 letters before the segment underflowed its backward matrix to 0 while its
  forward survived: `base` was -1e300 and every gain it gave about +1e300, so a letter was prepended every round.
  Such a read gives no vote in that segment now. Test:
  `test_b4_a_long_insertion_at_the_start_underflows_the_likelihood`.
- **B5** (7c9d5d1). `_Fields.decimal` added 0.1^k digit by digit: `-31.6376` read as
  -31.637600000000003, and 29,896 of the HiFi model's 76,092 values were off by up to 3 ulp. Each number was then
  read with `atof`; since 0882faa it is read in place to the same value (`HomopolymerModel`, above). Test:
  `test_b5_model_values_are_correctly_rounded`.
- **B6** (88a8c4a). The table is dense in n and m, and `MAX_RUN` was 1000: a csv of the header and one line such as
  `A,0,*,*,1000,1000,1,1,-1` allocated the whole table before the whole-row check refused the file. The review
  measured a 1.58 GB peak for an 86-byte file of that kind, and 3.95 GB for a valid 231 KB model with n = 1000
  (measured at b335063). `MAX_RUN` is 200 now, which caps a model at about 160 MB. Gate identical. Test:
  `test_b6_one_model_line_stays_small`.

The refactor 8a4eb9d removed the serial copies of the polish, likelihood and `_Paths.fill` segment loops. Each
worker body now exists once, and with one thread `spread` runs it on the caller's thread. The second round
(5b6f23b, f897e9a, 533f364, c1caa14) split the two long functions by stage and moved what both kinds of round share
into `bands.mojo`; no output moved.
