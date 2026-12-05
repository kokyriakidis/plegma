# Consensus polishing

`polish` and `polish_with_scratch` (`plegma/polish.mojo`) take a consensus, the sequences, the `members` to polish
against, and optional per-sequence `anchors` and `strands`, and run up to three stages: edit distance, pair-HMM
likelihood, and homopolymer run lengths. This file describes them as the code is now, the invariant each must keep,
and the test that checks it. Tests named `test_verify_*` are in `tests/test_verify_polish.mojo`; reproducers of
known bugs, which fail on the current code, are in `tests/repro_polish.mojo`.

## Setup (`polish_with_scratch`, `run_lengths._groups`, `bands._Paths`)

- With no members, the consensus comes back unchanged.
- `_groups` merges members that have the same letters and the same anchor.
  - `unique` holds the first member of each group and `weight` the group's size.
  - `same_as` maps every sequence to the first member of its group, so alignments are shared.
- `_Paths.fill` aligns each distinct member to the consensus with karan at unit costs (`Ties.LEFT`). It runs in
  parallel when at least two alignments are missing. `_Realigned` keeps the alignments while the consensus is the
  same.
- How each anchor is aligned (`_align_one`):
  - `BOTH` is aligned `GLOBAL`.
  - `LEFT` is aligned `PREFIX`, and `RIGHT` `SUFFIX`. When that could still win, the code also tries the read
    running past the consensus's other end (`past_the_end`) and keeps the cheaper alignment.
  - **Any other value, `INSIDE` included, is aligned `GLOBAL`** (B1, below).
- Each alignment is unpacked into `enter` and `leave`: per consensus boundary, the read offsets where the path
  enters and leaves it. The same pass fills `discord` (insertions, deletions and substitutions per boundary), `cover`
  (how many reads span the boundary), `span_start` and `span_end`, and summed counts: `total` (the cost), `spanned`,
  `matched`, `substituted`, `inserted`, `deleted` and `copying`.
- Outliers: a distinct read whose cost exceeds `OUTLIER` (0.3) times the longer of its two aligned spans takes no
  part in any stage, unless every read is an outlier.
- **No argument is checked** (B2). If `anchors` is shorter than `sequences`, or a member index is past the end, the
  code reads out of bounds. With bounds checks on, the process aborts in `_groups`.

## Stage 1: edit distance (`polish.mojo`, `bands.mojo`)

Each of up to `rounds` rounds works as follows.

1. `paths.fill`. If the summed distance is not below the previous round's, the round's edits are undone. The first
   time this happens, later rounds take one edit per segment. The second time, the stage stops.
2. `_sites`: a boundary is a site when, within two letters, at least `support` (2) reads disagree and at least
   `share` (0.5) of the reads covering it disagree.
3. `RepeatMask(consensus, 12, 500)` masks every 12-mer that recurs within 500 letters. `_segments` then cuts the
   consensus into segments of at least `SEGMENT` (64) letters. Each boundary sits outside the masked k-mers, at the
   least discord among the next 32 such positions.
4. A segment is active when it holds a site and a dirty position. At first every position is dirty; after a round,
   only positions within `2 * SEGMENT` of an edit are.
5. `_score_edit_read`, per active segment and per distinct read:
   - It fills banded forward and backward unit-cost matrices, `BAND` (24) read letters either side of the read's
     path, with the read pinned at its offsets at the segment's two ends.
   - A read whose span starts or ends inside the segment has that end free.
   - From these matrices it scores nine edits at every site: insert A, C, G or T before the letter, delete it, or
     substitute A, C, G or T for it.
   - It also scores deleting or copying a whole unit at each of the two shortest periods `_periods` finds: the p
     letters before the boundary and the p after it differ at no more than p / 6 places, with p from 2 to
     `MAX_PERIOD` (24).
   - A read identical to the consensus over the segment takes a shortcut: every edit costs it 1, or p for a unit, and
     substituting a letter for itself costs nothing.
6. `_pick_segment_edits` keeps the positive gains, highest first, ties to the lower index. The edits it keeps are at
   least `APART` (64) letters apart. It keeps a single edit in a segment covered by the mask, and in every segment
   once a round has been undone.
7. All the chosen edits are applied at once.
8. After the last round, the consensus is realigned and kept only if it beat the previous one.

Threads:
- Segments are scored in parallel, one segment per worker; with one thread, the single worker runs inline.
- When `1 <= active < 2 * threads`, the work is flattened into (segment, read) tasks. Each worker sums its gains in
  Int32, and the sum is exact in any order.

Invariants and the tests that check them:
- **Gain = true change when the model is exact.** On a single segment whose reads' bands cover their whole matrices,
  each edit's gain (weighted by duplicates) equals the reads' summed karan distance before the edit minus after it,
  for all nine one-letter edits and both unit edits: `test_verify_edit_gains_equal_the_true_distance_change`.
- **Gain is a lower bound in general.** With many segments, reads pinned at segment ends, bands, and `LEFT` or
  `RIGHT` reads, the true drop in summed distance is at least the gain. The oracle is karan's distance for `BOTH`
  reads; for one-sided reads it is a plain DP in which the consensus past the read's end, or the read past the
  consensus's end, is free: `test_verify_edit_gains_never_overstate`.
- **The summed distance never rises.** The stage's output never has a higher summed distance than its input:
  `test_verify_edit_stage_never_raises_the_summed_distance`, and `test_polish.mojo`'s
  `test_polish_never_raises_the_summed_distance`. The round-level undo is the safety net: a mutation that makes
  free starts score everywhere breaks the lower bound, but not this test.

### `_lengthen_ties` (`run_lengths.mojo`, only when `rounds > 0`)

- It looks at runs of one letter at least `TIE_RUN` (4) long where the reads that hold the run cleanly
  (`_run_lengths`) are evenly split, by weight, between longer and not longer.
- Each such run is tried one letter longer and kept if the summed distance is unchanged.
- Invariant: the summed distance is unchanged, and an evenly split run comes out longer:
  `test_verify_a_tied_run_is_taken_longer_at_no_cost`.
- Note: if the last candidate is rejected, `_Realigned` is left on that candidate, so the likelihood stage's first
  fill realigns every read. This happened in 19 of 30 tie-heavy cases (6 reads, 3 kb). Each time it costs one fill,
  about 0.2 ms against a 90 ms `polish`.

## Stage 2: pair-HMM likelihood (`likelihood.mojo`)

Each of up to `likely_rounds` rounds, over the voters (the members that are not outliers), works as follows.

1. Fill the paths. Stop if at least 20 letters are inserted and more than 70% of them copy a neighbour.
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
   voter covers only part of it.
5. `_score_likely_read`, per segment and per distinct read:
   - It fills scaled forward and backward matrices in the same bands, with the read pinned at the segment's ends.
   - Each column is divided by its maximum, and the log of that maximum is kept.
   - Each edit's gain is log P(after) minus log P(before) for the segment.
6. `_pick_likely_edit` takes a segment's single best gain above `MIN_GAIN` (0.01). An insertion that lengthens a run
   needs at least `RUN_GAIN` (1.0).
7. The stage stops when no edit is taken, or when the new consensus equals the one two rounds back. **It never undoes
   a round.**

Threads: the same two parallel paths as stage 1. Each distinct read's gains are scored once and then summed in
member order, so the Float64 sums do not depend on the thread count.

Invariants and the tests that check them:
- **Gains equal the forward oracle.** On one segment whose reads' bands cover their whole matrices, each edit's gain
  equals the change in summed log-likelihood under an unbanded forward algorithm (`_log_likelihood`), within 1e-9
  nats, at random rates: `test_verify_likelihood_gains_equal_the_forward_oracle`. The oracle is itself checked: the
  probabilities of every read up to 5 letters sum to at most 1, and to within 1e-4 of it
  (`test_verify_oracle_likelihood_is_a_distribution`).
- **The likelihood does not fall.** After one round, the reads' summed log-likelihood, under the rates that round
  estimates, is not below the input's: `test_verify_one_likelihood_round_never_lowers_the_likelihood`. With 20
  rounds, 150 random cases never fell either, judged under the input's rates. That is not guaranteed, since nothing
  undoes a round.
- **Known breach** (B4, `repro_polish.mojo`). Take a spanning read with a 152–172 letter insertion at the start of a
  segment. Its backward cell at column 0, read offset `first`, underflows to 0 against its column's maximum, so
  `base` is -1e300. Its forward matrix survives, so every gain that read gives the segment is about +1e300. The stage
  then prepends a letter every round: 8 A's in the reproducer.

## Stage 3: homopolymer run lengths (`run_lengths._runs`, `homopolymer.mojo`, only when a model is loaded)

- Each run of at least two copies of one of A, C, G or T is handled separately.
- `_run_lengths` collects the length each voter reports. A voter counts when its alignment spans the run and one
  letter either side, its letters between the flanks are the run's letter alone, and the letters at the flanks
  differ from it. Its strand comes from `strands`, or `STRAND_UNKNOWN` when `strands` has no entry for it.
- If `reads_say_one` holds (at least 3 lengths of 0 or more, with a lower median of 1), the run becomes one letter.
- Otherwise, if the model covers the median length, the run takes `most_likely`'s length when that is 2 or more.
- Other letters, such as N, are left alone.
- Invariant: the output, run-length compressed, equals the input run-length compressed, because only run lengths
  change: `test_verify_runs_change_only_run_lengths`.

### `HomopolymerModel`

`parse` reads shasta2's csv:

- One header line, then one line per (base, strand, left, right, n, m).
- The table is flat, of size `4 * 2 * 25 * n_count * m_count`.
- Every row must be whole, every flank row must have its `*` row, and every base and strand must have `*` rows.
- The prior is the `*` rows' counts per n, pooled over bases and strands, plus one for each n present.
- `by_n` and `start` are precomputed for strands 0, 1 and unknown. Unknown averages the two strands' probabilities.

`most_likely` chooses n as follows:

- It returns the argmax over the possible n of log P(n) plus the sum of log P(m | n), taking the shorter n on ties.
  An n is possible when both strands have a row for it, the flanks' own or the `*` row.
- Lengths past the largest m are clamped to it. **A length of -1 is clamped to 0** (B3).
- A valley rule then overrides the argmax. With at least 3 reads and one length seen 3 times or more, if the argmax
  has no reads while both sides have peaks, or is a sharp dip, the best-scoring n held by at least half the peak
  count wins instead. The docstring does not mention this rule.

Invariants and the tests that check them:
- **`most_likely` matches a brute-force search.** On 3,000 random inputs it equals a brute-force argmax over a model
  that the test parses itself: Mojo's `atof`, the prior and the flank fallback written from the documentation, all
  strands. The inputs are chosen so the valley rule cannot fire, and near ties are skipped:
  `test_verify_most_likely_matches_a_brute_force_over_the_csv`.
- **Parsing is not correctly rounded** (B5). `_Fields.decimal` adds 0.1^k one digit at a time. On the HiFi model,
  29,896 of 76,092 values differ from Python's `float()` by up to 3 ulp. Over 995,600 `most_likely` calls, no choice
  changes.
- **Memory grows with the run lengths** (B6). The table is n by m, and `MAX_RUN` is 1000. An 86-byte csv with
  n = m = 1000 peaks at 1.58 GB before it is refused. A valid 231 KB model with n = 1000 peaks at 3.95 GB:
  `table` holds 200 M floats and `by_n` 303 M.

## Helpers

`_periods`, `RepeatMask.covers`, `_segments` and `_sites` each match a brute-force version of their definition:
`test_verify_periods_mask_and_sites_match_brute_force`.

## Threads

`polish` gives the same letters at 1, 2, 4 and 8 threads, and `polish_with_scratch` gives the same with one reused
scratch and aligner, in every one of these cases (`test_verify_polish_is_the_same_at_every_thread_count`):

- many segments;
- one tandem array of 1,500 letters that dominates a single segment, which takes the flattened path;
- reads with many run-length errors;
- one-sided reads and duplicates;
- the HiFi model with strands 0, 1 and unknown.

## Reproducers (`tests/repro_polish.mojo`, each fails on the current code)

| Test | Bug | Observed |
|---|---|---|
| `test_b1_inside_reads_are_aligned_whole` | `INSIDE` members are aligned `GLOBAL` | 3 spanning reads equal the consensus, and 6 `INSIDE` reads are exact copies of its middle 80%. The consensus loses letters at both ends. |
| `test_b3_most_likely_counts_a_missing_length_as_zero` | -1 is read as m = 0 | 50 lengths of -1 beside one 3 give 50 (the model's longest), where 3 alone gives 3. |
| `test_b4_a_long_insertion_at_the_start_underflows_the_likelihood` | `base` underflows | 8 A's are prepended to a 600-letter consensus. |
| `test_b5_model_values_are_not_correctly_rounded` | digit-by-digit decimal parse | `-31.6376` reads as -31.637600000000003. |
| `test_b6_one_model_line_allocates_gigabytes` | n·m table | Peak RSS is over 1 GB for an 86-byte csv. |
| `test_b2_polish_checks_anchors_length`, `test_b2_polish_checks_member_indices` | no argument checks | The process aborts on an out-of-bounds index (run each with `--only`). |
