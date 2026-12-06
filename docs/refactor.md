# Refactor: plan, gates and audit (2026-12-05 and 2026-12-06)

The code brought to the house standard (`.claude/skills/mojo-syntax`, `references/idiomatic-mojo.md`), its duplication
removed, its long functions split along their own seams, and every stage given a test against an independent check.
The public surface stays: `plegma/__init__.mojo`'s exports, `capi/plegma.h` and `.hpp`, `python/plegma.py`, the CLI's
flags (pgphaseMojo, panStar and shasta2 pin them).

There were two rounds. The first (2026-12-05, c7b17d8 to 956d444) is the plan below and the stage review. The second
(2026-12-05 and 06, 956d444 to be10f2a) finished the plan's splits, made three speed fixes, measured block coverage
and fixed what a second review found ("Second round", at the end).

## Gates

Each commit is one of three kinds, never mixed:

| Kind | Outputs | Check |
|---|---|---|
| Move, delete, rename, idiom | identical | `experiments/validate/gate.sh BASE OUT`, plus the touched module's tests |
| New test | identical (no library change) | the test, failing first where it guards a bug |
| Bug fix | may change | its own commit: a test, the gate's differences explained, held-out region cases, pgphaseMojo's gate |

`gate.sh` copies the working tree, builds the CLI, the C API and `region_cases` there, writes `golden.py`'s outputs
and runs all 352,922 captured HG002 cases (chr6, chr12, chr18–21: each chromosome's `named.fa`, with the HiFi
model), then compares both byte for byte with BASE.

`golden.py` (200 cases, seed 1, with the HiFi model) writes, since d7b2520, 13,453 command runs (9,805 before) and
four library files:

- every option set of `plegma poa` and `plegma ref` over 200 fixed random inputs (reads, repeats, anchored local
  assemblies, lower case, N, reverse strands), the POA at 1 and 4 threads and batches of 1 and 4;
- on a part of the cases, further options (scoring, band, `-c`, `-P`, `-q`, `-d 3`, `-a 1`, `-r 2` and `3`, `-i`,
  `-v`), the same records gzipped, as FASTQ and with CRLF, lists of files (`-l`, `-o`), diploid sets and local
  assemblies of one to three haplotypes through `plegma poa`, references the other sequences replace a stretch of,
  and long rearranged sequences, pinned;
- the command line's own answers (`cli_*`: help, version, every refused value, files missing, malformed or empty);
- `PLEGMA_TRACE`'s lines (`trace_*`, and `library_trace` for the library's);
- `library` (the consensus, clustered and phased calls on 1 thread and 4, without a model and with it),
  `library_more` (the library's other arguments: anchors, strands, cluster limits, haplotype labels in part or none,
  a reused scratch, the batch calls, a model's parsing) and `library_capi` (the C API called as no wrapper calls it:
  null and out-of-range arguments, options of other sizes, results read past their end).

The files it wrote before the widening are the same bytes (d7b2520). The widening was driven by coverage: the gate
ran 78% of the blocks before it (2,169 of 2,786 at e7a04f3; "Coverage", below).

The base is /mnt/sdb/plegma-bench/refactor/w3, made with the widened `golden.py` at the commit that restored
`join_sides`' reason line (the first widened base, w0 at d7b2520, differs from it in nine trace files). Its region runs
are those of the first base (c7b17d8, /mnt/sdb/plegma-bench/refactor/base) but for the two cases the first round's fixes
moved (chr19:57873332 and chr20:66206004, notes 1 and 3 below). The first base reproduced the stored `runall.tsv`
of every chromosome, `golden.py` run twice gave the same bytes, and chr20 on 1 thread equalled 10. Times of w0's
region runs (10 threads, one run, other jobs on the machine): chr21 12 s, chr20 7 s, chr18 15 s, chr19 67 s,
chr12 14 s, chr6 36 s; peak 4.6 GB. `pixi run test-all` runs at each milestone (19 unit test files at c7b17d8, 34 at
be10f2a; the region cases 0 worse; the C API shared and static; Python; 300 fuzz cases, 1,200 runs).

## Plan, in order

Every step is done. What each became:

1. **Dead code out.** Done in f8e08a8: unused imports (graph `MATCH`/`MISMATCH`, poa `BOTH`, pins `Sketch`/`sketch`,
   phased `Alignment`, clustered `Placement`), `poa._Aligner`, `runs._read_lengths`, capi `_SIZE`, dead statements,
   `likelihood.mojo`'s unreachable branch, `run_gain`, region_cases' unused EXPECTED compare. The second round
   removed guards that cannot fire as it met them (65c98b3: the traceback's insertion branch at cell 0, now a
   `debug_assert`; 481a791: the symmetric k-mer check at an odd k, the penalty past the table, the seed filter's
   arm for a cap past 4,095, `_fix_bad_ends`' long-join arms, which run before any seed is flagged; 9295c99: the
   POA's branch for strays alone) and five locals `_align` no longer read (4a32263). More guards are argued dead
   and still there ("Open", at the end).
2. **Duplicates collapsed** where one copy already does the job. Done in 8a4eb9d and 7e99e1e for the serial arms
   that repeat a parallel worker using the worker's own scratch (`_Paths.fill`, polish, likelihood, `align_pinned`'s
   windows, `_align_snapshot_batch`). The second round added: a side's consensus written once (`_side_consensus`,
   for six copies) and `align_pinned`'s failed windows redone by its one serial loop (1e2c4ac); `_SegmentEdits` and
   `_applied` shared by both kinds of polishing round (f897e9a, 533f364); the band and segment helpers once, in
   `bands.mojo` (c1caa14); one window pairing for `pinned_pairing`'s three loops (`_append_window_pairing`,
   481a791). Kept: serial arms that use the caller's aligner (clustered, phased, consensus), since folding them
   would build an aligner per call on pgphase's one-thread path. Floats stayed bit-exact (gate).
3. **Idioms**, module by module: `match` over `elif` ladders, t-strings, `if case`/`guard case` over `.value()`,
   `clamp`, `@inline(.always)`, `comptime` masks and tables, read-only `Span`/`ImmPointer` parameters, tuples over
   `mut` out-parameters, no shadowed builtins, trace text built only when tracing. Done in 7e99e1e and, stage by
   stage, in 65c98b3, 481a791, 9295c99, c1caa14 and b030b42.
4. **Splits along existing seams.** Done, in the second round:

   | Function | Lines at 956d444 | At be10f2a | Commit |
   |---|---|---|---|
   | `Workspace._align` | 612 | 213 | f6550ef, 65c98b3 |
   | `_likely` | 468 | 73 | f897e9a |
   | `polish_with_scratch` | 450 | 69 | 5b6f23b |
   | `clustered_consensus` | 413 | 153 | 7582f6e, b030b42 |
   | `_Paths.fill` | 263 | 79 | f897e9a |
   | `align_pinned` | 258 | 124 | 1e2c4ac, 481a791 |
   | `poa_with_scratch` | 267 | 71 | 1e2c4ac |

   Their parts: `_align` is the row loop over `_reset`, `_link_rows`, `_init_start_row`, `_band`, `_claim`,
   `_RowScan`, `_End`, `_merge`, `_keep_choices` and `_release`. `_likely` and `_edit_rounds` each find the active
   segments (`_active_segments`), score their edits by task or by segment (`_likely_edits_by_task`,
   `_likely_edits_by_segment`; `_edits_by_task`, `_edits_by_segment`) and apply them (`_applied`).
   `polish_with_scratch` is `_check`, `_without_outliers`, `_edit_rounds`, then the ties, the likelihood and the
   runs. `clustered_consensus` calls `_assign_builders`, `_place_dropped`, `_reconcile_and_merge_pairs` and
   `_compact_clusters`. `_Paths.fill` is `_align_missing`, then `_unpack`. `align_pinned` takes its anchors from
   `_resolve_anchors` and its parallel windows from `_align_windows_parallel`. `poa_with_scratch` runs
   `_with_spanning` or `_without_spanning` (`_two_sides`, `_side_consensus`). (The plan counted 610, 602, 502 and
   415 lines at c7b17d8, before 8a4eb9d folded the serial copies.)

   Also split, beyond the plan: `cluster_rows` (7582f6e: `_het_columns`, `_first_mode`, `_modes`, `_k_modes`),
   `join_sides` (9295c99: `_pin_candidates`, `_end_overlap_candidates`, `_tandem_candidates`, `_pick_unambiguous`),
   `phased_consensus` (b030b42: `_spell_all_builders`, `_vote_by_sites`, `_build_pair`, `_reconcile_phased_runs`),
   `on_reference`'s slots (481a791: `_collect_slot_jobs`, `_apply_slot_sub`), the CLI's writers (b030b42), and
   `poa.mojo` itself into `poa.mojo`, `poa_types.mojo`, `poa_batch.mojo` and `poa_sides.mojo` (9295c99).

   Not as planned: the snapshot batch went from `poa.mojo` to `poa_batch.mojo`, not to `pinned.mojo`;
   `_lengthen_ties` stayed in `run_lengths.mojo` and `_sites` in `likelihood.mojo`. The longest function is now
   `_score_likely_read` (243 lines, one read's forward and backward matrices over a segment).
5. **Tests against independent checks.** Done in 3b9c71b, then the stage review's oracle files (d4ed78f, b335063,
   b6413a9, 1d359d5: 73 tests), then the second round's four files for the blocks no check ran (f015751).
6. **Docs.** `docs/design.md` rewritten stage by stage in 7bdea51, brought in step in 956d444 and again after the
   second round.

## Stage review (2026-12-05)

Five reviews, one per stage group in dependency order, each in its own copy of the tree with no library edits:
oracle tests that pass (`tests/test_verify_*.mojo`, `python/test_surfaces.py`, 73 tests: an unbanded scalar DP,
abPOA 1.5.7, minimap2 2.31 with a pin-printing patch, karan, an unbanded forward algorithm, spoa, brute force, each
test seen to fail under a mutation of the code it checks), and a reproducer per suspected bug, rerun before it was
accepted. Every fix is its own commit with its reproducer as a regression test (`tests/test_*_bugs.mojo`,
`python/test_surfaces.py`), failing on c7b17d8; the gate decides what else moved.

| Fixed | Commit | Outputs moved |
|---|---|---|
| `plegma_options_init` wrote 72 bytes into an older caller's 64 | 81f8283 | none |
| C API floats (band_f, two_lengths_db, min_freq) read as float32 | a657788 | (5) |
| region pick costs ignored affine scoring; binomial tail underflow past 1,074 reads | 99fd5d9 | none |
| `poa` checked no options, anchor counts or INSIDE reads | a2670f7 | none |
| polish: INSIDE aligned whole; no argument checks; likelihood underflow; length -1 as 0 | 85f6bd7 | (3) |
| U matched T in the kernel, not the graph; stale `heaviest_path_into` scratch; k = 32 shift | 24ec422 | none |
| `cluster_rows` widths; labels past 2; length guard on the first read; third cluster dropped | 354b75d | none |
| homopolymer model numbers 1-3 ulp off (not correctly rounded) | 7c9d5d1 | none |
| `-B` did not reach the pinned windows under `-S` (reads past 5,400 letters) | aa104c2 | none captured (4) |
| `_minimizer_keys` gave no keys to 19-28-letter reads | 779706f | (1) |
| no spanning read: one-sided reads tied on length went in input order | 876ff1c | (1) |
| `repeat_period` gave a period within its window, not the unit | a0bae53 | none |
| `from_msa(rows).msa()` moved columns no row orders (`plegma poa -i`) | 081dae3 | 527 golden MSAs reordered (2) |
| `plegma poa` kept IUPAC letters the C API makes N | 811e90b | none |
| with `strand`, clustered and phased placed reversed reads as given | 208d6d9 | none |
| one homopolymer-model line with n = m = 1000 allocated gigabytes (`MAX_RUN` 200 now) | 88a8c4a | none |

1. 779706f and 876ff1c were gated together: golden consensus outputs identical; MSA and GFA layouts of tied reads
   moved; one region moved, chr19:57873332-57881096, outside the benchmark.
2. Region runs and every consensus identical; each moved MSA (`-r 1`) has the same rows with the same columns in
   another order.
3. chr20:66206004 loses an AAAA none of its 11 reads carries (a likelihood underflow's +1e300 gains gone).
4. Such reads' DP narrows; no captured read reaches the cap.
5. The C API's consensus equals `plegma poa -r 0`'s on 200 of 200 golden cases (199 before).

Not bugs: EXTENSION scores as abPOA -m 2 does (below 0 when nothing pays; the docstring overstates); N is a
mismatch (abPOA scores it 0); the CIGAR walkers take karan's CIGARs alone (stated); nested `spread` ran 300 rounds
without a hang; `Trace()` per pinned read costs under 1% normally.

## Second round (2026-12-05 and 2026-12-06)

In order: the three speed fixes and the two measuring tools (b643c85 to e7a04f3), the plan's splits (f6550ef to
b030b42), the tests for the blocks no check ran (f015751), the fixes of what writing those tests found (1be02c3 to
a69b092), and the widened `golden.py` (d7b2520).

Six of the commits (7582f6e, 65c98b3, 481a791, 9295c99, c1caa14, b030b42) were made outside the session that kept
this record and verified afterwards: the gate was identical at b030b42, and the three unit tests they left failing
pass since the fixes below.

The splits were gated on the narrower `golden.py` of the time, so the widened one was run afterwards on the builds
of 956d444, of the session's last split (1e2c4ac with `cluster_rows`' split) and of b030b42: the first two are
identical file for file; b030b42 differs in nine trace files and nothing else. `join_sides` there returns before
its pins when a side is under `JOIN_LEAST` letters, so the two lines that said why (the chain's seeds; "not joined:
0 placings") were gone. The result is the same; the trace now says "not joined: a side of under 200 letters", and
the base was made again with it.

### Fixed

Each fix is its own commit with a regression test that failed at e7a04f3.

| Fixed | Commit | Test file | Outputs moved |
|---|---|---|---|
| `cluster_rows`: a row missing every differing column undid a split | 1be02c3 | `test_clusters_bugs.mojo` | none |
| `_binomial_upper_tail` at p = 1 gave 1 for k past n | 1be02c3 | `test_clusters_bugs.mojo` | none |
| `reverse_complement` turned U into A | a6a25f2 | `test_alphabet.mojo` | none |
| `guide_order` did not check k and w for one or two reads | 6e5f261 | `test_order_clusters.mojo` | none |
| kernel `PREFIX`: the start row was no end (1) | 7ae6684 | `test_kernel_graph_bugs.mojo` | none |
| `_apart_by_runs_alone`: pair and swap; `noise_run` 1; T against TTT (2) | 1c199c7 | `test_runs_bugs.mojo` | none |
| `poa`: a starting MSA without a letter gave an empty consensus | 40ccaec | `test_poa_bugs.mojo` | none |
| `plegma poa`: a `>` after a space counted as a FASTA header | 47efdf3 | `test_cover_surfaces.py` | none |
| `phased_consensus`: an unlabelled haplotype began as the other's copy | e788541 | `test_clusters_bugs.mojo` | none |
| `on_reference` refused long alike pairs from their lengths (karan) | a69b092 | `test_reference_bugs.mojo` | none |

1. An empty read was charged one node's deletion, and a read between two nodes joined by an edge scored below 0.
   The oracle of `tests/test_verify_kernel_graph.mojo` (`_oracle_between`) had the same gap and was given the same
   rule in 7ae6684.
2. The answer differed for a pair and its swap, so a merge could turn on the clusters' order; at `noise_run` 1 a
   run that went altogether counted; with a model at `noise_run` 2, T against TTT joined two clusters. The test of
   the last is in `test_clusters_bugs.mojo`, added by e788541:
   `test_one_letter_against_a_run_joins_the_clusters_at_noise_run_2_with_a_model`.

"None" is the gate's word for each: no golden output and none of the 352,922 captured cases. The golden files of
b030b42 (/mnt/sdb/plegma-bench/refactor/x1) and of d7b2520 (w0) are the same where both exist, and their region
runs are the same.

2775d6a removed one of f015751's tests
(`test_pairs_past_the_memory_allowed_raise_from_the_fallback_and_from_the_slots`): karan a77801a no longer refuses
its input, so the workers' `except` arms it reached are unrun again ("Open").

After the round, one more fault was found and fixed in karan: two application threads calling the shared library
at once, each with `threads > 1`, could hang or crash (2026-12-06; /mnt/sdb/plegma-bench/widen/concurrent_callers.py:
1 caller with 4 threads and 4 callers with 1 finished, 2 callers with 2 threads each left one hung). The runtime's
`parallelize`, entered from two foreign threads at once, leaves one blocked for good. karan 6df18c3 has `spread`
start its own threads (pthreads), and `deps/karan` moved to it. The reproducer then finishes 200 calls a caller at
1 × 4, 4 × 1, 2 × 2 (clustered, consensus, phased), 4 × 4 (phased) and 8 × 2 (clustered). Regression test:
`python/test_surfaces.py` `ConcurrentCallers.test_callers_at_once_each_with_threads_finish`, which times out on a
library built before the fix. Outputs moved: none (golden and all 352,922 cases against w0). Cost by `timing.sh`
(karan a77801a against 6df18c3, 3 runs, a busy machine, instructions): `regions` 388.11 to 388.05 G, `la` 48.90 to
48.89 G, `la_pinned` 91.92 to 91.91 G, `ref` 1,180.67 to 1,176.47 G; peak memory the same. A nested spread now
starts threads of its own (outer times inner).

### Efficiency

Outputs byte-identical throughout (the gate, and the md5 of every timed run). Measured by
`experiments/validate/timing.sh`: user-space instructions of every thread and child, the least of the runs, on 10
threads. Instructions repeated to 0.01–0.03% between runs, so they show any change in the work done; they do not
show the same instructions running slower. 956d444's library is /mnt/sdb/plegma-bench/refactor/o3 (5 runs) and
b030b42's is refactor/mod_clean (3 runs); the tables are /mnt/sdb/plegma-bench/timing/out/regions.txt, poa_ref.txt
and table.txt. Wall and CPU time are in the tables too, but the two builds were timed in separate sessions under
different load (3 against 35), so only instructions are compared here.

| Workload | 956d444 | b030b42 | Change |
|---|---|---|---|
| `regions`: pgphase's path, `region_cases` over chr21's 24,742 cases | 430.65 G | 387.12 G | −10.1% |
| `la`: shasta2's path, `plegma poa -l -N -H` over 2,094 local assemblies | 50.86 G | 48.78 G | −4.1% |
| `la_pinned`: the same, pinned (the default) | 99.36 G | 91.83 G | −7.6% |
| `ref`: pgrealign's path, `plegma ref -F` on 300 chr20 regions | 1,194.10 G | 1,179.67 G | −1.2% |

The three fixes found by profiling:

- b643c85. Guide order: the reads ranked once by content (`order._ranks`), where every tie compared two reads letter
  by letter. With the next two, 7.8% of `regions`' instructions (the commit's measurement).
- 0882faa. Homopolymer model: a number read in place, exact for up to 15 digits and `atof`'s otherwise. A one-file
  `plegma poa -H` with the 7.3 MB ONT model: 635M to 381M instructions (the commit's measurement).
- 702fff1. Polish paths: one worker tallies straight into `discord` and `cover`.

The rest came with the splits: f6550ef (the kernel's row scan shared by both arms, 2% of `la`), 481a791 (the index
as flat arrays, the gap penalties as a compile-time table), c1caa14 (identical reads grouped by hash, scratch
buffers reused, CIGAR runs outside a homopolymer run skipped whole), b030b42 (each pair of rows compared once in
`cluster_rows`).

Two profile facts, not acted on (perf, /mnt/sdb/plegma-bench/timing/prof, at 956d444's library):

- The pinned default costs 1.9 times the unpinned on shasta2's local assemblies, for byte-identical consensus
  sequences. A third of its samples are in chaining (`rmq_chains` 18%, `_walk` 15%). Chaining less, or not pinning
  reads this short, would change which alignments are taken.
- `plegma ref -F` on the largest repeat has 80% of its samples in karan's exact aligner inside the pinned windows
  (`DifferenceSweep.run` 50%, `traced_by` 30%). That time is karan's to lower.

### Coverage

Mojo's toolchain measures no coverage. `experiments/validate/coverage.py` marks the first statement of every
function and of every `if`, `elif`, `else`, `for`, `while`, `case`, `try`, `except` and `finally` block in a copy of
the tree with a call that sets a byte in a table every process maps shared; `coverage.sh` builds the copy, runs
`golden.py`, the regions (chr21 by default; both runs below added chr19) and the tests (`pixi run test`, the C
API's, Python's, the fuzzer) with a table each, and lists the blocks the gate does not run and the blocks nothing
runs. It cannot see: which instantiation
of a generic function ran (they share lines, so `_align` in 16-bit lanes marks the 32-bit one's blocks), one-line
bodies (`if x: return`), conditional expressions and comprehensions, and what runs at compile time (a function a
`comptime` value is made by and what it calls, a constructor callable with nothing).

| Run | Tree | Blocks | `golden.py` | Regions (chr21, chr19) | Tests | The gate misses | Every check misses |
|---|---|---|---|---|---|---|---|
| /mnt/sdb/plegma-bench/cov2 | e7a04f3 | 2,786 | 2,050 (73%) | 1,457 (52%) | 2,510 (90%) | 617 | 262 |
| /mnt/sdb/plegma-bench/cov3 | 7cc75af | 2,823 | 2,486 (88%) | 1,505 (53%) | 2,766 (97%) | 264 | 46 |

Between the two runs:

- f015751 added four test files for the 262 blocks no check ran, and reached and checked 225 of them:
  `tests/test_cover_pins_reference.mojo` (15 tests then, 14 since 2775d6a), `test_cover_poa_polish.mojo` (26),
  `test_cover_clusters.mojo` (19) and `python/test_cover_surfaces.py` (18 then, 19 since 47efdf3). Their oracles:
  minimap2 2.31 itself (`tests/data/pins_reference/cover_minimap2_2.31.tsv`, 17 cases written by
  `experiments/validate/cover_pins_cases.py`), a plain recomputation written in the test, haplotypes written in the
  test, karan's distance, the CLI against the library. The main tests were each seen to fail under a mutation of
  the block they reach (/mnt/sdb/plegma-bench/review2: `clusters_mutations.py`, `poa_mut1`, `poa_mut2`; not kept in
  the tree). Writing them found the defects under "Fixed".
- d7b2520 widened `golden.py` by what the gate did not run: its misses went from 637 to 265 in the measurement made
  while widening (/mnt/sdb/plegma-bench/widen), and are 264 at 7cc75af.
- The block count moved with the code (splits add functions; deleted guards remove blocks) and with what
  `coverage.py` skips (bc27e0e: constructors callable with nothing; be10f2a: what a `comptime` value is made by,
  and what that calls).

Every test file built marked in both runs. `pixi run test-all` passes at 7cc75af (34 unit test files and the region
cases, 0 worse; the C API shared and static; the three Python files; 300 fuzz cases, 1,200 runs), and again at 0752dbc
after commits `2842831`, `6509012`, `ecc3ff6`, and `0752dbc` (with `/mnt/sdb/plegma-bench/refactor/final` matching `w3`
byte for byte across all 352,922 HG002 regions and all golden files except the two empty-CIGAR cluster lines fixed in
`golden/library_more`).

### Open

- Pinning loses to the full DP on 0-12% of reads in repeats (`experiments/validate/pinned_dp_loss.mojo`).
- The RMQ chaining's tie rule is unchecked: no parity input makes an exact tie.
- N scores as a mismatch, and `EXTENSION`'s docstring overstates (both as in the first round: not bugs).
- **46 blocks no check runs** (/mnt/sdb/plegma-bench/cov3/all_missing.txt, at 7cc75af):
  - 13 need a fault injected: the `except` arms and the serial second attempts of `place_dropped`
    (`clustered.mojo`), `extract` (`order.mojo`), `run_pin_windows` (`pinned.mojo`), `fallback_worker` and `run_slot`
    (`reference.mojo`), `polish_cluster` (`cli/plegma_cli.mojo`), and the left side's retry in `_two_sides`
    (`poa_sides.mojo`).
  - 14 are guards argued dead and not deleted: in `chain._walk`, `pins._fix_bad_ends`,
    `pins._append_window_pairing` (3), `pinned.compute_pin_anchors`, `join._copy_join`, `join.repeat_period`,
    `polish._score_edit_read`, `polish._edit_rounds`, `runs._run_beside`, `region._polish_thin`,
    `cli/options._check` and `plegma_cli._most_frequent`.
  - 19 are the rest: `WindowScratch.prepare_consensus` (4 blocks; nothing called it, and it is deleted since), and
    single arms in `cluster_rows`, `consensus._run_locus`, `_score_likely_read`, `phased.mojo` (4),
    `_maybe_prefetch`, `runs.mojo` (5) and `seeds.radix_sort` (2). One is e788541's own arm: an unlabelled haplotype
    no unlabelled read goes to.

  `docs/design.md`, "Known limitations, all stages", says what each guard tests.
