# Refactor: plan, gates and audit (2026-12-05)

The code brought to the house standard (`.claude/skills/mojo-syntax`, `references/idiomatic-mojo.md`), its duplication
removed, its long functions split along their own seams, and every stage given a test against an independent check.
The public surface stays: `plegma/__init__.mojo`'s exports, `capi/plegma.h` and `.hpp`, `python/plegma.py`, the CLI's
flags (pgphaseMojo, panStar and shasta2 pin them).

## Gates

Starting point c7b17d8: `pixi run test-all` passes (19 unit test files, region cases 0 worse, C API shared and static,
Python, 1,200 fuzz runs).

Each commit is one of three kinds, never mixed:

| Kind | Outputs | Check |
|---|---|---|
| Move, delete, rename, idiom | identical | `experiments/validate/gate.sh BASE OUT`, plus the touched module's tests |
| New test | identical (no library change) | the test, failing first where it guards a bug |
| Bug fix | may change | its own commit: a test, the gate's differences explained, region cases on the held-out chromosomes, pgphaseMojo's gate on the new pin |

`gate.sh` builds the CLI, the C API and `region_cases`, writes `golden.py`'s outputs (8,004 command runs and 200
library cases over fixed random inputs, with shasta2's homopolymer model too) and runs all 345,451 captured HG002
regions (chr6, chr12, chr18–21, with the HiFi model), then compares both byte for byte with BASE. The base at c7b17d8 is
/mnt/sdb/plegma-bench/refactor/base; it reproduces the stored `runall.tsv` of every chromosome, golden.py twice gives the
same bytes, and chr20 on 1 thread equals 10. Its times (10 threads): chr21 13 s, chr20 11 s, chr18 20 s, chr19 82 s,
chr12 25 s, chr6 64 s; peak 5.0 GB. `pixi run test-all` runs at each milestone.

## Plan, in order

1. **Dead code out.** Unused imports (graph `MATCH`/`MISMATCH`, poa `BOTH`, pins `Sketch`/`sketch`, phased
   `Alignment`, clustered `Placement`), `poa._Aligner`, `runs._read_lengths`, capi `_SIZE`, dead statements
   (`pinned.mojo` `if used_precomp: pass`, `join.mojo:447`, `chain.mojo:359`, `reference.mojo`'s `any_failed` scans),
   `likelihood.mojo:364`'s unreachable branch, `run_gain`, region_cases' unused EXPECTED compare.
2. **Duplicates collapsed** where one copy already does the job: the serial arms that repeat a parallel worker
   (`spread` runs inline with one worker) in `_Paths.fill`, polish, likelihood, `align_pinned`,
   `_align_snapshot_batch`; the worker-error scaffolding (keep the error, raise it, no serial recompute); the CIGAR
   digit parsers onto `cigar.mojo`; `_concat3`, `GAP`, `_haplotype_at`, the kernel's insertion scan, `topology`'s
   twins, `heaviest_path_into` onto `_bundle`. Floats must stay bit-exact: the gate decides.
3. **Idioms**, module by module: `match` over `elif` ladders, t-strings, `if case`/`guard case` over `.value()`,
   `clamp`, `@inline(.always)`, `comptime` masks, read-only `Span`/`ImmPointer` parameters, tuples over `mut`
   out-parameters, no shadowed builtins, trace text built only when tracing.
4. **Splits along existing seams**: `Workspace._align` (610 lines), `_likely` (602), `polish_with_scratch` (502),
   `clustered_consensus` (415), `_Paths.fill`, `align_pinned`, `poa_with_scratch` (its two branches); the snapshot
   batch from `poa.mojo` into `pinned.mojo`; `_lengthen_ties` into polish, `_sites` into bands.
5. **Tests against independent checks**: kernel traceback re-scored against its score, affine and linear scoring
   against the brute force, PREFIX/SUFFIX on branching graphs; pair-HMM gains against `experiments/msa/likelihood.py`;
   homopolymer polish changes run lengths only; `cluster_rows` partitions its rows; `align_pinned` no better than the
   full DP; untested CLI flags (`-B`, `-c`, `-M`, `-X`, `--batch`, `-t`) and C API failure paths.
6. **Docs**: stale comments and `docs/design.md` (old names, claims no harness backs) brought in step.

## Bugs found by the audit (each its own commit, after the refactor)

| | Where | What | Outputs |
|---|---|---|---|
| a | capi `plegma_options_init` | writes 72 bytes; a caller built on the 64- or 68-byte header is overrun | none |
| b | capi `band_f` | through Float32: 0.01 becomes 0.0099999998, so reads of 100 to 5,400 letters (multiples of 100) get a band one narrower than `plegma poa` | C API callers (shasta2) |
| c | `pinned.mojo` | `-B` (`band_max`) never reaches the pinned windows, the default `-S` path | reads over 5,400 letters |
| d | region `_pick_costs` | ignores `convex()`: `extend2` 0 makes karan raise; abPOA's affine form costs 1 a letter | non-default scoring |
| e | `poa`, `polish` | no check of `anchors`/`strands` lengths, members, options (out-of-bounds reads) | none |
| f | `cluster_rows` | row widths unchecked (out of bounds under `ASSERT=none`) | none |
| g | region `hap` | a label other than 1 or 2 writes past a 4-element list | none |
| h | `heaviest_path_into` | `score`/`next` not reset: a partial `Topology` with reused scratch follows a stale chain | none internally |
| i | bands `_align_one` | an `INSIDE` read aligned GLOBAL (placement uses INFIX) | direct `polish` callers |
| j | region `_polish_thin` | with `max_clusters` 3 a thin third cluster's reads are dropped | `max_clusters` > 2 |
| k | graph `msa` | an all-gap column moves (`from_msa(["AC-G","AC-G"]).msa()` gives `A-CG`) | `poa -i` |
| l | `Trace()` | reads the environment per read, in worker threads too | speed |
| m | CLI vs C API | IUPAC letters kept by the CLI, made N by the C API | reads with R, Y, ... |

To check against the source before fixing: EXTENSION never offering the empty extension (abPOA `-m 2`), `base_code`
mapping U to 4 (minimap2), `guide_order` keys under `k + w` letters, `_score_likely_read` underflow, region's binomial
underflow at n >= 1075, region's length guard on the first read only.
