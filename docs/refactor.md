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
| Bug fix | may change | its own commit: a test, the gate's differences explained, held-out region cases, pgphaseMojo's gate |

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
2. **Duplicates collapsed** where one copy already does the job: done for the serial arms that repeat a parallel
   worker using the worker's own scratch (`_Paths.fill`, polish, likelihood, `align_pinned`'s windows,
   `_align_snapshot_batch`). Kept: serial arms that use the caller's aligner (clustered, phased, consensus), since
   folding them would build an aligner per call on pgphase's one-thread path. Floats stayed bit-exact (gate).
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

Open (confirmed, not fixed; `docs/design.md`, "Known limitations, all stages"):

- Pinning loses to the full DP on 0-12% of reads in repeats (`experiments/validate/pinned_dp_loss.mojo`).
- The RMQ chaining's tie rule is unchecked: no parity input makes an exact tie.
- `reverse_complement` turns U into A, though U is no base elsewhere (met only under `-s`).

Not bugs: EXTENSION scores as abPOA -m 2 does (below 0 when nothing pays; the docstring overstates); N is a
mismatch (abPOA scores it 0); the CIGAR walkers take karan's CIGARs alone (stated); nested `spread` ran 300 rounds
without a hang; `Trace()` per pinned read costs under 1% normally.
