# `vg call` Hard-Site Q100 Truth Test Suite

Curated by `scripts/cases/curate_vg_call_hard.py` from all **46,762** benchmarked real `vg call`
window strands (`chr20`: 30,270; `chr21`: 16,492; Q100 truth haplotypes, `pinned=False`,
`polish_rounds=50`, `likely_rounds=20`).

| File | Description | Pass | Xfail | Total | Size (KB) |
|---|---|---:|---:|---:|---:|
| `hard_insertion_span0.json` | Hard `span == 0` insertion & empty-mix sites | 14 | 14 | 28 | 28.7 |
| `hard_tiny_span1_2.json` | Hard `1-2 bp` SNP, deletion, and empty-mix sites | 14 | 14 | 28 | 28.2 |
| `hard_short_span3_10.json` | Hard `3-10 bp` indel, short repeat, and HP sites | 12 | 12 | 24 | 25.8 |
| `hard_mid_span11_100.json` | Hard `11-100 bp` indel and compound repeat sites | 13 | 13 | 26 | 39.5 |
| `hard_long_non_hp9.json` | Hard `>100 bp` non-HP9 (`max_hp < 9`) sites | 10 | 16 | 26 | 385.5 |
| `hard_long_str_vntr.json` | Hard `>100 bp` STR/VNTR tandem repeat sites | 8 | 10 | 18 | 305.6 |
| `hard_het_indels.json` | Hard heterozygous indel (`|h1 - h2| >= 10 bp`) sites | 10 | 8 | 18 | 188.7 |
| `controls_pass.json` | Wave 1 baseline passing controls (`plegma` beats `vg_vote`) + Wave 4 promotions | 11 | 0 | 11 | 80.8 |
| `xfails_baseline.json` | Wave 1 baseline `xfail` targets | 0 | 17 | 17 | 297.9 |

**Total `vg_call` registry**: **196** unique real Q100-truth cases (**92 pass**, **104 xfail**), **1380.7 KB** on disk.

Run with:
```bash
python3 -I scripts/cases/run_cases.py --categories vg_call --strict-xpass
```

## Full 46,762-Strand Ablation (`chr20` + `chr21`)

| Configuration | `chr20` exact / edits | `chr21` exact / edits | Total exact / edits | vs `vg_vote` |
|---|---:|---:|---:|---:|
| Baseline (`v0_main`) | 18,158 / 44,796 | 10,030 / 23,100 | 28,188 / 67,896 | `+1,408 / -6,568` |
| `--likely 0` (no pair-HMM) | 18,152 / 44,981 | 9,971 / 23,300 | 28,123 / 68,281 | `+1,523 / -6,647` |
| Wave 4 (`a51c221`: `MIN_OUTLIER_SPAN=20` + `MIN_LIKELY_LEN=20`) | 18,249 / 44,387 | 10,065 / 22,931 | 28,314 / 67,318 | `+1,588 / -6,369` |
| Candidate B (`max_read_len` cap on `BOTH`-anchored `_likely`) | 18,247 / 44,386 | 10,067 / 22,923 | 28,314 / 67,309 | `+1,588 / -6,369` |
| **Candidate B+C** (`max_read_len` + `MAX_COPYING_DEL_LEN=60`) | **18,247 / 44,356** | **10,068 / 22,898** | **28,315 / 67,254** | **`+1,586 / -6,361`** |
| Wave 4 + HiFi Homopolymer Model | **18,406 / 44,097** | **10,141 / 22,774** | **28,547 / 66,871** | **`+1,606 / -6,175`** |

## Rejected Hypotheses (Evaluated on 46,762 `vg call` Strands + 5,869 HG002 Aardvark Regions)

| Hypothesis | 46,762 `vg call` (exact / edits / vs `vg_vote`) | HG002 5,869 Aardvark | Reason Rejected |
|---|---|---|---|
| Guard 1A (global `copying+copying_del > 0.7*(I+D)` break) | 28,324 / 67,174 / `+1,587,-6,341` | **9 worse, 9 better** (`chr12:97961394` 141→201) | Shut off `_likely` on long multi-kb regions, losing flank edits |
| Guard 1C (`no_run_grow` on `copying_del`) | 28,298 / 67,374 / `+1,578,-6,392` | — | Blocked legitimate +1 bp homopolymer fixes |
| Guard 1D (`pd_cap` frozen at round 0) | 28,309 / 67,263 / `+1,586,-6,365` | **1 worse, 1 better** (`chr12:97961394` 141→150) | Failed `0 worse` gate on HG002 regions |
| Candidate A (`block_copy[b] < RUN_GAIN`) | 28,314 / 67,318 / `+1,588,-6,369` | — | Complete no-op (all `block_copy` edits already `>= 1.0` nat) |
| Fix 2 (`_escape_local_min` top-2 reads) | 28,257 / 67,446 / `+1,619,-6,511` | — | Hurt even for `len >= 5` (+6 edits) and `len < 5` (+122 edits) |

## Key Hard-Site Root-Cause Findings (52 `xfail`s inspected)

- **11 / 52**: uniform pair-HMM (`_likely`) over-extends STRs/HPs past exact `edit` truth (10 broke `d_edit=0`), e.g. `chr21_16756434_16756457` (22 bp -> 30 bp, longest read 24 bp; HiFi model restores `d=1`). Disabling `_likely` globally hurts (`-191 exact / +959 edits` across 46,762 strands), so `_likely` stays enabled.
- **26+ / 52**: irreducible read noise / HP-length bias where truth is not the `sum_ed` minimizer (`hifi_model` fixes/improves 15/52 cases overall, 3 worse).
- **4 / 52**: greedy edit-polish local minimum on compound STRs (`sum_ed(edit) > sum_ed(truth)`).
- **11 / 52**: window-boundary `d=1..2` edits optimal under edit distance (`sum_ed(edit) <= sum_ed(truth)`).
- **8 calibrated `xfail`s** (`allow_empty: true`): ~50/50 empty-mix sites where `plegma` outputs `""`.
