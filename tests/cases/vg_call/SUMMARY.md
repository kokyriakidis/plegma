# `vg call` Hard-Site Q100 Truth Test Suite

Curated by `scripts/cases/curate_vg_call_hard.py` from all **46,762** benchmarked real `vg call`
window strands (`chr20`: 30,270; `chr21`: 16,492; Q100 truth haplotypes, `pinned=False`,
`polish_rounds=50`, `likely_rounds=20`).

| File | Description | Pass | Xfail | Total | Size (KB) |
|---|---|---:|---:|---:|---:|
| `hard_insertion_span0.json` | Hard `span == 0` insertion & empty-mix sites | 14 | 14 | 28 | 28.7 |
| `hard_tiny_span1_2.json` | Hard `1-2 bp` SNP, deletion, and empty-mix sites | 14 | 14 | 28 | 28.2 |
| `hard_short_span3_10.json` | Hard `3-10 bp` indel, short repeat, and HP sites | 12 | 12 | 24 | 25.8 |
| `hard_mid_span11_100.json` | Hard `11-100 bp` indel and compound repeat sites | 12 | 14 | 26 | 39.5 |
| `hard_long_non_hp9.json` | Hard `>100 bp` non-HP9 (`max_hp < 9`) sites | 10 | 16 | 26 | 385.5 |
| `hard_long_str_vntr.json` | Hard `>100 bp` STR/VNTR tandem repeat sites | 8 | 10 | 18 | 305.6 |
| `hard_het_indels.json` | Hard heterozygous indel (`|h1 - h2| >= 10 bp`) sites | 10 | 8 | 18 | 188.7 |
| `controls_pass.json` | Wave 1 baseline passing controls (`plegma` beats `vg_vote`) + Wave 4 promotions | 11 | 0 | 11 | 80.8 |
| `xfails_baseline.json` | Wave 1 baseline `xfail` targets | 0 | 17 | 17 | 297.9 |

**Total `vg_call` registry**: **196** unique real Q100-truth cases (**91 pass**, **105 xfail**), **1380.7 KB** on disk.

Run with:
```bash
python3 -I scripts/cases/run_cases.py --categories vg_call --strict-xpass
```

## Full 46,762-Strand Ablation (`chr20` + `chr21`)

| Configuration | `chr20` exact / edits | `chr21` exact / edits | Total exact / edits | vs `vg_vote` |
|---|---:|---:|---:|---:|
| Baseline (`v0_main`) | 18,158 / 44,796 | 10,030 / 23,100 | 28,188 / 67,896 | `+1,408 / -6,568` |
| `--likely 0` (no pair-HMM) | 18,152 / 44,981 | 9,971 / 23,300 | 28,123 / 68,281 | `+1,523 / -6,647` |
| Wave 4 (`a51c221`: `MIN_OUTLIER_SPAN=20` + `MIN_LIKELY_LEN=20`) | 18,247 / 44,393 | 10,067 / 22,929 | 28,314 / 67,322 | `+1,588 / -6,371` |
| Wave 4 + HiFi Homopolymer Model | **18,406 / 44,097** | **10,141 / 22,774** | **28,547 / 66,871** | **`+1,606 / -6,175`** |

## Key Hard-Site Root-Cause Findings (52 `xfail`s inspected)

- **11 / 52**: uniform pair-HMM (`_likely`) over-extends STRs/HPs past exact `edit` truth (10 broke `d_edit=0`), e.g. `chr21_16756434_16756457` (22 bp -> 30 bp, longest read 24 bp; HiFi model restores `d=1`). Disabling `_likely` globally hurts (`-191 exact / +959 edits` across 46,762 strands), so `_likely` stays enabled.
- **26+ / 52**: irreducible read noise / HP-length bias where truth is not the `sum_ed` minimizer (`hifi_model` fixes/improves 15/52 cases overall, 3 worse).
- **4 / 52**: greedy edit-polish local minimum on compound STRs (`sum_ed(edit) > sum_ed(truth)`).
- **11 / 52**: window-boundary `d=1..2` edits optimal under edit distance (`sum_ed(edit) <= sum_ed(truth)`).
- **8 calibrated `xfail`s** (`allow_empty: true`): ~50/50 empty-mix sites where `plegma` outputs `""`.
