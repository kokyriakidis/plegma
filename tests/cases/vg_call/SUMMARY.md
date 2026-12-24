# `vg call` Non-Homopolymer Actionable Hard-Region Suite

Curated by `scripts/cases/curate_vg_call_hard.py` from all **46,762** real `vg call`
window strands (`chr20`: 30,270; `chr21`: 16,492; Q100 truth haplotypes, `pinned=False`,
`polish_rounds=50`, `likely_rounds=20`).

Strict quality guarantees:
- **Zero pure homopolymer run-length `xfail` diffs** across the entire suite.
- **Zero HP-dominated truth sequences** (`max_hp < 0.35 * len`, and for `len <= 60`, `max_hp < 7`).
- **Zero irreducible `xfail`s**: every single `xfail` satisfies `se_plegma > min(se_h1, se_h2)` (genuinely suboptimal on the input reads).
- **Read-optimal VNTR/STR/SV `pass` guards**: representative loci where `se_plegma < se_truth` lock in the read-optimal consensus instead of mislabeling read bias as a bug.

| File | Exact Pass | Guard Pass | Actionable Xfail | Total | Size (KB) |
|---|---:|---:|---:|---:|---:|
| `controls_pass.json` | 11 | 0 | 0 | 11 | 80.8 |
| `xfails_baseline.json` | 1 | 0 | 1 | 2 | 4.7 |
| `hard_vntr_annotated.json` | 12 | 4 | 0 | 16 | 307.1 |
| `hard_vntr_tandem.json` | 14 | 8 | 16 | 38 | 915.5 |
| `hard_str_dinuc_trinuc.json` | 12 | 6 | 14 | 32 | 795.3 |
| `hard_str_tetra_penta.json` | 12 | 6 | 10 | 28 | 512.6 |
| `hard_compound_repeats.json` | 12 | 6 | 16 | 34 | 855.7 |
| `hard_complex_sv_het.json` | 12 | 6 | 0 | 18 | 352.1 |
| `hard_nonrepeat_complex.json` | 12 | 6 | 13 | 31 | 358.3 |

**Total `vg_call` registry**: **210** unique real cases (**98 exact pass**, **42 read-optimal guards**, **70 actionable xfail**), **4182.0 KB** on disk.

Run with:
```bash
python3 -I scripts/cases/run_cases.py --categories vg_call --strict-xpass
```

## Exhaustive `min(se_h1, se_h2)` Oracle Census (2691 non-HP failing strands, `len >= 12`, `<= 2.5 kb`)

- **`se_edit > se_truth` (edit-stage suboptimal)**: `3`
- **`se_edit <= se_truth < se_plegma` (pair-HMM degraded)**: `107`
- **Irreducible (`se_edit <= se_truth` and `se_plegma <= se_truth`)**: `2581` (excluded from `xfail`; representative sites kept as `pass` guards)

## Full 46,762-Strand Ablation (`chr20` + `chr21`)

| Configuration | `chr20` exact / edits | `chr21` exact / edits | Total exact / edits | vs `vg_vote` |
|---|---:|---:|---:|---:|
| Baseline (`v0_main`) | 18,158 / 44,796 | 10,030 / 23,100 | 28,188 / 67,896 | `+1,408 / -6,568` |
| `--likely 0` (no pair-HMM) | 18,152 / 44,981 | 9,971 / 23,300 | 28,123 / 68,281 | `+1,523 / -6,647` |
| Wave 4 (`a51c221`) | 18,249 / 44,387 | 10,065 / 22,931 | 28,314 / 67,318 | `+1,588 / -6,369` |
| `14db8ca` (`max_read_len` + `MAX_COPYING_DEL_LEN=60`) | 18,247 / 44,356 | 10,068 / 22,898 | 28,315 / 67,254 | `+1,586 / -6,361` |
| **Shipped `1116dec`** (`_without_outliers` all-`BOTH` majority guard) | **18,250 / 44,281** | **10,067 / 22,903** | **28,317 / 67,184** | **`+1,588 / -6,359`** |
| Wave 4 + HiFi Homopolymer Model | **18,406 / 44,097** | **10,141 / 22,774** | **28,547 / 66,871** | **`+1,606 / -6,175`** |
