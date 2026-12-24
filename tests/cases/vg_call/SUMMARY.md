# `vg call` Non-Homopolymer Hard-Region Q100 Truth Test Suite

Curated by `scripts/cases/curate_vg_call_hard.py` from all **46,762** real `vg call`
window strands (`chr20`: 30,270; `chr21`: 16,492; Q100 truth haplotypes, `pinned=False`,
`polish_rounds=50`, `likely_rounds=20`), focusing **outside homopolymers** on VNTRs,
STRs, compound repeats, complex SVs/het indels, and non-repeat complex loci.

Strict curation filters:
- **Zero pure homopolymer run-length `xfail` diffs** across all `hard_*.json` and `xfails_baseline.json`.
- **No HP-dominated truth sequences** (`max_hp < 0.35 * len`, and for `len <= 60`, `max_hp < 7`).
- **`len(truth) >= 12`** for all non-annotated strata (compact real regions, `<= 2,500 bp` reads, `<= 40` reads).

| File | Description | Pass | Xfail | Total | Size (KB) |
|---|---|---:|---:|---:|---:|
| `controls_pass.json` | Wave 1 baseline passing controls (plegma beats vg_vote) + Wave 4 promotions | 11 | 0 | 11 | 80.8 |
| `xfails_baseline.json` | Wave 1 baseline non-HP xfail targets (pruned pure-HP diffs) | 1 | 11 | 12 | 144.1 |
| `hard_vntr_annotated.json` | Real vg call strands overlapping annotated hardset/chr20.tsv VNTR/STR/SAT loci (non-HP diffs, <=2.5kb reads). | 12 | 4 | 16 | 307.4 |
| `hard_vntr_tandem.json` | Tandem VNTRs (period 6-50 bp, >=2 distinct motif bases), strictly non-HP diffs. | 16 | 20 | 36 | 795.9 |
| `hard_str_dinuc_trinuc.json` | Dinucleotide and trinucleotide STRs (period 2-3 bp), strictly non-HP diffs. | 14 | 18 | 32 | 967.3 |
| `hard_str_tetra_penta.json` | Tetranucleotide and pentanucleotide STRs (period 4-5 bp), strictly non-HP diffs. | 12 | 16 | 28 | 558.8 |
| `hard_compound_repeats.json` | Compound and interrupted repeats (>=2 distinct non-HP repeat motifs per window), strictly non-HP diffs. | 12 | 16 | 28 | 370.2 |
| `hard_complex_sv_het.json` | Complex structural variants and large heterozygous indels (|h1-h2| >= 15 bp or non-HP d >= 5). | 13 | 17 | 30 | 802.9 |
| `hard_nonrepeat_complex.json` | Non-repeat, non-HP complex loci (max_hp <= 6, no STR/VNTR, MNV/clustered SNV/complex indel). | 12 | 16 | 28 | 338.1 |

**Total `vg_call` registry**: **221** unique real Q100-truth cases (**103 pass**, **118 xfail**), **4365.5 KB** on disk.

Run with:
```bash
python3 -I scripts/cases/run_cases.py --categories vg_call --strict-xpass
```

## Full 46,762-Strand Non-HP Breakdown (`14db8ca`)

- **Total exact (pass)**: `28,315` (`1,488` beat `vg_vote`/`called`: `324` VNTR, `262` STR, `335` mid/long non-repeat, `10` het SV, `557` short)
- **Total non-exact (`18,447`)**: `5,387` pure HP-only diffs (**excluded from hard suite**), **`13,060` non-HP diffs** (`1,865` VNTR, `1,820` STR, `923` complex SV/het, `1,735` mid/long non-repeat, `6,717` short)

## Full 46,762-Strand Ablation (`chr20` + `chr21`)

| Configuration | `chr20` exact / edits | `chr21` exact / edits | Total exact / edits | vs `vg_vote` |
|---|---:|---:|---:|---:|
| Baseline (`v0_main`) | 18,158 / 44,796 | 10,030 / 23,100 | 28,188 / 67,896 | `+1,408 / -6,568` |
| `--likely 0` (no pair-HMM) | 18,152 / 44,981 | 9,971 / 23,300 | 28,123 / 68,281 | `+1,523 / -6,647` |
| Wave 4 (`a51c221`: `MIN_OUTLIER_SPAN=20` + `MIN_LIKELY_LEN=20`) | 18,249 / 44,387 | 10,065 / 22,931 | 28,314 / 67,318 | `+1,588 / -6,369` |
| `14db8ca` (`max_read_len` + `MAX_COPYING_DEL_LEN=60`) | 18,247 / 44,356 | 10,068 / 22,898 | 28,315 / 67,254 | `+1,586 / -6,361` |
| **Shipped** (`_without_outliers` all-`BOTH` majority guard) | **18,250 / 44,281** | **10,067 / 22,903** | **28,317 / 67,184** | **`+1,588 / -6,359`** |
| Wave 4 + HiFi Homopolymer Model | **18,406 / 44,097** | **10,141 / 22,774** | **28,547 / 66,871** | **`+1,606 / -6,175`** |
