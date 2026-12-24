# plegma Regression Case Registry

This directory stores per-category regression cases in `tests/cases/<category>/<name>.json`.
Cases are validated by `scripts/cases/schema.py` and executed in parallel by
`scripts/cases/run_cases.py` (defaulting `--jobs` to `os.cpu_count() or 1`).

## Categories

- `vg_call` — failing `vg call` loci (e.g. empty-read robustness, graph consensus bugs)
- `regions` — HG002 / VNTR region regressions
- `poa` — general partial-order alignment (`plegma poa`, `msa`, `gfa`)
- `ref` — reference-anchored MSA (`plegma ref`, flanked/pinned)
- `clustered` — diploid/multi-haplotype clustering (`clustered_consensus`)
- `phased` — already-phased consensus (`phased_consensus`)
- `polish` — edit-distance and pair-HMM polishing regressions
- `homopolymer` — homopolymer model repair regressions
- `capi` — C API / Python binding edge cases

## Schema

Each JSON file under `tests/cases/<category>/<name>.json` may be either:
- a single case object, or
- a collection object with `category` (optional, inferred from folder name) and `cases` (non-empty list).

Each case object has:

- `id`: unique identifier matching `^[a-z0-9_]+$`.
- `description`: non-empty human-readable description.
- `status`: `"pass"` (must satisfy all expectations) or `"xfail"` (known failure; flips to `XPASS` once fixed).
- `kind`: one of `"consensus"`, `"poa"`, `"ref"`, `"clustered"`, `"phased"`.
- `source` (optional): provenance note (locus, dataset, or bug id).
- `input`:
  - `sequences`: list of DNA strings (may include `""` for empty-read tests).
  - `anchors` (optional): per-read `"both"`, `"left"`, `"right"`, `"inside"` (or `0..3`).
  - `strands` (optional): per-read `0`, `1`, `2`, or `null`.
  - `haplotypes` (required for `kind: "phased"`): per-read `-1`, `0`, `1`, or `null`.
  - `flanks` (optional, for `ref`): `[left_flank, right_flank]`.
  - `options` (optional): `pinned`, `polish_rounds`, `likely_rounds`, `max_clusters`, `min_freq`,
    `homopolymer_model`, `min_cover`, `band_b`, `band_f`, `band_max`, `threads`, `batch_size`,
    `output_mode`, `include_consensus`, `backend` (`"capi"` or `"cli"`).
- `expect`:
  - `consensus` (list of expected output strings)
  - `exact_any` (non-empty list of acceptable output strings)
  - `max_edit_distance` (int >= 0)
  - `max_width_ratio` (float > 0, `max(len(out)) / max(len(in))`)
  - `min_parts` / `max_parts` (int >= 0)
  - `allow_empty` (bool)
  - `must_be_deterministic` (bool)
  - `allow_error` (bool)

## Running Cases

```bash
python3 -I scripts/cases/run_cases.py
python3 -I scripts/cases/run_cases.py --categories poa,vg_call --status pass
python3 -I scripts/cases/run_cases.py --backend cli
python3 -I scripts/cases/run_cases.py --strict-xpass
python3 -I scripts/cases/run_cases.py --audit-coverage
```

## The `xfail -> pass` Loop

1. Capture a real failure or red-team edge case with `status: "xfail"` (via `scripts/cases/capture_case.py`).
2. Confirm `run_cases.py` classifies it as `XFAIL` (a crash or unexpected empty output on an `xfail` case reports `CALIBRATION_FAIL`).
3. Fix the underlying bug in `plegma`.
4. Re-run `python3 -I scripts/cases/run_cases.py --strict-xpass`: the case flips to `XPASS`.
5. Promote `status` from `"xfail"` to `"pass"` so it guards against regressions permanently.

## Helper Scripts

- `scripts/cases/capture_case.py`: captures a FASTA file or failing `vg_call` row JSON into `tests/cases/<category>/<id>.json`.
- `scripts/cases/perturb.py`: deterministic stdlib-only read-set perturbation engine (`shuffle_order`, `flip_strand`, `downsample`, `inject_empty`, `hp_jitter`, `drop_anchor`, `inject_foreign`, `truncate_reads`).
- `scripts/cases/redteam.py`: parallel perturbation sweeper classifying outcomes as `RESILIENT`, `BOUNDED_DEGRADATION`, `EXPECTED_EMPTY`, `CRASH_OR_EMPTY`, or `SILENT_CORRUPTION`.
- `scripts/cases/curate_vg_call_hard.py`: curates the strictly non-homopolymer `vg_call` hard-region suite (VNTRs, di/tri/tetra/penta STRs, compound repeats, complex SVs/het indels, non-repeat complex loci) with zero pure-HP-diff `xfail`s and writes `tests/cases/vg_call/SUMMARY.md`.
- `scripts/cases/curate_vntr_regions.py`: curates real diploid HG002 VNTR/STR region cases (`tests/cases/regions/hard_vntr_diploid.json`) and real HPRC/HG002 VNTR/SV reference-anchored MSA cases (`tests/cases/ref/vntr_haplotypes.json`).
