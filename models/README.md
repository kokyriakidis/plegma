# Bundled Homopolymer Length Error Models

`plegma` bundles smoothed Shasta2-format homopolymer length error models (`base,strand,left,right,n,m,count,probability,logProbabilityDb`) for both major long-read chemistries, smoothed and extrapolated with [`scripts/smooth_hp_model.py`](../scripts/smooth_hp_model.py) (hierarchical Empirical Bayes with a Two-Piece Asymmetric / Skew discretized Student-t backbone and thresholded power-law negative drift `a * max(0, n - n0)^gamma`, mode-centered semi-scales, mean-calibrated bisection, `nu=2.5`, `alpha=300`, `sig_scale=1.0`, `eps=1e-4`, data-driven right-censoring detection, extended to `n=2..80`, `m=0..85`).

| File | Platform / Chemistry | Basecaller / Source | Size | SHA-256 |
|---|---|---|---:|---|
| `pacbio-revio-hifi-2026.csv.gz` | PacBio Revio HiFi (2026) | HG002 CHM13 chr20 self-calibrated (`pgphase` `hp_selfcal.cpp`, raw md5 `c2d54791f4f9636b8aa275230028f6b8`), smoothed with `smooth_hp_model.py --max-n 80 --max-m 85` | 1.6 MB | `24cc5d0c1c568e76a24749e485db3c1e79b12e8cf19722ddab4b160a13b08c7d` |
| `ont-r10.4.1-sup5.0.0.csv.gz` | ONT R10.4.1 SUP 5.0.0 | Shasta2 `HomopolymerModel-ONT-R10.4.1-sup5.0.0-2026-09-28.csv`, smoothed with `smooth_hp_model.py --max-n 80 --max-m 85` | 3.7 MB | `e1169c16089f7677e621428c11dd4a452fa6a8bae54c62f17aa1d87f95c2d03e` |
| `pacbio-revio-hifi-chr19cal.csv.gz` | PacBio Revio HiFi (chr19-calibrated) | HG002 CHM13 chr19 self-calibrated (`calibrate_hifi_chr19.py`, raw SHA-256 `99a1cf383c3ac0a7e7f9d946757e956da7a07014877a346097cea20fef92bbc6`), smoothed with `smooth_hp_model.py --max-n 80 --max-m 85`, MIT License | 756K | `11229e4571b6c6f70a7bc76568570518426ffa674bc1a040ecc1a8931de02b65` |

## Usage

`plegma_model_load` / `Model.load` reads **plain UTF-8 CSV** (not `.csv.gz` directly), so decompress once before loading:

```sh
gzip -dc models/pacbio-revio-hifi-2026.csv.gz > pacbio-revio-hifi-2026.csv
gzip -dc models/ont-r10.4.1-sup5.0.0.csv.gz > ont-r10.4.1-sup5.0.0.csv
```

- **CLI**: `plegma poa --homopolymer-model pacbio-revio-hifi-2026.csv reads.fa`
- **C++**: `plegma::Model model = plegma::Model::load("pacbio-revio-hifi-2026.csv");`
- **Python**: `model = plegma.Model.load("pacbio-revio-hifi-2026.csv")`

## Picking the Right Model

Always match the model to the sequencing chemistry and basecaller:

- **PacBio Revio HiFi**: mild super-linear negative drift on A/T runs, near-zero drift on C/G runs, deletion-skewed left tail (`sigma_- > sigma_+`).
- **ONT R10.4.1 SUP 5.0.0**: steep, strand-asymmetric deletion bias and 3–5× wider dispersion.

## Smoothing a Custom Chemistry Model

```sh
python3 -I scripts/smooth_hp_model.py raw_model.csv smoothed_model.csv.gz --max-n 80 --max-m 85
```

`smooth_hp_model.py` uses pure Python stdlib, automatically strips flat `+1` Laplace pseudocount rows when present (HiFi) without altering zero-count rows (ONT), pools exact reverse-complement pairs `(A,0)+(T,1)` and `(C,0)+(G,1)` to preserve physical strand asymmetry, fits mode-centered left (deletion) and right (insertion) semi-scales with mean-calibrated bisection around `drift(n) = a * max(0, n - n0)^gamma`, and uses data-driven right-censoring detection (`c + 2.5 * sig_p >= max_m_src` or top bin `> 5%`) when extending past the source model's `max_m`.

## Truth-Free EM Self-Calibration

To calibrate a homopolymer error model directly from aligned read observations without a ground-truth assembly:

```sh
python3 -I scripts/em_hp_model.py loci.json calibrated_model.csv.gz --rounds 2 --max-n 80 --max-m 85
```

`loci.json` is a JSON list of per-locus observations: `[{"b": "A", "r": [[obs_m, strand], ...]}, ...]`. `scripts/em_hp_model.py` uses pure Python stdlib, initializes each locus to its lower median length, and alternates M-step smoothing via `smooth_hp_model.py` with E-step log-likelihood re-estimation.
