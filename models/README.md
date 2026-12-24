# Bundled Homopolymer Length Error Models

`plegma` bundles smoothed Shasta2-format homopolymer length error models (`base,strand,left,right,n,m,count,probability,logProbabilityDb`) for both major long-read chemistries, smoothed and extrapolated with [`scripts/smooth_hp_model.py`](../scripts/smooth_hp_model.py) (hierarchical Empirical Bayes with a Two-Piece Asymmetric / Skew discretized Student-t backbone and power-law negative drift, `nu=2.5`, `alpha=300`, `sig_scale=1.0`, `eps=1e-4`, `drift_gamma` clamped to `[0.5, 1.8]` with intercept refit, auto `p0_from_n = max_m_src - 20`, extended to `n=2..80`, `m=0..85`).

| File | Platform / Chemistry | Basecaller / Source | Size | SHA-256 |
|---|---|---|---:|---|
| `pacbio-revio-hifi-2026.csv.gz` | PacBio Revio HiFi (2026) | HG002 CHM13 chr20 self-calibrated (`pgphase` `hp_selfcal.cpp`, raw md5 `c2d54791f4f9636b8aa275230028f6b8`), smoothed with `smooth_hp_model.py --max-n 80 --max-m 85` | 1.6 MB | `94761eeba2c0a2192518bde449953f86f8889a8d595441ebba54c9937f33fd43` |
| `ont-r10.4.1-sup5.0.0.csv.gz` | ONT R10.4.1 SUP 5.0.0 | Shasta2 `HomopolymerModel-ONT-R10.4.1-sup5.0.0-2026-09-28.csv`, smoothed with `smooth_hp_model.py --max-n 80 --max-m 85` | 3.7 MB | `b42be474d061041e19eab63d8e28a358a5d740de7ba76e4b1dbae38ffa69c3f4` |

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

`smooth_hp_model.py` uses pure Python stdlib, automatically strips flat `+1` Laplace pseudocount rows when present (HiFi) without altering zero-count rows (ONT), pools exact reverse-complement pairs `(A,0)+(T,1)` and `(C,0)+(G,1)` to preserve physical strand asymmetry, fits separate left (deletion) and right (insertion) semi-scales around `c(n) = n - a * n^gamma`, and switches to the parametric backbone starting at `max_m_src - 20` when extending past the source model's `max_m`.

## Truth-Free EM Self-Calibration

To calibrate a homopolymer error model directly from aligned read observations without a ground-truth assembly:

```sh
python3 -I scripts/em_hp_model.py loci.json calibrated_model.csv.gz --rounds 2 --max-n 80 --max-m 85
```

`loci.json` is a JSON list of per-locus observations: `[{"b": "A", "r": [[obs_m, strand], ...]}, ...]`. `scripts/em_hp_model.py` uses pure Python stdlib, initializes each locus to its lower median length, and alternates M-step smoothing via `smooth_hp_model.py` with E-step log-likelihood re-estimation.
