# Bundled Homopolymer Length Error Models

`plegma` bundles smoothed Shasta2-format homopolymer length error models (`base,strand,left,right,n,m,count,probability,logProbabilityDb`) for both major long-read chemistries, smoothed and extrapolated with [`scripts/smooth_hp_model.py`](../scripts/smooth_hp_model.py) (hierarchical Empirical Bayes with a discretized Student-t backbone, `nu=2.5`, `alpha=300`, `sig_scale=1.0`, `eps=1e-4`, extended to `n=2..80`, `m=0..85`).

| File | Platform / Chemistry | Basecaller / Source | Size | SHA-256 |
|---|---|---|---:|---|
| `pacbio-revio-hifi-2026.csv.gz` | PacBio Revio HiFi (2026) | HG002 CHM13 chr20 self-calibrated (`pgphase` `hp_selfcal.cpp`, raw md5 `c2d54791f4f9636b8aa275230028f6b8`), smoothed with `smooth_hp_model.py --max-n 80 --max-m 85` | 1.6 MB | `9aac8ed724fcbea2aa278690429a153fb1805fb3f25ce57b074b12821bc577cb` |
| `ont-r10.4.1-sup5.0.0.csv.gz` | ONT R10.4.1 SUP 5.0.0 | Shasta2 `HomopolymerModel-ONT-R10.4.1-sup5.0.0-2026-09-28.csv`, smoothed with `smooth_hp_model.py --max-n 80 --max-m 85` | 3.7 MB | `fa7fc47f78d9e6de15a1a98fb17dd2ef9188fb669fe2a3bb6775bdbfe369a1cc` |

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

- **PacBio Revio HiFi**: mild negative drift (`~ -0.005` to `-0.007 * n`), nearly strand-symmetric, tight dispersion.
- **ONT R10.4.1 SUP 5.0.0**: steep, strand-asymmetric deletion bias (`~ -0.12` to `-0.18 * n`) and 3–5× wider dispersion.

## Smoothing a Custom Chemistry Model

```sh
python3 -I scripts/smooth_hp_model.py raw_model.csv smoothed_model.csv.gz --max-n 80 --max-m 85
```

`smooth_hp_model.py` uses pure Python stdlib, automatically strips flat `+1` Laplace pseudocount rows when present (HiFi) without altering zero-count rows (ONT), pools exact reverse-complement pairs `(A,0)+(T,1)` and `(C,0)+(G,1)` to preserve physical strand asymmetry, and extends cleanly past the source model's `max_n`/`max_m`.
