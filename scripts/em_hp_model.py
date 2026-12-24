#!/usr/bin/env python3
"""Truth-free iterative EM self-calibration for homopolymer length error models.

Pure Python stdlib (no numpy/scipy required). Takes per-locus read homopolymer-length
observations in JSON format:

    [{"b": "A", "r": [[obs_m, strand], ...]}, ...]

(any extra metadata fields are ignored), initializes each locus's latent true run length
`n_hat` to the lower median of its observed run lengths, then alternates:

  M-step: tally `(base, strand, *, *, n_hat) -> obs_m` counts and fit a smoothed
          Two-Piece Asymmetric (Skew) Student-t model via `smooth_hp_model.smooth_model`.
  E-step: re-estimate each locus's `n_hat = argmax_n sum_i log P(m_i | n, base, strand_i)`.

Writes the final calibrated Shasta2-format model CSV (plain `.csv` or `.csv.gz`).
"""

import argparse
import collections
import json
import math
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import smooth_hp_model as shm  # noqa: E402


def _lower_median(values):
    s = sorted(values)
    return s[(len(s) - 1) // 2]


def tally_counts(loci, ests, max_n, max_m):
    """Build raw count arrays keyed by (base, strand, '*', '*', n_hat)."""
    raw = collections.defaultdict(lambda: [0.0] * (max_m + 1))
    for loc, n_hat in zip(loci, ests):
        if n_hat < 2 or n_hat > max_n:
            continue
        b = loc["b"]
        for m, st in loc["r"]:
            mc = 0 if m < 0 else (max_m if m > max_m else m)
            raw[(b, int(st), "*", "*", n_hat)][mc] += 1.0
    return dict(raw)


def reestimate_loci(loci, table, max_n, max_m):
    """Re-estimate latent true run length n_hat per locus via log-likelihood maximization."""
    lp = {}
    for (b, st, l, r, n), (p, _) in table.items():
        if l == "*" and r == "*":
            lp[(b, st, n)] = [math.log(max(v, 1e-12)) for v in p]
    ests = []
    for loc in loci:
        b = loc["b"]
        reads = loc["r"]
        ms = [int(m) for m, _ in reads]
        ms_s = sorted(ms)
        lo = max(2, ms_s[0] - 2)
        hi = min(max_n, ms_s[-1] + 5)
        best_n = _lower_median(ms)
        best_sc = -1e18
        for n in range(lo, hi + 1):
            t0 = lp.get((b, 0, n))
            t1 = lp.get((b, 1, n))
            if t0 is None or t1 is None:
                continue
            sc = 0.0
            for m, st in reads:
                mc = 0 if m < 0 else (max_m if m > max_m else int(m))
                sc += t0[mc] if int(st) == 0 else t1[mc]
            if sc > best_sc:
                best_sc = sc
                best_n = n
        ests.append(best_n)
    return ests


def calibrate_em(
    loci,
    rounds=2,
    max_n=80,
    max_m=85,
    nu=2.5,
    alpha=300.0,
    sig_scale=1.0,
    eps=1e-4,
    mode_type="power",
    drift_scale=1.0,
    p0_from_n=None,
    verbose=False,
):
    """Run iterative EM self-calibration and return (table, ests, params)."""
    filtered = [loc for loc in loci if loc.get("r")]
    if not filtered:
        raise ValueError("No loci with read observations provided")

    ests = [_lower_median([int(m) for m, _ in loc["r"]]) for loc in filtered]
    table = None
    params = None
    for rnd in range(rounds + 1):
        raw = tally_counts(filtered, ests, max_n, max_m)
        table, _, _, params = shm.smooth_model(
            raw,
            min_n_src=2,
            max_n_src=max_n,
            max_m_src=max_m,
            max_n=max_n,
            max_m=max_m,
            nu=nu,
            alpha=alpha,
            sig_scale=sig_scale,
            eps=eps,
            mode_type=mode_type,
            drift_scale=drift_scale,
            p0_from_n=p0_from_n,
        )
        if verbose:
            p_at0 = params["AT_0"]
            print(
                f"EM round {rnd}: {len(filtered)} loci | "
                f"AT_0 drift={p_at0['drift_a']:.5f}*n^{p_at0['drift_gamma']:.3f}",
                file=sys.stderr,
            )
        if rnd < rounds:
            ests = reestimate_loci(filtered, table, max_n, max_m)
    return table, ests, params


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help='Input JSON file: [{"b": "A", "r": [[obs_m, strand], ...]}, ...]')
    ap.add_argument("output", help="Output calibrated Shasta2 model (.csv or .csv.gz)")
    ap.add_argument("--rounds", type=int, default=2, help="Number of EM re-estimation rounds (default: 2)")
    ap.add_argument("--max-n", type=int, default=80, help="Output max true run length n (default: 80)")
    ap.add_argument("--max-m", type=int, default=85, help="Output max observed run length m (default: 85)")
    ap.add_argument("--nu", type=float, default=2.5, help="Student-t degrees of freedom (default: 2.5)")
    ap.add_argument("--alpha", type=float, default=300.0, help="Dirichlet shrinkage strength (default: 300)")
    ap.add_argument("--sig-scale", type=float, default=1.0, help="Dispersion scale factor (default: 1.0)")
    ap.add_argument("--drift-scale", type=float, default=1.0, help="Multiplier on power-law drift (default: 1.0)")
    ap.add_argument("--eps", type=float, default=1e-4, help="Uniform outlier mixture floor (default: 1e-4)")
    ap.add_argument("--mode-type", choices=("power", "zero"), default="power", help="Drift mode (default: power)")
    args = ap.parse_args()

    with open(args.input, "rt") as f:
        loci = json.load(f)
    table, _, params = calibrate_em(
        loci,
        rounds=args.rounds,
        max_n=args.max_n,
        max_m=args.max_m,
        nu=args.nu,
        alpha=args.alpha,
        sig_scale=args.sig_scale,
        eps=args.eps,
        mode_type=args.mode_type,
        drift_scale=args.drift_scale,
        verbose=True,
    )
    for cls, pr in sorted(params.items()):
        print(
            f"  {cls}: drift={pr['drift_a']:.5f}*n^{pr['drift_gamma']:.3f} | "
            f"sm={pr['sm_slope']:+.3f}ln+{pr['sm_int']:+.3f} | "
            f"sp={pr['sp_slope']:+.3f}ln+{pr['sp_int']:+.3f}",
            file=sys.stderr,
        )
    shm.write_csv(args.output, table, args.max_n, args.max_m)
    print(f"Wrote {len(table)} rows (max_n={args.max_n}, max_m={args.max_m}) to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
