#!/usr/bin/env python3
"""Smooth and extrapolate a Shasta2-format homopolymer length error model CSV.

Uses Hierarchical Empirical Bayes (Dirichlet shrinkage) with a Two-Piece Asymmetric (Skew)
discretized Student-t parametric backbone and power-law negative drift fitted per
reverse-complement base/strand class:

    (base, strand, left, right, n) -> (base, strand, *, *, n) -> (rc_class, n) -> P0(rc_class, n)

Pure Python stdlib (no numpy/scipy required). Works on both PacBio HiFi and ONT R10 CSVs
(plain `.csv` or `.csv.gz`), automatically strips flat `+1` Laplace pseudocounts when all
bins `0..max_m_src` are populated, preserves physical strand asymmetry via reverse-complement
pooling `(A,0)+(T,1)`, `(T,0)+(A,1)`, `(C,0)+(G,1)`, `(G,0)+(C,1)`, fits separate deletion
(`sigma_-`) and insertion (`sigma_+`) semi-scales around `c(n) = n - a * n^gamma`, and cleanly
extends predictions past `max_n_src` / `max_m_src` without right-censoring attenuation.
"""

import argparse
import collections
import csv
import gzip
import math
import sys

HEADER = "base,strand,left,right,n,m,count,probability,logProbabilityDb"
BASES = ("A", "C", "G", "T")
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _open_text(path, mode="rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def _rc_class(base, strand):
    """Canonical physical class pooling exact reverse-complement pairs."""
    if base in ("A", "T"):
        return "AT_0" if (base == "A" and strand == 0) or (base == "T" and strand == 1) else "AT_1"
    return "CG_0" if (base == "C" and strand == 0) or (base == "G" and strand == 1) else "CG_1"


def _wlinreg(xs, ys, ws):
    """Weighted linear regression y = slope * x + intercept; returns (slope, intercept)."""
    sw = sum(ws)
    if sw <= 0.0:
        return 0.0, 0.0
    mx = sum(w * x for w, x in zip(ws, xs)) / sw
    my = sum(w * y for w, y in zip(ws, ys)) / sw
    num = sum(w * (x - mx) * (y - my) for w, x, y in zip(ws, xs, ys))
    den = sum(w * (x - mx) * (x - mx) for w, x in zip(ws, xs))
    if den <= 1e-12:
        return 0.0, my
    slope = num / den
    intercept = my - slope * mx
    return slope, intercept


def load_raw_counts(path):
    """Load Shasta2 CSV counts, stripping flat +1 Laplace pseudocount rows automatically."""
    grouped = collections.defaultdict(dict)
    max_n = 0
    max_m = 0
    min_n = 10**9
    with _open_text(path, "rt") as f:
        reader = csv.DictReader(f)
        for row in reader:
            b = row["base"]
            st = int(row["strand"])
            l = row["left"]
            r = row["right"]
            n = int(row["n"])
            m = int(row["m"])
            c = int(row["count"])
            grouped[(b, st, l, r, n)][m] = c
            if n > max_n:
                max_n = n
            if n < min_n:
                min_n = n
            if m > max_m:
                max_m = m

    m_len = max_m + 1
    stripped_rows = 0
    raw = {}
    for key, md in grouped.items():
        arr = [0.0] * m_len
        for m, c in md.items():
            arr[m] = float(c)
        if len(md) == m_len and min(arr) >= 1.0:
            arr = [max(0.0, v - 1.0) for v in arr]
            stripped_rows += 1
        raw[key] = arr
    return raw, min_n, max_n, max_m, stripped_rows


def fit_skew_params(raw, min_n_src, max_m_src):
    """Fit power-law negative drift and separate left/right semi-scales per rc_class."""
    pooled = collections.defaultdict(lambda: collections.defaultdict(lambda: [0.0] * (max_m_src + 1)))
    for (b, st, l, r, n), arr in raw.items():
        if l != "*" or r != "*":
            continue
        cls = _rc_class(b, st)
        dst = pooled[cls][n]
        for m, v in enumerate(arr):
            dst[m] += v

    def collect(cls, n_lo, n_hi, min_cnt):
        ns, mus, sm, sp, ws = [], [], [], [], []
        for n in sorted(pooled[cls]):
            if n < n_lo or n > n_hi:
                continue
            arr = pooled[cls][n]
            tot = sum(arr)
            if tot < min_cnt:
                continue
            win = max(5.0, 0.35 * n)
            tw = 0.0
            s1 = 0.0
            mode_m = n
            mode_c = -1.0
            for m, c in enumerate(arr):
                d = m - n
                if abs(d) <= win and c > 0.0:
                    tw += c
                    s1 += c * d
                    if c > mode_c:
                        mode_c = c
                        mode_m = m
            if tw < min_cnt * 0.7:
                continue
            mu = s1 / tw
            wl = 0.0
            wr = 0.0
            sl = 0.0
            sr = 0.0
            for m, c in enumerate(arr):
                d = m - n
                if abs(d) <= win and c > 0.0:
                    dm = m - mode_m
                    if dm < 0.0:
                        sl += c * dm * dm
                        wl += c
                    elif dm > 0.0:
                        sr += c * dm * dm
                        wr += c
                    else:
                        wl += 0.5 * c
                        wr += 0.5 * c
            sig_l = math.sqrt(max(sl / max(wl, 1.0), 0.02))
            sig_r = math.sqrt(max(sr / max(wr, 1.0), 0.02))
            ns.append(float(n))
            mus.append(mu)
            sm.append(sig_l)
            sp.append(sig_r)
            # Weight by log(1 + N) so n=2..5 do not drown out n=10..35
            ws.append(math.log1p(tw))
        return ns, mus, sm, sp, ws

    params = {}
    for cls in ("AT_0", "AT_1", "CG_0", "CG_1"):
        n_hi = max(12, max_m_src - 12)
        ns, mus, sm, sp, ws = collect(cls, max(6, min_n_src), n_hi, 400.0)
        if len(ns) < 4:
            ns, mus, sm, sp, ws = collect(cls, max(4, min_n_src), max_m_src - 4, 100.0)

        lns = [math.log(max(x, 2.0)) for x in ns]
        sm_slope, sm_int = _wlinreg(lns, [math.log(max(s, 0.05)) for s in sm], ws)
        sp_slope, sp_int = _wlinreg(lns, [math.log(max(s, 0.05)) for s in sp], ws)

        # Fit thresholded power-law negative drift: drift(n) = a * max(0, n - n0)^gamma via weighted linear-space MSE.
        best_sse = float("inf")
        best_n0 = 0.0
        best_gam = 1.0
        best_a = 0.0
        if len(ns) >= 3 and any(mu < -0.02 for mu in mus):
            for n0 in (0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0):
                for gi in range(5, 19):
                    gam_cand = gi * 0.1
                    num = 0.0
                    den = 0.0
                    for x, mu, w in zip(ns, mus, ws):
                        g = max(0.0, x - n0) ** gam_cand
                        if g > 0.0:
                            num += w * (-mu) * g
                            den += w * g * g
                    a_cand = max(0.0, num / den) if den > 1e-12 else 0.0
                    sse = 0.0
                    for x, mu, w in zip(ns, mus, ws):
                        pred = a_cand * (max(0.0, x - n0) ** gam_cand)
                        err = (-mu) - pred
                        sse += w * err * err
                    if sse < best_sse:
                        best_sse = sse
                        best_n0 = n0
                        best_gam = gam_cand
                        best_a = a_cand

        params[cls] = {
            "sm_slope": sm_slope,
            "sm_int": sm_int,
            "sp_slope": sp_slope,
            "sp_int": sp_int,
            "drift_n0": best_n0,
            "drift_a": best_a,
            "drift_gamma": best_gam,
            "n_pts": len(ns),
        }
    return params


def _predicted_drift(n, pr, mode_type="power", drift_scale=1.0):
    if mode_type != "power":
        return 0.0
    n0 = pr.get("drift_n0", 0.0)
    raw_d = drift_scale * pr["drift_a"] * (max(0.0, n - n0) ** pr["drift_gamma"])
    return min(0.35 * n, max(0.0, raw_d))


def split_student_t_pmf(n, m_len, pr, nu=2.5, sig_scale=1.0, eps=1e-4, mode_type="power", drift_scale=1.0):
    """Discretized Two-Piece Asymmetric (Skew) Student-t with uniform outlier mixture and mean-calibrated center."""
    ln = math.log(max(n, 2.0))
    target_drift = _predicted_drift(n, pr, mode_type=mode_type, drift_scale=drift_scale)
    target_mean = n - target_drift
    sig_m = max(0.18, math.exp(pr["sm_slope"] * ln + pr["sm_int"])) * sig_scale
    sig_p = max(0.18, math.exp(pr["sp_slope"] * ln + pr["sp_int"])) * sig_scale
    fac = math.sqrt((nu - 2.0) / nu) if nu > 2.0 else 0.6
    sc_m = sig_m * fac
    sc_p = sig_p * fac
    exp = -(nu + 1.0) / 2.0
    inv_nu = 1.0 / nu
    floor = eps / m_len

    def _eval_pmf(center):
        vals = [0.0] * m_len
        total = 0.0
        for m in range(m_len):
            d = m - center
            sc = sc_m if d <= 0.0 else sc_p
            z = d / sc
            v = (1.0 + z * z * inv_nu) ** exp
            vals[m] = v
            total += v
        if total <= 0.0:
            vals[min(m_len - 1, max(0, n))] = 1.0
            total = 1.0
        inv_t = (1.0 - eps) / total
        out = [max(1e-12, v * inv_t + floor) for v in vals]
        s = sum(out)
        return [v / s for v in out]

    if mode_type == "power":
        lo = max(0.0, target_mean - 0.5)
        hi = float(n)
        best_c = min(hi, max(lo, target_mean))
        if hi > lo:
            for _ in range(10):
                mid = 0.5 * (lo + hi)
                pmf = _eval_pmf(mid)
                em = sum(m * p for m, p in enumerate(pmf))
                best_c = mid
                if em < target_mean:
                    lo = mid
                else:
                    hi = mid
        return _eval_pmf(best_c)
    return _eval_pmf(float(n))


def _shrink(counts, parent, alpha):
    den = sum(counts) + alpha
    if den <= 0.0:
        return list(parent)
    out = [(c + alpha * p) / den for c, p in zip(counts, parent)]
    s = sum(out)
    return [v / s for v in out]


def _pad(arr, m_len):
    if len(arr) >= m_len:
        return arr[:m_len]
    return arr + [0.0] * (m_len - len(arr))


def _is_censored(n, max_m_src, max_m_out, pr, sig_scale, counts_opt, p0_from_n, max_n_src=None, mode_type="power", drift_scale=1.0):
    if p0_from_n is not None and n >= p0_from_n:
        return True
    if max_m_out <= max_m_src:
        return False
    if max_n_src is not None and n > max_n_src:
        return True
    if counts_opt is None or sum(counts_opt) <= 0.0:
        return True
    ln = math.log(max(n, 2.0))
    sig_p = max(0.18, math.exp(pr["sp_slope"] * ln + pr["sp_int"])) * sig_scale
    c = n - _predicted_drift(n, pr, mode_type=mode_type, drift_scale=drift_scale)
    if c + 2.5 * sig_p >= max_m_src:
        return True
    if n >= max_m_src - 15:
        tot = sum(counts_opt)
        if tot > 0.0 and counts_opt[max_m_src] > 0.05 * tot:
            return True
    return False


def smooth_model(
    raw,
    min_n_src,
    max_n_src,
    max_m_src,
    max_n=None,
    max_m=None,
    nu=2.5,
    alpha=300.0,
    sig_scale=1.0,
    eps=1e-4,
    mode_type="power",
    drift_scale=1.0,
    p0_from_n=None,
):
    """Build the smoothed Shasta2 table and return (table, max_n_out, max_m_out, params)."""
    max_n_out = max(max_n_src, 80) if max_n is None else max_n
    max_m_out = max(max_m_src, max_n_out + 5) if max_m is None else max_m
    m_len = max_m_out + 1
    n_start = max(2, min_n_src)

    # Keep explicit --p0-from-n override only; otherwise use data-driven right-censoring detection.
    effective_p0_from_n = p0_from_n

    params = fit_skew_params(raw, min_n_src, max_m_src)

    # Precompute parametric Two-Piece Skew Student-t backbone per rc_class and n
    p0 = {}
    for cls in ("AT_0", "AT_1", "CG_0", "CG_1"):
        for n in range(n_start, max_n_out + 1):
            p0[(cls, n)] = split_student_t_pmf(
                n,
                m_len,
                params[cls],
                nu=nu,
                sig_scale=sig_scale,
                eps=eps,
                mode_type=mode_type,
                drift_scale=drift_scale,
            )

    # Level 1: reverse-complement pooled (*, *) rows shrunk toward P0(rc_class, n)
    p_rc = {}
    censored = {}
    for cls in ("AT_0", "AT_1", "CG_0", "CG_1"):
        for n in range(n_start, max_n_out + 1):
            pooled = None
            for b in BASES:
                for st in (0, 1):
                    if _rc_class(b, st) != cls:
                        continue
                    arr = raw.get((b, st, "*", "*", n))
                    if arr is not None:
                        if pooled is None:
                            pooled = list(arr)
                        else:
                            for m, v in enumerate(arr):
                                pooled[m] += v
            is_c = _is_censored(n, max_m_src, max_m_out, params[cls], sig_scale, pooled, effective_p0_from_n, max_n_src=max_n_src, mode_type=mode_type, drift_scale=drift_scale)
            censored[(cls, n)] = is_c
            if pooled is None or is_c:
                p_rc[(cls, n)] = p0[(cls, n)]
            else:
                p_rc[(cls, n)] = _shrink(_pad(pooled, m_len), p0[(cls, n)], alpha)

    # Level 2: (base, strand, *, *, n) shrunk toward p_rc[(rc_class, n)]
    table = {}
    for b in BASES:
        for st in (0, 1):
            cls = _rc_class(b, st)
            for n in range(n_start, max_n_out + 1):
                arr = raw.get((b, st, "*", "*", n))
                if arr is not None:
                    cnt = _pad(arr, m_len)
                    if censored[(cls, n)]:
                        p = p0[(cls, n)]
                    else:
                        p = _shrink(cnt, p_rc[(cls, n)], alpha)
                else:
                    cnt = [0.0] * m_len
                    p = p0[(cls, n)]
                table[(b, st, "*", "*", n)] = (p, cnt)

    # Level 3: flanking-context rows (base, strand, left, right, n) shrunk toward (base, strand, *, *, n)
    for key, arr in raw.items():
        b, st, l, r, n = key
        if (l == "*" and r == "*") or n < n_start or n > max_n_out:
            continue
        cls = _rc_class(b, st)
        parent_p, _ = table[(b, st, "*", "*", n)]
        cnt = _pad(arr, m_len)
        if censored[(cls, n)]:
            p = parent_p
        else:
            p = _shrink(cnt, parent_p, alpha)
        table[key] = (p, cnt)

    return table, max_n_out, max_m_out, params


def write_csv(out_path, table, max_n, max_m):
    with _open_text(out_path, "wt") as w:
        w.write(HEADER + "\n")
        for key in sorted(table.keys()):
            b, st, l, r, n = key
            if n > max_n:
                continue
            p, cnt = table[key]
            tot = sum(p)
            inv = 1.0 / tot if tot > 0.0 else 1.0
            for m in range(max_m + 1):
                prob = max(1e-12, p[m] * inv)
                lp = 10.0 * math.log10(prob)
                ci = int(round(cnt[m])) if m < len(cnt) else 0
                w.write(f"{b},{st},{l},{r},{n},{m},{ci},{prob:.10g},{lp:.6f}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="Input Shasta2 homopolymer model (.csv or .csv.gz)")
    ap.add_argument("output", help="Output smoothed Shasta2 model (.csv or .csv.gz)")
    ap.add_argument("--mode-type", choices=("power", "zero"), default="power", help="Drift mode (default: power)")
    ap.add_argument("--nu", type=float, default=2.5, help="Student-t degrees of freedom (default: 2.5)")
    ap.add_argument("--alpha", type=float, default=300.0, help="Dirichlet shrinkage strength (default: 300)")
    ap.add_argument("--sig-scale", type=float, default=1.0, help="Dispersion scale factor (default: 1.0)")
    ap.add_argument("--drift-scale", type=float, default=1.0, help="Multiplier on fitted power-law drift (default: 1.0)")
    ap.add_argument("--eps", type=float, default=1e-4, help="Uniform outlier mixture floor (default: 1e-4)")
    ap.add_argument(
        "--p0-from-n",
        type=int,
        default=None,
        help="Switch to pure parametric P0 starting at this n (default: auto max_m_src-20 when extending)",
    )
    ap.add_argument("--max-n", type=int, default=None, help="Output max true run length n (default: max(src, 80))")
    ap.add_argument("--max-m", type=int, default=None, help="Output max observed run length m (default: max(src, max_n+5))")
    args = ap.parse_args()

    raw, min_n_src, max_n_src, max_m_src, stripped = load_raw_counts(args.input)
    effective_p0 = args.p0_from_n
    print(
        f"Loaded {len(raw)} rows from {args.input} (n={min_n_src}..{max_n_src}, max_m={max_m_src}, "
        f"stripped +1 pseudocount from {stripped} rows, mode={args.mode_type}, p0_from_n={effective_p0})",
        file=sys.stderr,
    )
    table, max_n_out, max_m_out, params = smooth_model(
        raw,
        min_n_src,
        max_n_src,
        max_m_src,
        max_n=args.max_n,
        max_m=args.max_m,
        nu=args.nu,
        alpha=args.alpha,
        sig_scale=args.sig_scale,
        eps=args.eps,
        mode_type=args.mode_type,
        drift_scale=args.drift_scale,
        p0_from_n=args.p0_from_n,
    )
    for cls, pr in sorted(params.items()):
        print(
            f"  {cls}: drift={pr['drift_a']:.5f}*max(0,n-{pr['drift_n0']:.0f})^{pr['drift_gamma']:.3f} | "
            f"sm={pr['sm_slope']:+.3f}ln+{pr['sm_int']:+.3f} | "
            f"sp={pr['sp_slope']:+.3f}ln+{pr['sp_int']:+.3f} ({pr['n_pts']} pts)",
            file=sys.stderr,
        )
    write_csv(args.output, table, max_n_out, max_m_out)
    print(
        f"Wrote {len(table)} rows (max_n={max_n_out}, max_m={max_m_out}) to {args.output}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
