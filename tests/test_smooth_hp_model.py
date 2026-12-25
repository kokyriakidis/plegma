#!/usr/bin/env python3
"""Unit tests for scripts/smooth_hp_model.py and scripts/em_hp_model.py."""
import ctypes
import gzip
import json
import math
import os
import random
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS_DIR = os.path.join(REPO_ROOT, "scripts")
sys.path.insert(0, SCRIPTS_DIR)

import em_hp_model as ehm  # noqa: E402
import smooth_hp_model as shm  # noqa: E402


def _write_synthetic_csv(path, max_n=16, max_m=16, flat_plus_one=True):
    """Create a small valid Shasta2 homopolymer CSV with a synthetic deletion-biased distribution."""
    with open(path, "w") as w:
        w.write(shm.HEADER + "\n")
        for b in ("A", "C", "G", "T"):
            for st in (0, 1):
                for n in range(2, max_n + 1):
                    # Deletion-biased counts with wider left (deletion) tail than right (insertion) tail
                    counts = [1 if flat_plus_one else 0] * (max_m + 1)
                    counts[n] += 300 if n < 10 else 120
                    if n - 1 >= 0:
                        counts[n - 1] += 100 if n < 10 else 80
                    if n - 2 >= 0:
                        counts[n - 2] += 25 if n < 10 else 45
                    if n + 1 <= max_m:
                        counts[n + 1] += 30 if n < 10 else 20
                    tot = sum(counts)
                    for m, c in enumerate(counts):
                        p = c / tot if tot > 0 else 0.0
                        lp = 10.0 * math.log10(p) if p > 0 else -100.0
                        w.write(f"{b},{st},*,*,{n},{m},{c},{p:.10g},{lp:.6f}\n")


class TestSmoothHpModel(unittest.TestCase):
    def test_strips_flat_plus_one_only_when_all_bins_populated(self):
        with tempfile.TemporaryDirectory() as td:
            p_lap = os.path.join(td, "lap.csv")
            p_zero = os.path.join(td, "zero.csv")
            _write_synthetic_csv(p_lap, flat_plus_one=True)
            _write_synthetic_csv(p_zero, flat_plus_one=False)
            raw_lap, min_n, max_n, max_m, stripped_lap = shm.load_raw_counts(p_lap)
            raw_zero, _, _, _, stripped_zero = shm.load_raw_counts(p_zero)
            self.assertEqual((min_n, max_n, max_m), (2, 16, 16))
            self.assertEqual(stripped_lap, len(raw_lap))
            self.assertEqual(stripped_zero, 0)
            self.assertAlmostEqual(sum(raw_lap[("A", 0, "*", "*", 2)]), sum(raw_zero[("A", 0, "*", "*", 2)]))

    def test_rc_class_pooling(self):
        self.assertEqual(shm._rc_class("A", 0), shm._rc_class("T", 1))
        self.assertEqual(shm._rc_class("T", 0), shm._rc_class("A", 1))
        self.assertEqual(shm._rc_class("C", 0), shm._rc_class("G", 1))
        self.assertEqual(shm._rc_class("G", 0), shm._rc_class("C", 1))
        self.assertNotEqual(shm._rc_class("A", 0), shm._rc_class("A", 1))

    def test_skew_asymmetry_left_wider_than_right(self):
        with tempfile.TemporaryDirectory() as td:
            src = os.path.join(td, "src.csv")
            _write_synthetic_csv(src, max_n=22, max_m=28, flat_plus_one=False)
            raw, min_n, max_n_src, max_m_src, _ = shm.load_raw_counts(src)
            _, _, _, params = shm.smooth_model(raw, min_n, max_n_src, max_m_src, max_n=30, max_m=35)
            pr = params["AT_0"]
            ln = math.log(20.0)
            sig_m = math.exp(pr["sm_slope"] * ln + pr["sm_int"])
            sig_p = math.exp(pr["sp_slope"] * ln + pr["sp_int"])
            self.assertGreater(sig_m, sig_p)
            self.assertGreater(pr["drift_a"], 0.0)
            self.assertLessEqual(pr["drift_gamma"], 1.8)
            self.assertGreaterEqual(pr["drift_gamma"], 0.5)

    def test_smooth_extends_past_max_n_and_normalizes(self):
        with tempfile.TemporaryDirectory() as td:
            src = os.path.join(td, "src.csv")
            out = os.path.join(td, "out.csv.gz")
            _write_synthetic_csv(src, max_n=16, max_m=16, flat_plus_one=True)
            res = subprocess.run(
                [sys.executable, "-I", os.path.join(SCRIPTS_DIR, "smooth_hp_model.py"),
                 src, out, "--max-n", "24", "--max-m", "28"],
                capture_output=True, text=True, check=True,
            )
            self.assertIn("max_n=24, max_m=28", res.stderr)
            # Verify every row sums to ~1 and has monotonic Student-t tails at n=24
            raw_out, min_n, max_n, max_m, _ = shm.load_raw_counts(out)
            self.assertEqual((min_n, max_n, max_m), (2, 24, 28))
            probs_24 = {}
            with gzip.open(out, "rt") as f:
                hdr = f.readline().strip()
                self.assertEqual(hdr, shm.HEADER)
                for line in f:
                    p = line.rstrip("\n").split(",")
                    if p[0] == "A" and p[1] == "0" and p[2] == "*" and p[3] == "*" and int(p[4]) == 24:
                        probs_24[int(p[5])] = float(p[7])
            self.assertEqual(len(probs_24), 29)
            self.assertAlmostEqual(sum(probs_24.values()), 1.0, places=5)
            # Far tail m=0 must be strictly lower than near tail m=20 (no flat Laplace cliff)
            self.assertLess(probs_24[0], probs_24[20])

            # Round-trip load in build/libplegma.so if present
            so_path = os.path.join(REPO_ROOT, "build", "libplegma.so")
            if os.path.exists(so_path):
                plain = os.path.join(td, "out.csv")
                with gzip.open(out, "rb") as src_f, open(plain, "wb") as dst_f:
                    dst_f.write(src_f.read())
                lib = ctypes.CDLL(so_path)
                lib.plegma_model_load.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_size_t]
                lib.plegma_model_load.restype = ctypes.c_void_p
                lib.plegma_model_free.argtypes = [ctypes.c_void_p]
                eb = ctypes.create_string_buffer(512)
                hp = lib.plegma_model_load(plain.encode(), eb, 512)
                self.assertTrue(hp, f"libplegma failed to load smoothed CSV: {eb.value.decode()}")
                lib.plegma_model_free(hp)

    def test_em_recovers_deletion_bias_without_truth(self):
        rng = random.Random(42)
        loci = []
        true_ns = []
        for _ in range(240):
            tn = rng.choice([4, 6, 8, 12, 16])
            b = rng.choice(["A", "T", "C", "G"])
            reads = []
            for _ in range(18):
                u = rng.random()
                if tn <= 8:
                    # Low-error anchor runs
                    if u < 0.03:
                        m = max(1, tn - 1)
                    elif u < 0.99:
                        m = tn
                    else:
                        m = tn + 1
                else:
                    # Deletion-biased longer runs (same shape as HiFi n=20..30)
                    if u < 0.30:
                        m = max(1, tn - 1)
                    elif u < 0.38:
                        m = max(1, tn - 2)
                    elif u < 0.90:
                        m = tn
                    else:
                        m = tn + 1
                reads.append([m, rng.choice([0, 1])])
            loci.append({"b": b, "r": reads})
            true_ns.append(tn)

        with tempfile.TemporaryDirectory() as td:
            in_p = os.path.join(td, "loci.json")
            out_p = os.path.join(td, "em.csv.gz")
            with open(in_p, "w") as f:
                json.dump(loci, f)
            subprocess.run(
                [sys.executable, "-I", os.path.join(SCRIPTS_DIR, "em_hp_model.py"),
                 in_p, out_p, "--rounds", "2", "--max-n", "24", "--max-m", "28"],
                capture_output=True, text=True, check=True,
            )
            self.assertTrue(os.path.exists(out_p))

        table, ests, params = ehm.calibrate_em(loci, rounds=2, max_n=24, max_m=28)
        exact = sum(1 for e, tn in zip(ests, true_ns) if e == tn)
        self.assertGreaterEqual(exact / len(true_ns), 0.90)
        # Recovered model must preserve negative deletion bias at n=16
        p16, _ = table[("A", 0, "*", "*", 16)]
        mean_diff = sum((m - 16) * p for m, p in enumerate(p16))
        self.assertLess(mean_diff, -0.1)

    def test_bundled_models_load_cleanly(self):
        bundled = [
            "models/pacbio-revio-hifi-2026.csv.gz",
            "models/ont-r10.4.1-sup5.0.0.csv.gz",
        ]
        so_path = os.path.join(REPO_ROOT, "build", "libplegma.so")
        lib = None
        if os.path.exists(so_path):
            lib = ctypes.CDLL(so_path)
            lib.plegma_model_load.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_size_t]
            lib.plegma_model_load.restype = ctypes.c_void_p
            lib.plegma_model_free.argtypes = [ctypes.c_void_p]
        for rel in bundled:
            path = os.path.join(REPO_ROOT, rel)
            self.assertTrue(os.path.exists(path), f"Missing bundled model: {rel}")
            with gzip.open(path, "rt") as f:
                self.assertEqual(f.readline().strip(), shm.HEADER, f"Bad header in {rel}")
                first = f.readline().rstrip("\n").split(",")
                self.assertEqual(int(first[4]), 2, f"Expected n starting at 2 in {rel}")
            if lib is not None:
                with tempfile.TemporaryDirectory() as td:
                    plain = os.path.join(td, "model.csv")
                    with gzip.open(path, "rb") as src_f, open(plain, "wb") as dst_f:
                        dst_f.write(src_f.read())
                    eb = ctypes.create_string_buffer(512)
                    hp = lib.plegma_model_load(plain.encode(), eb, 512)
                    self.assertTrue(hp, f"libplegma failed to load {rel}: {eb.value.decode()}")
                    lib.plegma_model_free(hp)


    def test_preserves_uncensored_empirical_bins_past_max_m_minus_20(self):
        with tempfile.TemporaryDirectory() as td:
            src = os.path.join(td, "src.csv")
            _write_synthetic_csv(src, max_n=40, max_m=50, flat_plus_one=False)
            raw, min_n, max_n_src, max_m_src, _ = shm.load_raw_counts(src)
            table, _, _, params = shm.smooth_model(raw, min_n, max_n_src, max_m_src, max_n=60, max_m=65)
            pr = params["AT_0"]
            arr = raw[("A", 0, "*", "*", 35)]
            self.assertFalse(shm._is_censored(35, max_m_src, 65, pr, 1.0, arr, None, max_n_src=max_n_src))
            p35, cnt35 = table[("A", 0, "*", "*", 35)]
            self.assertGreater(sum(cnt35), 0.0)
            p0_35 = shm.split_student_t_pmf(35, 66, pr)
            self.assertNotAlmostEqual(p35[35], p0_35[35], places=4)

    def test_mean_calibration_avoids_double_counted_skew(self):
        pr = {
            "sm_slope": 0.86,
            "sm_int": -2.80,
            "sp_slope": 1.01,
            "sp_int": -3.56,
            "drift_n0": 0.0,
            "drift_a": 0.0041,
            "drift_gamma": 1.27,
        }
        target_d = shm._predicted_drift(30, pr)
        pmf = shm.split_student_t_pmf(30, 86, pr)
        emp_d = 30.0 - sum(m * p for m, p in enumerate(pmf))
        self.assertAlmostEqual(emp_d, target_d, delta=0.05)

    def test_thresholded_drift_fits_flat_then_linear_curve(self):
        raw = {}
        max_m = 60
        for b in ("A", "C", "G", "T"):
            for st in (0, 1):
                for n in range(2, 46):
                    arr = [0.0] * (max_m + 1)
                    d = 0.0 if n <= 15 else 0.18 * (n - 15)
                    c = int(round(n - d))
                    arr[max(0, c - 1)] += 150.0
                    arr[max(0, min(max_m, c))] += 500.0
                    arr[min(max_m, c + 1)] += 150.0
                    raw[(b, st, "*", "*", n)] = arr
        params = shm.fit_skew_params(raw, 2, max_m)
        pr = params["AT_0"]
        d10 = shm._predicted_drift(10, pr)
        d40 = shm._predicted_drift(40, pr)
        self.assertLess(abs(d10), 0.15)
        self.assertAlmostEqual(d40, 0.18 * (40 - 15), delta=0.6)


if __name__ == "__main__":
    unittest.main()
