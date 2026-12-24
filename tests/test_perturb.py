#!/usr/bin/env python3
"""Stdlib-only unittest suite for scripts/cases/perturb.py."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from scripts.cases.perturb import (
    VALID_PERTURB_OPS,
    apply_perturbation,
    apply_perturbations,
    reverse_complement,
)


class TestPerturb(unittest.TestCase):
    def setUp(self):
        self.reads = [
            "ACGTTGCAAAAACTGACCCCCGGTT",
            "ACGTTGCAAAAACTGACCCCCGGTT",
            "ACGTTGCAAAAACTGACCCCCGGTT",
            "ACGTTGCAAAAACTGACCCCCGGTT",
            "ACGTTGCAAAAACTGACCCCCGGTT",
            "ACGTTGCAAAAACTGACCCCCGGTT",
            "ACGTTGCAAAAACTGACCCCCGGTT",
            "ACGTTGCAAAAACTGACCCCCGGTT",
            "ACGTTGCAAAAACTGACCCCCGGTT",
            "ACGTTGCAAAAACTGACCCCCGGTT",
        ]
        self.anchors = ["both", "left", "right", "both", "inside"] * 2
        self.strands = [0, 1, 0, 1, None] * 2

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ACGTN"), "NACGT")
        self.assertEqual(reverse_complement("AAACCGGT"), "ACCGGTTT")

    def test_all_ops_deterministic(self):
        for op in VALID_PERTURB_OPS:
            a = apply_perturbation(
                self.reads, op, seed=123, anchors=self.anchors, strands=self.strands
            )
            b = apply_perturbation(
                self.reads, op, seed=123, anchors=self.anchors, strands=self.strands
            )
            self.assertEqual(a, b, msg=f"op {op} was not deterministic")

    def test_shuffle_order_preserves_multiset(self):
        reads, anchors, strands = apply_perturbation(
            self.reads, "shuffle_order", seed=7, anchors=self.anchors, strands=self.strands
        )
        self.assertEqual(sorted(reads), sorted(self.reads))
        self.assertEqual(sorted(anchors), sorted(self.anchors))
        self.assertEqual(len(strands), len(self.strands))

    def test_flip_strand_flips_seq_strand_and_anchor(self):
        reads, anchors, strands = apply_perturbation(
            ["AAACC", "GGGTT"],
            "flip_strand",
            seed=1,
            anchors=["left", "right"],
            strands=[0, 1],
            rate=1.0,
        )
        self.assertEqual(reads, ["GGTTT", "AACCC"])
        self.assertEqual(anchors, ["right", "left"])
        self.assertEqual(strands, [1, 0])

    def test_downsample_fractions(self):
        r30, a30, s30 = apply_perturbation(
            self.reads, "downsample", seed=5, anchors=self.anchors, strands=self.strands, fraction=0.30
        )
        self.assertEqual(len(r30), 3)
        self.assertEqual(len(a30), 3)
        self.assertEqual(len(s30), 3)

        r15, _, _ = apply_perturbation(self.reads, "downsample", seed=5, fraction=0.15)
        self.assertEqual(len(r15), 2)

    def test_inject_empty(self):
        for frac in (0.25, 0.50, 0.60):
            r, a, s = apply_perturbation(
                self.reads,
                "inject_empty",
                seed=9,
                anchors=self.anchors,
                strands=self.strands,
                fraction=frac,
            )
            empties = sum(1 for x in r if x == "")
            self.assertGreater(empties, 0)
            self.assertEqual(len(r), len(a))
            self.assertEqual(len(r), len(s))

    def test_hp_jitter_changes_lengths(self):
        r, _, _ = apply_perturbation(
            self.reads, "hp_jitter", seed=11, rate=1.0, min_run=4, delta=2
        )
        self.assertEqual(len(r), len(self.reads))
        self.assertTrue(any(len(x) != len(y) for x, y in zip(r, self.reads)))

    def test_drop_anchor(self):
        _, a, _ = apply_perturbation(
            self.reads, "drop_anchor", seed=13, anchors=["both"] * len(self.reads), rate=1.0
        )
        self.assertTrue(all(x in ("left", "right", "inside") for x in a))

    def test_inject_foreign(self):
        r, a, s = apply_perturbation(
            self.reads,
            "inject_foreign",
            seed=17,
            anchors=self.anchors,
            strands=self.strands,
            count=3,
            length=30,
        )
        self.assertEqual(len(r), len(self.reads) + 3)
        self.assertEqual(len(a), len(self.reads) + 3)
        self.assertEqual(len(s), len(self.reads) + 3)

    def test_truncate_reads(self):
        r, _, _ = apply_perturbation(
            self.reads, "truncate_reads", seed=19, rate=1.0, keep_fraction=0.6
        )
        self.assertTrue(all(0 < len(x) < len(y) for x, y in zip(r, self.reads)))

    def test_pipeline_composition(self):
        spec = [
            {"op": "hp_jitter", "rate": 0.5, "min_run": 4, "delta": 1},
            {"op": "inject_empty", "fraction": 0.25},
            {"op": "shuffle_order"},
        ]
        out1 = apply_perturbations(
            self.reads, spec, seed=42, anchors=self.anchors, strands=self.strands
        )
        out2 = apply_perturbations(
            self.reads, spec, seed=42, anchors=self.anchors, strands=self.strands
        )
        self.assertEqual(out1, out2)
        self.assertGreater(len(out1[0]), len(self.reads))

    def test_unknown_op_raises(self):
        with self.assertRaises(ValueError):
            apply_perturbation(self.reads, "does_not_exist", seed=1)


if __name__ == "__main__":
    unittest.main()
