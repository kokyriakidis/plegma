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

_VALID_DNA = frozenset("ACGTNacgtn")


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
        self.assertEqual(reverse_complement(""), "")
        self.assertEqual(reverse_complement("acgtn"), "nacgt")
        for seq in ("A", "ACGT", "ACGTTGCAAAAACTGACCCCCGGTT", "aCgTn"):
            self.assertEqual(reverse_complement(reverse_complement(seq)), seq)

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
        with self.assertRaises(ValueError):
            apply_perturbations(self.reads, [{"op": "does_not_exist"}], seed=1)


class TestPerturbEdgeInputs(unittest.TestCase):
    """Boundary tests across all 8 ops on empty, all-empty, single-read, and homopolymer edges."""

    def test_all_8_ops_on_empty_read_list(self):
        self.assertEqual(len(VALID_PERTURB_OPS), 8)
        for op in VALID_PERTURB_OPS:
            # With None anchors/strands
            r, a, s = apply_perturbation([], op, seed=31, anchors=None, strands=None)
            self.assertIsNone(s, msg=f"{op}: strands should stay None")
            if op == "inject_empty":
                self.assertEqual(r, [""])
                self.assertIsNone(a)
            elif op == "inject_foreign":
                self.assertEqual(len(r), 2)
                self.assertTrue(all(len(seq) == 40 for seq in r))
                self.assertTrue(all(set(seq) <= set("ACGT") for seq in r))
                self.assertIsNone(a)
            elif op == "drop_anchor":
                self.assertEqual(r, [])
                self.assertEqual(a, [])
            else:
                self.assertEqual(r, [], msg=f"{op} mutated empty list unexpectedly")
                self.assertIsNone(a, msg=f"{op} anchors should stay None")

            # With explicit empty [] anchors/strands
            r2, a2, s2 = apply_perturbation([], op, seed=31, anchors=[], strands=[])
            self.assertEqual(len(r2), len(a2), msg=f"{op}: anchors length mismatch")
            self.assertEqual(len(r2), len(s2), msg=f"{op}: strands length mismatch")
            if op == "inject_empty":
                self.assertEqual(r2, [""])
                self.assertEqual(a2, ["both"])
                self.assertEqual(s2, [None])
            elif op == "inject_foreign":
                self.assertEqual(len(r2), 2)
                self.assertEqual(a2, ["both", "both"])
                self.assertEqual(s2, [None, None])

    def test_all_8_ops_on_all_empty_strings(self):
        reads = ["", "", ""]
        anchors = ["both", "left", "right"]
        strands = [0, 1, None]
        for op in VALID_PERTURB_OPS:
            r, a, s = apply_perturbation(
                reads, op, seed=37, anchors=anchors, strands=strands
            )
            self.assertEqual(len(r), len(a), msg=f"{op}: anchor misalignment")
            self.assertEqual(len(r), len(s), msg=f"{op}: strand misalignment")
            for seq in r:
                self.assertTrue(
                    all(ch in _VALID_DNA for ch in seq),
                    msg=f"{op}: invalid bases in {seq!r}",
                )
            if op in ("shuffle_order", "flip_strand", "hp_jitter", "drop_anchor", "truncate_reads"):
                self.assertEqual(r, ["", "", ""], msg=f"{op} changed empty strings")

    def test_all_8_ops_on_single_read(self):
        reads = ["AAAAACCCCC"]
        anchors = ["left"]
        strands = [0]

        # 1. shuffle_order
        r, a, s = apply_perturbation(reads, "shuffle_order", seed=1, anchors=anchors, strands=strands)
        self.assertEqual((r, a, s), (["AAAAACCCCC"], ["left"], [0]))

        # 2. flip_strand (rate=1.0)
        r, a, s = apply_perturbation(
            reads, "flip_strand", seed=1, anchors=anchors, strands=strands, rate=1.0
        )
        self.assertEqual(r, ["GGGGGTTTTT"])
        self.assertEqual(a, ["right"])
        self.assertEqual(s, [1])

        # 3. downsample keeps min_reads=1 even at tiny fraction
        r, a, s = apply_perturbation(
            reads, "downsample", seed=1, anchors=anchors, strands=strands, fraction=0.01, min_reads=1
        )
        self.assertEqual((r, a, s), (["AAAAACCCCC"], ["left"], [0]))

        # 4. inject_empty (insert and replace modes)
        r, a, s = apply_perturbation(
            reads, "inject_empty", seed=1, anchors=anchors, strands=strands, fraction=0.70
        )
        self.assertEqual(len(r), len(a))
        self.assertEqual(len(r), len(s))
        self.assertGreater(r.count(""), len(r) / 2)

        r_rep, a_rep, s_rep = apply_perturbation(
            reads, "inject_empty", seed=1, anchors=anchors, strands=strands, fraction=0.50, mode="replace"
        )
        self.assertEqual(r_rep, [""])
        self.assertEqual(a_rep, ["left"])
        self.assertEqual(s_rep, [0])

        # 5. hp_jitter
        r, a, s = apply_perturbation(
            reads, "hp_jitter", seed=1, anchors=anchors, strands=strands, rate=1.0, min_run=3, delta=2
        )
        self.assertEqual(len(r), 1)
        self.assertTrue(len(r[0]) >= 2)
        self.assertTrue(set(r[0]) <= {"A", "C"})
        self.assertEqual((a, s), (["left"], [0]))

        # 6. drop_anchor (left -> inside)
        r, a, s = apply_perturbation(
            reads, "drop_anchor", seed=1, anchors=anchors, strands=strands, rate=1.0
        )
        self.assertEqual(r, reads)
        self.assertEqual(a, ["inside"])
        self.assertEqual(s, [0])

        # 7. inject_foreign
        r, a, s = apply_perturbation(
            reads, "inject_foreign", seed=1, anchors=anchors, strands=strands, count=2
        )
        self.assertEqual(len(r), 3)
        self.assertEqual(len(a), 3)
        self.assertEqual(len(s), 3)
        self.assertTrue(all(len(x) == 10 for x in r))

        # 8. truncate_reads
        r, a, s = apply_perturbation(
            reads, "truncate_reads", seed=1, anchors=anchors, strands=strands, rate=1.0, keep_fraction=0.5
        )
        self.assertEqual(len(r), 1)
        self.assertEqual(len(r[0]), 5)
        self.assertEqual((a, s), (["left"], [0]))

    def test_homopolymer_jitter_edges(self):
        # Pure homopolymer stays single base and bounded by ±delta
        r, _, _ = apply_perturbation(
            ["AAAAAAAAAA"], "hp_jitter", seed=5, rate=1.0, min_run=3, delta=2
        )
        self.assertEqual(set(r[0]), {"A"})
        self.assertTrue(8 <= len(r[0]) <= 12)

        # Short run with huge delta never shrinks below 1 bp
        for seed in range(25):
            r, _, _ = apply_perturbation(
                ["AAA"], "hp_jitter", seed=seed, rate=1.0, min_run=3, delta=10
            )
            self.assertEqual(set(r[0]), {"A"})
            self.assertGreaterEqual(len(r[0]), 1)

        # Runs shorter than min_run and non-homopolymer sequences are untouched
        untouched = ["A", "AA", "ACGTACGT", "NNNNACGT"]
        r, _, _ = apply_perturbation(
            untouched, "hp_jitter", seed=7, rate=1.0, min_run=3, delta=2
        )
        self.assertEqual(r, untouched)

        # rate=0 or delta=0 are exact no-ops
        hp_seq = ["AAAAACCCCCGGGGGTTTTT"]
        self.assertEqual(
            apply_perturbation(hp_seq, "hp_jitter", seed=3, rate=0.0, min_run=3, delta=2)[0],
            hp_seq,
        )
        self.assertEqual(
            apply_perturbation(hp_seq, "hp_jitter", seed=3, rate=1.0, min_run=3, delta=0)[0],
            hp_seq,
        )

    def test_flip_strand_int_anchors_and_none_strand(self):
        reads = ["AAA", "CCC", "GGG", "TTT"]
        r, a, s = apply_perturbation(
            reads,
            "flip_strand",
            seed=2,
            anchors=[0, 1, 2, 3],
            strands=[0, 1, None, None],
            rate=1.0,
        )
        self.assertEqual(r, ["TTT", "GGG", "CCC", "AAA"])
        self.assertEqual(a, ["both", "right", "left", "inside"])
        self.assertEqual(s, [1, 0, None, None])

    def test_inject_empty_modes_and_zero_fraction(self):
        reads = ["ACGT"] * 10
        # fraction=0.0 is a no-op for both modes
        self.assertEqual(
            apply_perturbation(reads, "inject_empty", seed=1, fraction=0.0, mode="insert")[0],
            reads,
        )
        self.assertEqual(
            apply_perturbation(reads, "inject_empty", seed=1, fraction=0.0, mode="replace")[0],
            reads,
        )
        # replace mode preserves length
        r_rep, _, _ = apply_perturbation(
            reads, "inject_empty", seed=1, fraction=0.40, mode="replace"
        )
        self.assertEqual(len(r_rep), 10)
        self.assertEqual(r_rep.count(""), 4)

        # insert mode at 0.60 crosses >50% empty, at 0.25 stays <=50%
        r60, _, _ = apply_perturbation(reads, "inject_empty", seed=1, fraction=0.60)
        self.assertGreater(r60.count("") * 2, len(r60))
        r25, _, _ = apply_perturbation(reads, "inject_empty", seed=1, fraction=0.25)
        self.assertLessEqual(r25.count("") * 2, len(r25))

    def test_drop_anchor_none_baseline_and_explicit_target(self):
        reads = ["ACGT"] * 4
        r, a, s = apply_perturbation(
            reads, "drop_anchor", seed=3, anchors=None, strands=None, rate=1.0, target="inside"
        )
        self.assertEqual(r, reads)
        self.assertEqual(a, ["inside"] * 4)
        self.assertIsNone(s)

    def test_truncate_reads_sides_and_1bp_floor(self):
        r_pre, _, _ = apply_perturbation(
            ["ACGTACGTAC"], "truncate_reads", seed=1, rate=1.0, keep_fraction=0.4, side="prefix"
        )
        self.assertEqual(r_pre, ["ACGT"])

        r_suf, _, _ = apply_perturbation(
            ["ACGTACGTAC"], "truncate_reads", seed=1, rate=1.0, keep_fraction=0.4, side="suffix"
        )
        self.assertEqual(r_suf, ["GTAC"])

        # 1bp read must never be truncated to empty ""
        r_1bp, _, _ = apply_perturbation(
            ["G"], "truncate_reads", seed=1, rate=1.0, keep_fraction=0.1, side="prefix"
        )
        self.assertEqual(r_1bp, ["G"])

    def test_inject_foreign_zero_count(self):
        reads = ["ACGT", "TGCA"]
        r, a, s = apply_perturbation(
            reads, "inject_foreign", seed=1, anchors=["both", "both"], strands=[0, 1], count=0
        )
        self.assertEqual((r, a, s), (reads, ["both", "both"], [0, 1]))


if __name__ == "__main__":
    unittest.main()
