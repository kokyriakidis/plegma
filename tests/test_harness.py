"""Unit tests for scripts/harness/plgh.py (python3 -I tests/test_harness.py; standard library)."""

import os
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "harness"))

import plgh  # noqa: E402


class HarnessHelpersTest(unittest.TestCase):
    def test_edit_distance_basic_and_trimmed(self):
        self.assertEqual(plgh.edit_distance("", ""), 0)
        self.assertEqual(plgh.edit_distance("ACGT", ""), 4)
        self.assertEqual(plgh.edit_distance("", "TT"), 2)
        self.assertEqual(plgh.edit_distance("ACGT", "ACGT"), 0)
        self.assertEqual(plgh.edit_distance("ACGT", "AGGT"), 1)
        self.assertEqual(plgh.edit_distance("ACGT", "ACGTT"), 1)
        self.assertEqual(plgh.edit_distance("kitten", "sitting"), 3)
        # Prefix/suffix trimming keeps identical-flank long strings fast and exact
        flank = "ACGT" * 200
        self.assertEqual(plgh.edit_distance(flank + "AA" + flank, flank + "TT" + flank), 2)

    def test_edit_distance_banded_matches_exact(self):
        a = "ACGTTAGCTA" * 10
        b = "ACGTAGCTA" * 10
        exact = plgh.edit_distance(a, b)
        banded = plgh.edit_distance(a, b, max_band=32)
        self.assertEqual(banded, exact)

    def test_length_bucket(self):
        self.assertEqual(plgh.length_bucket(""), "0")
        self.assertEqual(plgh.length_bucket("*"), "0")
        self.assertEqual(plgh.length_bucket(0), "0")
        self.assertEqual(plgh.length_bucket("A"), "1-2")
        self.assertEqual(plgh.length_bucket("AC"), "1-2")
        self.assertEqual(plgh.length_bucket("ACG"), "3-10")
        self.assertEqual(plgh.length_bucket("A" * 10), "3-10")
        self.assertEqual(plgh.length_bucket("A" * 11), "11-100")
        self.assertEqual(plgh.length_bucket("A" * 100), "11-100")
        self.assertEqual(plgh.length_bucket("A" * 101), ">100")

    def test_classify_event(self):
        self.assertEqual(plgh.classify_event(["*", "AA", "A"], "A"), "empty-mix")
        self.assertEqual(plgh.classify_event(["", "CCC"], "C"), "empty-mix")
        self.assertEqual(plgh.classify_event(["AA", "AAA", "A"], "AA"), "homopolymer")
        self.assertEqual(plgh.classify_event(["ACGT", "AGGT"], "ACGT"), "other")
        self.assertEqual(plgh.classify_event(["*", "*"], "*"), "other")

    def test_score_vg_call_records_aggregation(self):
        records = [
            {
                "id": "s1",
                "pred": "A",
                "called": "AA",
                "vg_vote": "AA",
                "truth_h1": "A",
                "truth_h2": "A",
                "reads_csv": "*,AAAA,A,AA",
            },
            {
                "id": "s2",
                "pred": "ACGT",
                "called": "ACGT",
                "vg_vote": "ACGT",
                "truth_h1": "ACGT",
                "truth_h2": "AGGT",
                "reads_csv": "ACGT,ACGT,AGGT",
            },
            {
                "id": "s3",
                "pred": "TTTT",
                "called": "TT",
                "vg_vote": "TT",
                "truth_h1": "TT",
                "truth_h2": "TTT",
                "reads_csv": "TT,TTT,TTTT",
            },
        ]
        scored, summary = plgh.score_vg_call_records(records)
        self.assertEqual(len(scored), 3)
        ov = summary["overall"]
        self.assertEqual(ov["n"], 3)
        self.assertEqual(ov["exact"], 2)
        self.assertEqual(ov["total_edits"], 1)
        self.assertEqual(ov["vs_vote_win"], 1)
        self.assertEqual(ov["vs_vote_tie"], 1)
        self.assertEqual(ov["vs_vote_loss"], 1)
        self.assertEqual(ov["vs_called_win"], 1)
        self.assertEqual(ov["vs_called_tie"], 1)
        self.assertEqual(ov["vs_called_loss"], 1)

        self.assertEqual(summary["by_bucket"]["1-2"]["n"], 2)
        self.assertEqual(summary["by_bucket"]["3-10"]["n"], 1)
        self.assertEqual(summary["by_event"]["empty-mix"]["n"], 1)
        self.assertEqual(summary["by_event"]["homopolymer"]["n"], 1)
        self.assertEqual(summary["by_event"]["other"]["n"], 1)

    def test_gate_compare_identical_and_diff(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp) / "base"
            new = Path(tmp) / "new"
            (base / "golden").mkdir(parents=True)
            (new / "golden").mkdir(parents=True)
            (base / "golden" / "a.txt").write_bytes(b"hello\n")
            (new / "golden" / "a.txt").write_bytes(b"hello\n")
            (base / "regions_18t.tsv").write_bytes(b"r1\t0\n")
            (new / "regions_18t.tsv").write_bytes(b"r1\t0\n")
            (new / "regions_1t.tsv").write_bytes(b"r1\t0\n")

            res_ok = plgh.gate_compare(base, new)
            self.assertTrue(res_ok["ok"], res_ok)
            self.assertEqual(res_ok["diffs"], [])

            # Introduce a diff in golden
            (new / "golden" / "a.txt").write_bytes(b"HELLO\n")
            res_diff = plgh.gate_compare(base, new)
            self.assertFalse(res_diff["ok"])
            self.assertTrue(any("golden/a.txt" in d for d in res_diff["diffs"]))

            # Determinism diff
            (new / "golden" / "a.txt").write_bytes(b"hello\n")
            (new / "regions_1t.tsv").write_bytes(b"r1\t1\n")
            res_det = plgh.gate_compare(base, new)
            self.assertFalse(res_det["ok"])
            self.assertTrue(any("determinism" in d for d in res_det["diffs"]))

    def test_vntr_msa_row_validator(self):
        inputs = [("r0", "ACGTACGT"), ("r1", "ACGTCGT")]
        good_msa = [("r0", "ACGTACGT"), ("r1", "ACGT-CGT")]
        res = plgh.validate_msa_rows(good_msa, inputs)
        self.assertTrue(res["ok"], res)
        self.assertEqual(res["msa_len"], 8)
        self.assertEqual(res["max_seq_len"], 8)
        self.assertEqual(res["width_ratio"], 1.0)

        bad_seq = [("r0", "ACGTACGT"), ("r1", "ACGT-GGT")]
        res_bad = plgh.validate_msa_rows(bad_seq, inputs)
        self.assertFalse(res_bad["ok"])
        self.assertTrue(any("row 1 mismatch" in e for e in res_bad["errors"]))

        ragged = [("r0", "ACGTACGT"), ("r1", "ACGT-CGT-")]
        res_rag = plgh.validate_msa_rows(ragged, inputs)
        self.assertFalse(res_rag["ok"])
        self.assertTrue(any("ragged" in e for e in res_rag["errors"]))

        wrong_count = [("r0", "ACGTACGT")]
        res_cnt = plgh.validate_msa_rows(wrong_count, inputs)
        self.assertFalse(res_cnt["ok"])
        self.assertTrue(any("row count" in e for e in res_cnt["errors"]))


if __name__ == "__main__":
    unittest.main()
