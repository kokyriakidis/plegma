#!/usr/bin/env python3
"""Stdlib-only unittest suite for plegma case registry schema, runner, capture, and redteam."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from scripts.cases.capture_case import capture_from_fasta, capture_from_vg_row
from scripts.cases.redteam import classify_attack
from scripts.cases.run_cases import main as run_cases_main
from scripts.cases.schema import (
    VALID_CATEGORIES,
    audit_coverage,
    check_expectations,
    edit_distance,
    evaluate_case_result,
    load_case_file,
    validate_case,
    validate_case_file_data,
)


def _valid_case(**overrides):
    case = {
        "id": "simple_poa",
        "description": "Two identical reads produce themselves",
        "status": "pass",
        "kind": "consensus",
        "input": {"sequences": ["ACGTACGTAC", "ACGTACGTAC"]},
        "expect": {
            "consensus": ["ACGTACGTAC"],
            "must_be_deterministic": True,
            "allow_empty": False,
        },
    }
    case.update(overrides)
    return case


class TestSchemaValidation(unittest.TestCase):
    def test_valid_case_passes(self):
        self.assertEqual(validate_case(_valid_case()), [])

    def test_invalid_id_rejected(self):
        errs = validate_case(_valid_case(id="Bad-ID!"))
        self.assertTrue(any("id" in e for e in errs))

    def test_invalid_status_and_kind_rejected(self):
        errs = validate_case(_valid_case(status="broken", kind="unknown"))
        self.assertTrue(any("status" in e for e in errs))
        self.assertTrue(any("kind" in e for e in errs))

    def test_phased_requires_haplotypes(self):
        errs = validate_case(_valid_case(kind="phased"))
        self.assertTrue(any("haplotypes" in e for e in errs))

    def test_anchor_length_mismatch_rejected(self):
        c = _valid_case(
            input={"sequences": ["ACGT", "ACGT"], "anchors": ["both"]}
        )
        errs = validate_case(c)
        self.assertTrue(any("anchors length" in e for e in errs))

    def test_collection_duplicate_id_rejected(self):
        data = {
            "category": "poa",
            "cases": [_valid_case(id="dup"), _valid_case(id="dup")],
        }
        errs = validate_case_file_data(data)
        self.assertTrue(any("duplicate" in e for e in errs))

    def test_all_categories_known(self):
        expected = {
            "vg_call",
            "regions",
            "poa",
            "ref",
            "clustered",
            "phased",
            "polish",
            "homopolymer",
            "capi",
        }
        self.assertEqual(set(VALID_CATEGORIES), expected)


class TestEvaluation(unittest.TestCase):
    def test_edit_distance(self):
        self.assertEqual(edit_distance("ACGT", "ACGT"), 0)
        self.assertEqual(edit_distance("ACGT", "ACAT"), 1)
        self.assertEqual(edit_distance("AAA", "AAAAA"), 2)
        self.assertEqual(edit_distance("", "ACG"), 3)

    def test_pass_and_fail(self):
        c = _valid_case()
        self.assertEqual(
            evaluate_case_result(c, {"parts": ["ACGTACGTAC"], "deterministic": True}),
            "PASS",
        )
        self.assertEqual(
            evaluate_case_result(c, {"parts": ["ACGTTT"], "deterministic": True}),
            "FAIL",
        )

    def test_xfail_xpass_calibration_fail_skip(self):
        c = _valid_case(status="xfail")
        self.assertEqual(evaluate_case_result(c, {"skip": True}), "SKIP")
        self.assertEqual(
            evaluate_case_result(c, {"parts": ["ACGTACGTAC"], "deterministic": True}),
            "XPASS",
        )
        self.assertEqual(
            evaluate_case_result(c, {"parts": ["ACGTTT"], "deterministic": True}),
            "XFAIL",
        )
        self.assertEqual(
            evaluate_case_result(c, {"parts": [], "error": "RuntimeError: boom"}),
            "CALIBRATION_FAIL",
        )
        self.assertEqual(
            evaluate_case_result(c, {"parts": []}),
            "CALIBRATION_FAIL",
        )

    def test_expect_options(self):
        exp = {
            "exact_any": ["ACGTACGT", "TGCATGCA"],
            "max_edit_distance": 1,
            "max_width_ratio": 1.5,
            "min_parts": 1,
            "max_parts": 2,
            "must_be_deterministic": True,
        }
        self.assertEqual(
            check_expectations(
                exp,
                {"parts": ["ACGTACGA"], "deterministic": True, "input_width": 8},
            ),
            [],
        )
        reasons = check_expectations(
            exp,
            {"parts": ["ACGTACGTACGTACGT"], "deterministic": False, "input_width": 8},
        )
        self.assertTrue(len(reasons) >= 2)


class TestRunnerAndCapture(unittest.TestCase):
    def test_capture_and_run_capi(self):
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            cases_dir = td / "cases"
            fa = td / "reads.fa"
            fa.write_text(
                ">r1 anchor=both strand=0\nACGTACGTACGT\n"
                ">r2 anchor=both strand=1\nACGTACGTACGT\n",
                encoding="utf-8",
            )
            out_path = capture_from_fasta(
                fa,
                category="poa",
                case_id="cap_test_1",
                description="Captured FASTA roundtrip test",
                status="pass",
                expected_consensus=["ACGTACGTACGT"],
                out_dir=cases_dir,
            )
            self.assertTrue(out_path.is_file())
            cat, cases = load_case_file(out_path)
            self.assertEqual(cat, "poa")
            self.assertEqual(len(cases), 1)

            vg_path = capture_from_vg_row(
                {
                    "locus": "chr1:100-120",
                    "sequences": ["ACGTTGCAAACTG", "ACGTTGCAAACTG"],
                    "expected_consensus": ["ACGTTGCAAACTG"],
                },
                status="pass",
                out_dir=cases_dir,
            )
            self.assertTrue(vg_path.is_file())

            cov = audit_coverage(cases_dir)
            self.assertEqual(cov["covered"], ["poa", "vg_call"])
            self.assertEqual(cov["errors"], [])

            json_out = td / "results.json"
            rc = run_cases_main(
                [
                    "--cases-dir",
                    str(cases_dir),
                    "--backend",
                    "capi",
                    "--strict-xpass",
                    "--json-out",
                    str(json_out),
                ]
            )
            self.assertEqual(rc, 0)
            report = json.loads(json_out.read_text(encoding="utf-8"))
            self.assertEqual(report["counts"].get("PASS"), 2)

    def test_redteam_classify(self):
        self.assertEqual(classify_attack(["ACGT"], ["ACGT"]), "RESILIENT")
        self.assertEqual(classify_attack(["ACGT"], ["ACAT"]), "BOUNDED_DEGRADATION")
        self.assertEqual(classify_attack(["ACGT"], []), "CRASH_OR_EMPTY")
        self.assertEqual(
            classify_attack(["ACGT"], None, error="RuntimeError: crash"),
            "CRASH_OR_EMPTY",
        )
        self.assertEqual(
            classify_attack(["ACGT"], ["ACZ!"]), "SILENT_CORRUPTION"
        )
        self.assertEqual(
            classify_attack(["ACGT"], ["ACGT"], deterministic=False),
            "SILENT_CORRUPTION",
        )


if __name__ == "__main__":
    unittest.main()
