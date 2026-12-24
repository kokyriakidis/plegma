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
from scripts.cases.redteam import (
    OUTCOMES,
    classify_attack,
    is_empty_expected,
    main as redteam_main,
    spanning_empty_stats,
)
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


class TestRedteamCalibrationAndIntegration(unittest.TestCase):
    def test_outcomes_include_expected_empty(self):
        self.assertIn("EXPECTED_EMPTY", OUTCOMES)
        self.assertEqual(
            set(OUTCOMES),
            {
                "RESILIENT",
                "EXPECTED_EMPTY",
                "BOUNDED_DEGRADATION",
                "CRASH_OR_EMPTY",
                "SILENT_CORRUPTION",
            },
        )

    def test_spanning_empty_stats_and_is_empty_expected_boundaries(self):
        # 0% empty -> False
        self.assertEqual(spanning_empty_stats(["ACGT", "ACGT"]), (0, 2))
        self.assertFalse(is_empty_expected(["ACGT", "ACGT"]))

        # Exactly 50% empty BOTH reads -> NOT expected empty (strictly >50% required)
        self.assertEqual(spanning_empty_stats(["ACGT", ""]), (1, 2))
        self.assertFalse(is_empty_expected(["ACGT", ""]))
        self.assertFalse(is_empty_expected(["ACGT", "ACGT", "", ""]))

        # Strictly >50% empty BOTH reads -> expected empty
        self.assertEqual(spanning_empty_stats(["ACGT", "", ""]), (2, 3))
        self.assertTrue(is_empty_expected(["ACGT", "", ""]))
        self.assertTrue(is_empty_expected(["ACGT", "ACGT", "", "", ""]))

        # Non-BOTH empty reads (left, right, inside) do NOT vote for empty
        self.assertEqual(
            spanning_empty_stats(
                ["ACGT", "", "", ""], anchors=["both", "left", "right", "inside"]
            ),
            (0, 1),
        )
        self.assertFalse(
            is_empty_expected(
                ["ACGT", "", "", ""], anchors=["both", "left", "right", "inside"]
            )
        )
        # Integer anchors (0=both, 1=left, 2=right, 3=inside) behave identically
        self.assertFalse(
            is_empty_expected(["ACGT", "", "", ""], anchors=[0, 1, 2, 3])
        )
        self.assertTrue(
            is_empty_expected(["ACGT", "", ""], anchors=[1, 0, 0])
        )

        # All-inside anchors: consensus/poa yield [""], clustered still builds consensus
        self.assertTrue(
            is_empty_expected(["ACGT", "ACGT"], anchors=["inside", "inside"], kind="consensus")
        )
        self.assertTrue(
            is_empty_expected(["ACGT", "ACGT"], anchors=["inside", "inside"], kind="poa")
        )
        self.assertFalse(
            is_empty_expected(["ACGT", "ACGT"], anchors=["inside", "inside"], kind="clustered")
        )

        # Reference MSA: empty only when all sequences are empty
        self.assertFalse(is_empty_expected(["ACGT", "", ""], kind="ref"))
        self.assertTrue(is_empty_expected(["", ""], kind="ref"))

    def test_classify_expected_empty_vs_crash_or_empty(self):
        # Strictly >50% empty spanning reads -> EXPECTED_EMPTY for [""] or ["", ""]
        self.assertEqual(
            classify_attack(["ACGT"], [""], expected_empty=True), "EXPECTED_EMPTY"
        )
        self.assertEqual(
            classify_attack(["ACGT", "TGCA"], ["", ""], expected_empty=True),
            "EXPECTED_EMPTY",
        )
        # <=50% empty spanning reads -> empty output MUST be CRASH_OR_EMPTY
        self.assertEqual(
            classify_attack(["ACGT"], [""], expected_empty=False), "CRASH_OR_EMPTY"
        )
        # Zero-part output [] is ALWAYS CRASH_OR_EMPTY even if expected_empty=True
        self.assertEqual(
            classify_attack(["ACGT"], [], expected_empty=True), "CRASH_OR_EMPTY"
        )
        # Error ALWAYS classifies as CRASH_OR_EMPTY even if expected_empty=True
        self.assertEqual(
            classify_attack(["ACGT"], [""], error="Error: capi failure", expected_empty=True),
            "CRASH_OR_EMPTY",
        )
        self.assertEqual(
            classify_attack(["ACGT"], None, error="Error: crash", expected_empty=True),
            "CRASH_OR_EMPTY",
        )

    def test_classify_silent_corruption_detection(self):
        # Invalid bases outside ACGTN
        for bad in (["ACZ!"], ["ACGT-TG"], ["ACGT\x00"], ["AC GT"], ["1234"]):
            self.assertEqual(
                classify_attack(["ACGT"], bad),
                "SILENT_CORRUPTION",
                msg=f"expected SILENT_CORRUPTION for {bad!r}",
            )
        # Valid lowercase ACGTN is not corruption
        self.assertEqual(classify_attack(["acgt"], ["acgt"]), "RESILIENT")

        # Gap character - is allowed for ref MSA (allow_gaps=True) but invalid chars still fail
        self.assertEqual(
            classify_attack(["ACGT--TG"], ["ACGT--TG"], allow_gaps=True), "RESILIENT"
        )
        self.assertEqual(
            classify_attack(["ACGT--TG"], ["ACGT-?TG"], allow_gaps=True),
            "SILENT_CORRUPTION",
        )

        # Non-determinism takes precedence even over expected_empty=True
        self.assertEqual(
            classify_attack(
                ["ACGT"], [""], deterministic=False, expected_empty=True
            ),
            "SILENT_CORRUPTION",
        )
        self.assertEqual(
            classify_attack(["ACGT"], ["ACGT"], deterministic=False),
            "SILENT_CORRUPTION",
        )

    def test_classify_rc_equivalence_when_strand_auto(self):
        # Reverse-complement match is RESILIENT when allow_rc_match=True (strand=True)
        self.assertEqual(
            classify_attack(["AAAT"], ["ATTT"], allow_rc_match=True), "RESILIENT"
        )
        self.assertEqual(
            classify_attack(["AAAT"], ["ATTT"], allow_rc_match=False),
            "BOUNDED_DEGRADATION",
        )
        # Two-part unjoined or multi-cluster RC equivalence
        self.assertEqual(
            classify_attack(["AAAG", "CCCT"], ["AGGG", "CTTT"], allow_rc_match=True),
            "RESILIENT",
        )
        self.assertEqual(
            classify_attack(["AAAG", "CCCT"], ["CTTT", "AGGG"], allow_rc_match=True),
            "RESILIENT",
        )

    def test_redteam_e2e_flip_strand_ab_and_expected_empty_strict(self):
        seq = "ACGTTGCAAACTGACCCCGGTTAAAACGTACGTTGCAAACTGACCCCGGTTAAAACGT"
        case_file = {
            "category": "poa",
            "cases": [
                {
                    "id": "clean_non_palindromic",
                    "description": "Clean spanning reads for redteam calibration test",
                    "status": "pass",
                    "kind": "consensus",
                    "input": {
                        "sequences": [seq] * 10,
                        "anchors": ["both"] * 10,
                        "strands": [0, 1] * 5,
                        "options": {"pinned": False},
                    },
                    "expect": {"consensus": [seq], "must_be_deterministic": True},
                }
            ],
        }
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            cases_dir = td / "cases"
            (cases_dir / "poa").mkdir(parents=True)
            (cases_dir / "poa" / "clean.json").write_text(
                json.dumps(case_file), encoding="utf-8"
            )
            json_out = td / "redteam.json"
            rc = redteam_main(
                [
                    "--cases-dir",
                    str(cases_dir),
                    "--jobs",
                    "2",
                    "--strict",
                    "--json-out",
                    str(json_out),
                ]
            )
            self.assertEqual(rc, 0)
            report = json.loads(json_out.read_text(encoding="utf-8"))
            by_atk = {r["attack"]: r for r in report["results"]}
            self.assertEqual(by_atk["inject_empty_60"]["outcome"], "EXPECTED_EMPTY")
            self.assertTrue(by_atk["inject_empty_60"]["expected_empty"])
            self.assertGreater(
                by_atk["inject_empty_60"]["spanning_empty"] * 2,
                by_atk["inject_empty_60"]["spanning_total"],
            )
            self.assertEqual(by_atk["flip_strand_50_strand_on"]["outcome"], "RESILIENT")
            self.assertTrue(by_atk["flip_strand_50_strand_on"]["strand_auto"])
            self.assertFalse(by_atk["flip_strand_50_strand_off"]["strand_auto"])
            self.assertEqual(report["counts"].get("CRASH_OR_EMPTY", 0), 0)
            self.assertEqual(report["counts"].get("SILENT_CORRUPTION", 0), 0)

    def test_redteam_e2e_all_kinds_and_skips(self):
        h0 = "ACGTTGCAAACTGACCCCGGTTAAAACGTACGTTGCAAACTGACCCCGGTT"
        h1 = "ACGTTGCAAACTGTCCCCGGTTAAAACGTACGTTGCAAACTGTCCCCGGTT"
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            cases_dir = td / "cases"
            for cat in ("poa", "ref", "clustered", "phased", "capi"):
                (cases_dir / cat).mkdir(parents=True)
            (cases_dir / "poa" / "p.json").write_text(
                json.dumps(
                    {
                        "category": "poa",
                        "cases": [
                            {
                                "id": "poa_cons",
                                "description": "POA consensus",
                                "status": "pass",
                                "kind": "poa",
                                "input": {"sequences": [h0] * 6},
                                "expect": {"consensus": [h0]},
                            },
                            {
                                "id": "poa_gfa_skip",
                                "description": "POA GFA output should be cleanly skipped",
                                "status": "pass",
                                "kind": "poa",
                                "input": {
                                    "sequences": [h0] * 3,
                                    "options": {"output_mode": "gfa"},
                                },
                                "expect": {"min_parts": 1},
                            },
                        ],
                    }
                ),
                encoding="utf-8",
            )
            (cases_dir / "ref" / "r.json").write_text(
                json.dumps(
                    {
                        "category": "ref",
                        "cases": [
                            {
                                "id": "ref_case",
                                "description": "Reference-anchored MSA",
                                "status": "pass",
                                "kind": "ref",
                                "input": {"sequences": [h0, h0, h1]},
                                "expect": {"min_parts": 3},
                            }
                        ],
                    }
                ),
                encoding="utf-8",
            )
            (cases_dir / "clustered" / "c.json").write_text(
                json.dumps(
                    {
                        "category": "clustered",
                        "cases": [
                            {
                                "id": "clust_case",
                                "description": "Diploid clustered consensus",
                                "status": "pass",
                                "kind": "clustered",
                                "input": {
                                    "sequences": [h0] * 5 + [h1] * 5,
                                    "options": {"max_clusters": 2, "min_freq": 0.25},
                                },
                                "expect": {"min_parts": 1, "max_parts": 2},
                            }
                        ],
                    }
                ),
                encoding="utf-8",
            )
            (cases_dir / "phased" / "ph.json").write_text(
                json.dumps(
                    {
                        "category": "phased",
                        "cases": [
                            {
                                "id": "phased_case",
                                "description": "Phased consensus",
                                "status": "pass",
                                "kind": "phased",
                                "input": {
                                    "sequences": [h0] * 4 + [h1] * 4,
                                    "haplotypes": [0, 0, 0, 0, 1, 1, 1, 1],
                                },
                                "expect": {"min_parts": 2, "max_parts": 2},
                            }
                        ],
                    }
                ),
                encoding="utf-8",
            )
            (cases_dir / "capi" / "neg.json").write_text(
                json.dumps(
                    {
                        "category": "capi",
                        "cases": [
                            {
                                "id": "capi_neg_skip",
                                "description": "Negative allow_error case should be skipped",
                                "status": "pass",
                                "kind": "consensus",
                                "input": {"sequences": ["ACGT"]},
                                "expect": {"allow_error": True},
                            }
                        ],
                    }
                ),
                encoding="utf-8",
            )

            json_out = td / "all_kinds.json"
            rc = redteam_main(
                [
                    "--cases-dir",
                    str(cases_dir),
                    "--jobs",
                    "4",
                    "--strict",
                    "--json-out",
                    str(json_out),
                ]
            )
            self.assertEqual(rc, 0)
            report = json.loads(json_out.read_text(encoding="utf-8"))
            self.assertEqual(report["skipped"], 2)
            self.assertEqual(report["counts"].get("SILENT_CORRUPTION", 0), 0)
            self.assertEqual(report["counts"].get("CRASH_OR_EMPTY", 0), 0)
            kinds_seen = {r["kind"] for r in report["results"]}
            self.assertEqual(kinds_seen, {"poa", "ref", "clustered", "phased"})

    def test_redteam_strict_nonzero_on_unexpected_crash_or_empty(self):
        # 50% empty short homopolymer window: with strand=False, flip_strand_50 splits
        # non-empty reads into A+ vs T+ and collapses to [""] while <=50% are empty.
        # Non-strict returns 0 (no SILENT_CORRUPTION); --strict returns 1 (CRASH_OR_EMPTY > 0).
        # With strand=True (flip_strand_50_strand_on), --strict returns 0 and stays RESILIENT.
        case_file = {
            "category": "vg_call",
            "cases": [
                {
                    "id": "half_empty_hp",
                    "description": "50% empty short homopolymer window",
                    "status": "pass",
                    "kind": "consensus",
                    "input": {
                        "sequences": [
                            "", "", "", "", "AAA", "AAA", "AA", "AAAA", "", "", "AAAA", "A"
                        ],
                        "options": {
                            "pinned": False,
                            "polish_rounds": 50,
                            "likely_rounds": 20,
                        },
                    },
                    "expect": {"exact_any": ["", "A"], "allow_empty": True},
                }
            ],
        }
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            cases_dir = td / "cases"
            (cases_dir / "vg_call").mkdir(parents=True)
            (cases_dir / "vg_call" / "c.json").write_text(
                json.dumps(case_file), encoding="utf-8"
            )
            rc_nonstrict = redteam_main(
                [
                    "--cases-dir",
                    str(cases_dir),
                    "--attacks",
                    "flip_strand_50_strand_off",
                    "--jobs",
                    "1",
                ]
            )
            self.assertEqual(rc_nonstrict, 0)

            rc_strict_off = redteam_main(
                [
                    "--cases-dir",
                    str(cases_dir),
                    "--attacks",
                    "flip_strand_50_strand_off",
                    "--strict",
                    "--jobs",
                    "1",
                ]
            )
            self.assertEqual(rc_strict_off, 1)

            rc_strict_on = redteam_main(
                [
                    "--cases-dir",
                    str(cases_dir),
                    "--attacks",
                    "flip_strand_50_strand_on",
                    "--strict",
                    "--jobs",
                    "1",
                ]
            )
            self.assertEqual(rc_strict_on, 0)


if __name__ == "__main__":
    unittest.main()
