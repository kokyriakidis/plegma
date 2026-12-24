#!/usr/bin/env python3
"""Unit tests for scripts/eval_swarm/board.py (stdlib-only unittest)."""

import concurrent.futures
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
BOARD = REPO_ROOT / "scripts" / "eval_swarm" / "board.py"


def _run_board(queue: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-I", str(BOARD), "--queue", str(queue), *args],
        capture_output=True,
        text=True,
        check=False,
    )


class TestEvalSwarmBoard(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.queue = self.tmp / "queue.json"

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_full_lifecycle_and_report(self) -> None:
        r = _run_board(self.queue, "init")
        self.assertEqual(r.returncode, 0, r.stderr)

        r = _run_board(
            self.queue,
            "create",
            "--id",
            "t1",
            "--title",
            "Check determinism",
            "--category",
            "parallel",
            "--pattern",
            "determinism_gate",
            "--targets",
            "tests/test_parallel_scratch.mojo,tests/region_cases.mojo",
            "--cmd",
            f"{sys.executable} -c \"print('ok')\"",
        )
        self.assertEqual(r.returncode, 0, r.stderr)

        # Claim
        r = _run_board(self.queue, "claim", "--agent", "worker-a", "--id", "t1")
        self.assertEqual(r.returncode, 0, r.stderr)
        claimed = json.loads(r.stdout)
        self.assertEqual(claimed["status"], "claimed")
        self.assertEqual(claimed["claimed_by"], "worker-a")

        # Cannot submit before verify passes
        r = _run_board(self.queue, "submit", "t1", "--agent", "worker-a", "--summary", "too early")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("passing verify", r.stderr)

        # Verify
        r = _run_board(self.queue, "verify", "t1", "--cwd", str(self.tmp))
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("PASS", r.stdout)

        # Submit with wrong agent fails
        r = _run_board(self.queue, "submit", "t1", "--agent", "worker-b", "--summary", "wrong owner")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("worker-a", r.stderr)

        # Submit with owning agent succeeds
        r = _run_board(self.queue, "submit", "t1", "--agent", "worker-a", "--summary", "all green")
        self.assertEqual(r.returncode, 0, r.stderr)

        # Review: needs_revision clears claimed_by so it can be reclaimed
        r = _run_board(
            self.queue,
            "review",
            "t1",
            "--reviewer",
            "rev-1",
            "--verdict",
            "needs_revision",
            "--notes",
            "add edge case",
        )
        self.assertEqual(r.returncode, 0, r.stderr)

        r = _run_board(self.queue, "claim", "--agent", "worker-b", "--category", "parallel")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(json.loads(r.stdout)["claimed_by"], "worker-b")

        r = _run_board(self.queue, "verify", "t1", "--cwd", str(self.tmp))
        self.assertEqual(r.returncode, 0, r.stderr)
        r = _run_board(self.queue, "submit", "t1", "--agent", "worker-b", "--summary", "edge case added")
        self.assertEqual(r.returncode, 0, r.stderr)
        r = _run_board(
            self.queue,
            "review",
            "t1",
            "--reviewer",
            "rev-1",
            "--verdict",
            "accepted",
            "--notes",
            "looks good",
        )
        self.assertEqual(r.returncode, 0, r.stderr)

        # Status & report
        r = _run_board(self.queue, "status")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("t1\taccepted\tdeterminism_gate\tworker-b\tpass\tCheck determinism", r.stdout)

        report_path = self.tmp / "report.md"
        r = _run_board(self.queue, "report", "--out", str(report_path))
        self.assertEqual(r.returncode, 0, r.stderr)
        report = report_path.read_text(encoding="utf-8")
        self.assertIn("# plegma Eval Swarm Report", report)
        self.assertIn("**accepted**: 1", report)
        self.assertIn("edge case added", report)
        self.assertIn("looks good", report)

    def test_failed_verify_blocks_submit(self) -> None:
        _run_board(self.queue, "init")
        r = _run_board(
            self.queue,
            "create",
            "--id",
            "fail-1",
            "--title",
            "Failing check",
            "--category",
            "surface",
            "--pattern",
            "public_surface",
            "--cmd",
            f"{sys.executable} -c \"import sys; sys.stderr.write('boom\\n'); sys.exit(3)\"",
        )
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(_run_board(self.queue, "claim", "--agent", "w1", "--id", "fail-1").returncode, 0)

        r = _run_board(self.queue, "verify", "fail-1", "--cwd", str(self.tmp))
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("FAIL", r.stdout)
        self.assertIn("boom", r.stdout)

        r = _run_board(self.queue, "submit", "fail-1", "--agent", "w1", "--summary", "should fail")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("passing verify", r.stderr)

        data = json.loads(self.queue.read_text(encoding="utf-8"))
        task = data["tasks"][0]
        self.assertEqual(task["status"], "in_progress")
        self.assertFalse(task["verify"]["ok"])

    def test_concurrent_claims_are_exclusive(self) -> None:
        _run_board(self.queue, "init")
        n_tasks = 6
        for i in range(n_tasks):
            r = _run_board(
                self.queue,
                "create",
                "--id",
                f"c{i}",
                "--title",
                f"Task {i}",
                "--category",
                "stress",
                "--pattern",
                "property_stress",
                "--cmd",
                f"{sys.executable} -c \"print({i})\"",
            )
            self.assertEqual(r.returncode, 0, r.stderr)

        n_agents = 10

        def claim_one(idx: int) -> tuple[int, str]:
            proc = _run_board(self.queue, "claim", "--agent", f"agent-{idx}")
            return proc.returncode, proc.stdout

        with concurrent.futures.ThreadPoolExecutor(max_workers=n_agents) as pool:
            results = list(pool.map(claim_one, range(n_agents)))

        claimed_ids = []
        empty_count = 0
        for rc, out in results:
            if rc == 0:
                claimed_ids.append(json.loads(out)["id"])
            elif rc == 2:
                empty_count += 1
            else:
                self.fail(f"unexpected exit code {rc}: {out}")

        self.assertEqual(len(claimed_ids), n_tasks)
        self.assertEqual(len(set(claimed_ids)), n_tasks)
        self.assertEqual(empty_count, n_agents - n_tasks)


if __name__ == "__main__":
    unittest.main()
