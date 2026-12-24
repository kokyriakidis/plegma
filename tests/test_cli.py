"""CLI smoke and refusal tests against build/plegma (python3 -I tests/test_cli.py; standard library)."""

import os
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
BINARY = ROOT / "build" / "plegma"


def run_cli(*argv):
    proc = subprocess.run([str(BINARY), *argv], capture_output=True, text=True, timeout=60)
    return proc.returncode, proc.stdout, proc.stderr


@unittest.skipUnless(BINARY.is_file() and os.access(BINARY, os.X_OK), f"{BINARY} not built")
class CliTest(unittest.TestCase):
    def test_help_and_version(self):
        code, out, err = run_cli("--help")
        self.assertEqual(code, 0, out + err)
        self.assertIn("Usage: plegma", out + err)

        code1, out1, err1 = run_cli("--version")
        code2, out2, err2 = run_cli("--version")
        self.assertEqual(code1, 0, out1 + err1)
        self.assertEqual(code2, 0, out2 + err2)
        self.assertTrue((out1 + err1).startswith("plegma "), out1 + err1)
        self.assertEqual(out1 + err1, out2 + err2)

    def test_unknown_subcommand_and_flag_refused(self):
        code, out, err = run_cli("bogus-cmd")
        self.assertNotEqual(code, 0)
        self.assertIn("unknown command", out + err)

        code, out, err = run_cli("poa", "--no-such-flag", "x.fa")
        self.assertNotEqual(code, 0)
        self.assertIn("unknown option", out + err)

        code, out, err = run_cli("ref", "--no-such-flag", "x.fa")
        self.assertNotEqual(code, 0)
        self.assertIn("unknown option", out + err)

    def test_invalid_parameter_values_refused(self):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as tf:
            tf.write(">r0\nACGTACGT\n>r1\nACGTACGT\n")
            fa = tf.name
        try:
            for argv, expected in (
                (("poa", "-t", "0", fa), "thread"),
                (("poa", "-d", "0", fa), "-d"),
                (("poa", "-r", "9", fa), "-r"),
                (("poa", "-r", "-1", fa), "-r"),
                (("poa", "-q", "1.5", fa), "-q"),
                (("poa", "-q", "-0.1", fa), "-q"),
            ):
                with self.subTest(argv=argv):
                    code, out, err = run_cli(*argv)
                    self.assertNotEqual(code, 0, f"expected failure for {argv}")
                    self.assertIn(expected, out + err)
        finally:
            os.unlink(fa)

    def test_missing_input_file_refused(self):
        code, out, err = run_cli("poa", "/nonexistent/plegma_missing_input.fa")
        self.assertNotEqual(code, 0)
        self.assertTrue((out + err).strip())

        code, out, err = run_cli("ref", "/nonexistent/plegma_missing_input.fa")
        self.assertNotEqual(code, 0)
        self.assertTrue((out + err).strip())

    def test_poa_and_ref_smoke_on_tiny_fasta(self):
        with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as tf:
            tf.write(
                ">r0\nACGTACGTACGT\n"
                ">r1\nACGTACGTACGT\n"
                ">r2\nACGTTCGTACGT\n"
            )
            fa = tf.name
        try:
            code, out, err = run_cli("poa", fa)
            self.assertEqual(code, 0, err)
            self.assertIn(">", out)
            self.assertIn("ACGTACGTACGT", out)

            code, out, err = run_cli("poa", "-r", "1", fa)
            self.assertEqual(code, 0, err)
            self.assertEqual(out.count(">"), 3, out)

            code, out, err = run_cli("ref", "-r", "1", fa)
            self.assertEqual(code, 0, err)
            self.assertEqual(out.count(">"), 3, out)
        finally:
            os.unlink(fa)


if __name__ == "__main__":
    unittest.main()
