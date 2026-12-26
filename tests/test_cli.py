"""CLI smoke, contract, and refusal tests against build/plegma (python3 -I tests/test_cli.py; stdlib only)."""

import os
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
BINARY = ROOT / "build" / "plegma"


def run_cli(*argv):
    proc = subprocess.run([str(BINARY), *argv], capture_output=True, text=True, timeout=60)
    return proc.returncode, proc.stdout, proc.stderr


def parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    chunks: list[str] = []
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(chunks)))
            name = line[1:].strip()
            chunks = []
        else:
            if name is None:
                raise AssertionError(f"FASTA sequence line before header: {line!r}")
            chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> Path:
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records), encoding="utf-8")
    return path


def parse_gfa(text: str):
    headers = []
    segments: dict[str, str] = {}
    links = []
    paths: dict[str, list[str]] = {}
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        fields = line.split("\t")
        tag = fields[0]
        if tag == "H":
            headers.append(fields[1:])
        elif tag == "S":
            segments[fields[1]] = fields[2]
        elif tag == "L":
            links.append(fields[1:])
        elif tag == "P":
            steps = [s for s in fields[2].split(",") if s]
            paths[fields[1]] = steps
    return headers, segments, links, paths


def reconstruct_path_sequence(segments: dict[str, str], steps: list[str]) -> str:
    pieces = []
    for step in steps:
        if not step.endswith("+"):
            raise AssertionError(f"unexpected non-forward GFA step: {step!r}")
        seg_id = step[:-1]
        pieces.append(segments[seg_id])
    return "".join(pieces)


@unittest.skipUnless(BINARY.is_file() and os.access(BINARY, os.X_OK), f"{BINARY} not built")
class CliTest(unittest.TestCase):
    def test_help_and_version(self):
        help_outputs = []
        for argv in (("--help",), ("-h",), ("poa", "-h"), ("ref", "-h")):
            with self.subTest(argv=argv):
                code, out, err = run_cli(*argv)
                self.assertEqual(code, 0, f"{argv} failed: {err}")
                self.assertEqual(err, "", f"unexpected stderr for {argv}: {err!r}")
                self.assertIn("Usage: plegma", out)
                self.assertIn("poa options:", out)
                self.assertIn("ref options:", out)
                help_outputs.append(out)
        # All four help invocations produce identical usage text.
        self.assertEqual(len(set(help_outputs)), 1, "help outputs diverged across flags/subcommands")

        version_mojo = (ROOT / "plegma" / "version.mojo").read_text(encoding="utf-8")
        expected_version = re.search(r'comptime VERSION = "([^"]+)"', version_mojo).group(1)

        code1, out1, err1 = run_cli("--version")
        code2, out2, err2 = run_cli("--version")
        self.assertEqual(code1, 0, err1)
        self.assertEqual(code2, 0, err2)
        self.assertEqual(err1, "")
        self.assertEqual(err2, "")
        self.assertEqual(out1.strip(), f"plegma {expected_version}")
        self.assertEqual(out1, out2)

    def test_unknown_subcommand_flag_and_cross_command_flags_refused(self):
        with tempfile.TemporaryDirectory() as td:
            fa = str(write_fasta(Path(td) / "reads.fa", [("r0", "ACGTACGT"), ("r1", "ACGTACGT")]))
            cases = (
                (("bogus-cmd",), "unknown command"),
                (("poa", "--no-such-flag", fa), "unknown option"),
                (("ref", "--no-such-flag", fa), "unknown option"),
                (("poa", "-F", fa, fa), "unknown option"),
                (("ref", "-H", fa, fa), "unknown option"),
            )
            for argv, expected in cases:
                with self.subTest(argv=argv):
                    code, out, err = run_cli(*argv)
                    self.assertNotEqual(code, 0, f"expected refusal for {argv}")
                    self.assertEqual(out, "", f"expected empty stdout on refusal for {argv}: {out!r}")
                    self.assertIn("plegma:", err)
                    self.assertIn(expected, err)

    def test_invalid_parameter_values_refused(self):
        with tempfile.TemporaryDirectory() as td:
            fa = str(write_fasta(Path(td) / "reads.fa", [("r0", "ACGTACGT"), ("r1", "ACGTACGT")]))
            cases = (
                (("poa", "-t", "0", fa), "thread"),
                (("poa", "-t", "-1", fa), "thread"),
                (("poa", "-d", "0", fa), "-d"),
                (("poa", "-r", "9", fa), "-r"),
                (("poa", "-r", "-1", fa), "-r"),
                (("poa", "-a", "9", fa), "-a"),
                (("poa", "-q", "-0.1", fa), "-q"),
                (("poa", "-q", "1.5", fa), "-q"),
                (("poa", "--batch", "0", fa), "batch_size"),
            )
            for argv, expected in cases:
                with self.subTest(argv=argv):
                    code, out, err = run_cli(*argv)
                    self.assertNotEqual(code, 0, f"expected failure for {argv}")
                    self.assertEqual(out, "", f"expected empty stdout on refusal for {argv}: {out!r}")
                    self.assertIn("plegma:", err)
                    self.assertIn(expected, err)

    def test_missing_files_refused(self):
        with tempfile.TemporaryDirectory() as td:
            fa = str(write_fasta(Path(td) / "reads.fa", [("r0", "ACGTACGT"), ("r1", "ACGTACGT")]))
            missing_in = "/nonexistent/plegma_missing_input.fa"
            missing_model = "/nonexistent/plegma_missing_model.csv"
            missing_flanks = "/nonexistent/plegma_missing_flanks.fa"
            for argv in (
                ("poa", missing_in),
                ("ref", missing_in),
                ("poa", "-H", missing_model, fa),
                ("ref", "-F", missing_flanks, fa),
            ):
                with self.subTest(argv=argv):
                    code, out, err = run_cli(*argv)
                    self.assertNotEqual(code, 0, f"expected failure for {argv}")
                    self.assertEqual(out, "", f"expected empty stdout on failure for {argv}: {out!r}")
                    self.assertIn("plegma:", err)
                    self.assertTrue(err.strip())

    def test_poa_consensus_msa_and_both_outputs(self):
        reads = [
            ("r0", "ACGTACGTACGTACGT"),
            ("r1", "ACGTACGTACGTACGT"),
            ("r2", "ACGTTCGTACGTACGT"),
            ("r3", "ACGTACGTCGTACGT"),
        ]
        with tempfile.TemporaryDirectory() as td:
            fa = str(write_fasta(Path(td) / "reads.fa", reads))

            # -r 0: consensus FASTA
            code, out0, err = run_cli("poa", "-r", "0", fa)
            self.assertEqual(code, 0, err)
            self.assertEqual(err, "")
            cons_records = parse_fasta(out0)
            self.assertEqual(len(cons_records), 1, out0)
            self.assertEqual(cons_records[0][1], "ACGTACGTACGTACGT")
            self.assertNotIn("-", cons_records[0][1])

            # -r 1: equal-length MSA FASTA whose ungapped rows equal inputs
            code, out1, err = run_cli("poa", "-r", "1", fa)
            self.assertEqual(code, 0, err)
            self.assertEqual(err, "")
            msa_records = parse_fasta(out1)
            self.assertEqual([n for n, _ in msa_records], [n for n, _ in reads])
            row_lengths = {len(seq) for _, seq in msa_records}
            self.assertEqual(len(row_lengths), 1, f"unequal MSA row lengths: {msa_records}")
            for (_, aligned), (_, raw) in zip(msa_records, reads):
                self.assertEqual(aligned.replace("-", ""), raw)

            # -r 2: consensus followed by equal-length MSA
            code, out2, err = run_cli("poa", "-r", "2", fa)
            self.assertEqual(code, 0, err)
            self.assertEqual(err, "")
            both_records = parse_fasta(out2)
            self.assertEqual(len(both_records), 1 + len(reads), out2)
            self.assertEqual(both_records[0], cons_records[0])
            self.assertEqual(both_records[1:], msa_records)

    def test_poa_gfa_outputs(self):
        reads = [
            ("r0", "ACGTACGTACGTACGT"),
            ("r1", "ACGTACGTACGTACGT"),
            ("r2", "ACGTTCGTACGTACGT"),
            ("r3", "ACGTACGTCGTACGT"),
        ]
        with tempfile.TemporaryDirectory() as td:
            fa = str(write_fasta(Path(td) / "reads.fa", reads))

            for mode, expect_cons in (("3", False), ("4", True)):
                with self.subTest(mode=mode):
                    code, out, err = run_cli("poa", "-r", mode, fa)
                    self.assertEqual(code, 0, err)
                    self.assertEqual(err, "")
                    headers, segments, links, paths = parse_gfa(out)
                    self.assertIn(["VN:Z:1.0"], headers, f"missing GFA 1.0 header: {out}")
                    self.assertGreater(len(segments), 0, "expected GFA S records")
                    self.assertGreater(len(links), 0, "expected GFA L records")
                    for link in links:
                        self.assertGreaterEqual(len(link), 5, f"malformed GFA L record: {link}")
                        from_id, from_ori, to_id, to_ori, overlap = link[:5]
                        self.assertIn(from_id, segments)
                        self.assertIn(to_id, segments)
                        self.assertIn(from_ori, ("+", "-"))
                        self.assertIn(to_ori, ("+", "-"))
                        self.assertTrue(overlap.endswith("M"), f"unexpected GFA overlap: {overlap}")
                    for name, raw in reads:
                        self.assertIn(name, paths, f"missing GFA P record for {name}")
                        self.assertEqual(reconstruct_path_sequence(segments, paths[name]), raw)
                    if expect_cons:
                        self.assertIn("Consensus_sequence", paths, "expected Consensus_sequence P-line for -r 4")
                        self.assertEqual(
                            reconstruct_path_sequence(segments, paths["Consensus_sequence"]),
                            "ACGTACGTACGTACGT",
                        )
                    else:
                        self.assertNotIn("Consensus_sequence", paths, "unexpected Consensus_sequence P-line for -r 3")

    def test_poa_diploid_consensus(self):
        hap0 = "ACGTACGTAAAACGTACGTAAAACGTACGTACGTAC"
        hap1 = "ACGTACGTTTTTCGTACGTTTTTCGTACGTACGTAC"
        reads = [(f"a{i}", hap0) for i in range(4)] + [(f"b{i}", hap1) for i in range(4)]
        with tempfile.TemporaryDirectory() as td:
            fa = str(write_fasta(Path(td) / "diploid.fa", reads))
            code, out, err = run_cli("poa", "-d", "2", fa)
            self.assertEqual(code, 0, err)
            self.assertEqual(err, "")
            records = parse_fasta(out)
            self.assertEqual(len(records), 2, f"expected 2 diploid consensus sequences: {out}")
            self.assertEqual({seq for _, seq in records}, {hap0, hap1})

    def test_poa_thread_determinism(self):
        hap0 = "ACGTACGTAAAACGTACGTAAAACGTACGTACGTAC"
        hap1 = "ACGTACGTTTTTCGTACGTTTTTCGTACGTACGTAC"
        reads = [
            ("a0", hap0),
            ("a1", hap0),
            ("a2", "ACGTACGTAAAACGTACGTAAATCGTACGTACGTAC"),
            ("a3", hap0),
            ("b0", hap1),
            ("b1", hap1),
            ("b2", "ACGTACGTTTTTCGTACGTTTTACGTACGTACGTAC"),
            ("b3", hap1),
        ]
        with tempfile.TemporaryDirectory() as td:
            fa = str(write_fasta(Path(td) / "reads.fa", reads))
            for extra in (("-r", "0"), ("-r", "1"), ("-d", "2")):
                with self.subTest(extra=extra):
                    c1, out1, err1 = run_cli("poa", "-t", "1", *extra, fa)
                    c4, out4, err4 = run_cli("poa", "-t", "4", *extra, fa)
                    self.assertEqual(c1, 0, err1)
                    self.assertEqual(c4, 0, err4)
                    self.assertEqual(err1, "")
                    self.assertEqual(err4, "")
                    self.assertEqual(out1, out4, f"-t 1 and -t 4 differed for {extra}")

    def test_ref_msa_smoke(self):
        seqs = [
            ("ref", "ACGTACGTACGTACGT"),
            ("snp", "ACGTTCGTACGTACGT"),
            ("ins", "ACGTACGTTTACGTACGT"),
            ("del", "ACGTACGTACGT"),
        ]
        with tempfile.TemporaryDirectory() as td:
            fa = str(write_fasta(Path(td) / "alleles.fa", seqs))
            code, out, err = run_cli("ref", "-r", "1", fa)
            self.assertEqual(code, 0, err)
            self.assertEqual(err, "")
            records = parse_fasta(out)
            self.assertEqual([n for n, _ in records], [n for n, _ in seqs])
            lengths = {len(seq) for _, seq in records}
            self.assertEqual(len(lengths), 1, f"ref MSA rows not equal length: {records}")
            for (_, aligned), (_, raw) in zip(records, seqs):
                self.assertEqual(aligned.replace("-", ""), raw)

    def test_output_file_option(self):
        reads = [
            ("r0", "ACGTACGTACGTACGT"),
            ("r1", "ACGTACGTACGTACGT"),
            ("r2", "ACGTTCGTACGTACGT"),
        ]
        with tempfile.TemporaryDirectory() as td:
            fa = str(write_fasta(Path(td) / "reads.fa", reads))
            poa_out_path = Path(td) / "poa_out.fa"
            ref_out_path = Path(td) / "ref_out.fa"

            c_stdout, poa_stdout, e1 = run_cli("poa", "-r", "0", fa)
            c_file, poa_file_stdout, e2 = run_cli("poa", "-r", "0", "-o", str(poa_out_path), fa)
            self.assertEqual(c_stdout, 0, e1)
            self.assertEqual(c_file, 0, e2)
            self.assertEqual(e2, "")
            self.assertEqual(poa_file_stdout, "")
            self.assertTrue(poa_out_path.is_file())
            self.assertEqual(poa_out_path.read_text(encoding="utf-8"), poa_stdout)

            c_stdout, ref_stdout, e1 = run_cli("ref", "-r", "1", fa)
            c_file, ref_file_stdout, e2 = run_cli("ref", "-r", "1", "-o", str(ref_out_path), fa)
            self.assertEqual(c_stdout, 0, e1)
            self.assertEqual(c_file, 0, e2)
            self.assertEqual(e2, "")
            self.assertEqual(ref_file_stdout, "")
            self.assertTrue(ref_out_path.is_file())
            self.assertEqual(ref_out_path.read_text(encoding="utf-8"), ref_stdout)


    def test_ref_preset_scores_and_max_cells(self):
        with tempfile.TemporaryDirectory() as td:
            fa = write_fasta(
                Path(td) / "in.fa",
                [
                    ("ref", "ACGTACGTACGTACGTACGTACGT"),
                    ("alt", "ACGTACGTAAAACGTACGTACGT"),
                ],
            )
            c1, out1, e1 = run_cli("ref", "--preset", "pgrealign", "-r", "1", fa)
            self.assertEqual(c1, 0, e1)
            c2, out2, e2 = run_cli("ref", "-M", "8", "-X", "16", "-O", "16,96", "-E", "8,1", "-r", "1", fa)
            self.assertEqual(c2, 0, e2)
            self.assertEqual(out1, out2)
            c3, out3, e3 = run_cli("ref", "--preset", "asm5", "--no-fallback", "--max-cells", "100", "-r", "1", fa)
            self.assertEqual(c3, 0, e3)
            self.assertIn(">ref", out3)
            # Invalid preset / cross-command flags refused.
            c4, out4, e4 = run_cli("ref", "--preset", "bogus", fa)
            self.assertNotEqual(c4, 0)
            self.assertEqual(out4, "")
            c5, out5, e5 = run_cli("poa", "--preset", "pgrealign", fa)
            self.assertNotEqual(c5, 0)
            self.assertEqual(out5, "")


if __name__ == "__main__":
    unittest.main()
