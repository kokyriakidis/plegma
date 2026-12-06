"""The blocks of the command line (cli/) and the C API (capi/plegma_capi.mojo) that no other check ran
(experiments/validate/coverage.py at e7a04f3), each reached and its outcome checked against something independent:
the C API against the command line, a batch against the single calls, a model's stated behaviour, a trace line
against the result it describes, an error's message against what was wrong. Also the trace lines of
clustered_consensus and phased_consensus (plegma/clustered.mojo, plegma/phased.mojo), read through the C API.

Run: PLEGMA_LIBRARY=build/libplegma.so python3 python/test_cover_surfaces.py (build-cli, build-capi first). All
pass on the current code; no input here showed a defect of the surfaces (the library's are in
tests/test_clusters_bugs.mojo)."""

import ctypes
import os
import random
import re
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import plegma  # noqa: E402
from test_surfaces import (  # noqa: E402
    CLI,
    LIB,
    edit_distance,
    header_cost,
    mutated,
    random_seq,
    raw_consensus,
    raw_options,
    raw_parts,
    raw_reads,
    rebuild,
    snps,
    toy_model,
    write_fasta,
)


def run(args, **more):
    return subprocess.run([CLI, *args], capture_output=True, text=True, **more)


def records(text):
    """FASTA text as (header, sequence) pairs."""
    out, name = [], None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line[1:]
        else:
            out.append((name, line))
    return out


def reverse_complement(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def no_runs(rng, n, letters="ACG"):
    out = ""
    while len(out) < n:
        c = rng.choice(letters)
        if not out or out[-1] != c:
            out += c
    return out


def exact_model(longest=20):
    """Every base and true length n 2 to `longest` read m long: n with 0.8, one off 0.07, two off 0.02, else 1e-4."""
    import math

    lines = ["base,strand,left,right,n,m,count,probability,logProbabilityDb"]
    for base in "ACGT":
        for strand in range(2):
            for n in range(2, longest + 1):
                for m in range(longest + 6):
                    off = abs(m - n)
                    p = 0.8 if off == 0 else 0.07 if off == 1 else 0.02 if off == 2 else 1e-4
                    lines.append(f"{base},{strand},*,*,{n},{m},100,{p},{10 * math.log10(p)}")
    return "\n".join(lines) + "\n"


class Held:
    """A result handle read whole and freed: its error, parts, members and placements."""

    def __init__(self, handle, count):
        try:
            err = LIB.plegma_result_error(handle)
            self.error = err.decode() if err else None
            self.parts = raw_parts(handle)
            self.members, self.placements = [], []
            for k in range(len(self.parts)):
                at = ctypes.POINTER(ctypes.c_int32)()
                n = LIB.plegma_result_members(handle, k, ctypes.byref(at))
                self.members.append([at[i] for i in range(n)])
            for r in range(count):
                p = plegma._Placement()
                cigar = LIB.plegma_result_cigar(handle, r, ctypes.byref(p))
                if cigar is None:
                    break
                self.placements.append(
                    (p.cluster, cigar.decode(), p.cost, p.consensus_start, p.consensus_end, p.read_start, p.read_end)
                )
        finally:
            LIB.plegma_result_free(handle)

    def all(self):
        return (self.error, self.parts, self.members, self.placements)

    def whole(self):
        """A `plegma_consensus` result: its error and parts (it holds no members and no CIGARs)."""
        assert not self.placements and not any(self.members)
        return (self.error, self.parts)


def ints(values):
    return None if values is None else (ctypes.c_int32 * len(values))(*values)


def model_of(text):
    err = ctypes.create_string_buffer(256)
    handle = LIB.plegma_model_parse(text.encode(), len(text.encode()), err, 256)
    assert handle, err.value
    return handle


# ---- the command line ----------------------------------------------------------------------------------------------


class CliOptions(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        rng = random.Random(101)
        self.truth = random_seq(rng, 300)
        self.fa = os.path.join(self.dir.name, "in.fa")
        write_fasta(self.fa, [self.truth] * 4)

    def tearDown(self):
        self.dir.cleanup()

    def test_malformed_options_say_what_is_wrong(self):
        """cli/options.mojo:118, 135, 140, 165, 261 and cli/plegma_cli.mojo:127: each bad command line exits 1 with
        nothing on stdout and one `plegma: ...` line naming the option and the value."""
        one = os.path.join(self.dir.name, "one.fa")
        write_fasta(one, [self.truth])
        cases = [
            (["poa", "-t"], "-t takes a value"),
            (["poa", self.fa, "-o"], "-o takes a value"),
            (["poa", "-f", "abc", self.fa], "-f takes a number, not 'abc'"),
            (["poa", "-q", "0.2x", self.fa], "-q takes a number, not '0.2x'"),
            (["poa", "-M", "3000000000", self.fa], "-M value 3000000000: out of 32-bit integer range"),
            (["poa", "-X", "-3000000000", self.fa], "-X value -3000000000: out of 32-bit integer range"),
            (["poa", "-O", "4,99999999999", self.fa], "-O value 99999999999: out of 32-bit integer range"),
            (["poa", "-E", "99999999999,1", self.fa], "-E value 99999999999: out of 32-bit integer range"),
            (["poa", "-a", "2", self.fa], "-a 2: the consensus rules are 0 and 1"),
            (["poa", "-a", "-1", self.fa], "-a -1: the consensus rules are 0 and 1"),
            (["poa", self.fa, one], f"one input file, not '{self.fa}' and '{one}'"),
            (["ref", "-F", one, self.fa], "-F takes a FASTA of two sequences"),
            (["ref", "-F", self.fa, self.fa], "-F takes a FASTA of two sequences"),
        ]
        for args, message in cases:
            out = run(args)
            self.assertEqual(out.returncode, 1, args)
            self.assertEqual(out.stdout, "", args)
            self.assertIn(message, out.stderr, args)
            self.assertTrue(out.stderr.startswith("plegma: ") and out.stderr.count("\n") == 1, out.stderr)

    def test_no_input_file_prints_the_usage(self):
        """cli/plegma_cli.mojo:420: options but no file: the usage on stderr, exit 1, nothing on stdout."""
        for args in (["poa"], ["poa", "-t", "2"], ["ref", "-r", "1"]):
            out = run(args)
            self.assertEqual(out.returncode, 1, args)
            self.assertEqual(out.stdout, "")
            self.assertTrue(out.stderr.startswith("Usage: plegma <command>"), out.stderr[:80])
            self.assertEqual(out.stderr, run(["-h"]).stdout, "the usage -h prints")

    def test_S_pins_again_after_N(self):
        """cli/options.mojo:251: -S turns the pins back on after -N (the last wins). Seen in the `pins` trace, which
        only a pinned alignment writes, and in the output, which is the default's."""
        rng = random.Random(103)
        truth = random_seq(rng, 600)
        fa = os.path.join(self.dir.name, "noisy.fa")
        write_fasta(fa, [mutated(rng, truth, 0.03) for _ in range(6)])
        env = dict(os.environ, PLEGMA_TRACE="pins")
        default = run(["poa", fa], env=env)
        self.assertIn("plegma[pins]", default.stderr)
        self.assertNotIn("plegma[pins]", run(["poa", "-N", fa], env=env).stderr)
        self.assertNotIn("plegma[pins]", run(["poa", "-S", "-N", fa], env=env).stderr)
        again = run(["poa", "-N", "-S", fa], env=env)
        self.assertEqual((again.stdout, again.stderr), (default.stdout, default.stderr))
        self.assertEqual(run(["poa", "-S", fa], env=env).stdout, default.stdout)


class CliRuns(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.dir.cleanup()

    def path(self, name):
        return os.path.join(self.dir.name, name)

    def sets(self):
        """Four read sets of differing sizes, as files."""
        rng = random.Random(107)
        paths = []
        for k, length in enumerate((211, 457, 333, 120)):
            truth = random_seq(rng, length)
            paths.append(self.path(f"set{k}.fa"))
            write_fasta(paths[-1], [mutated(rng, truth, 0.04) for _ in range(6 + 2 * k)])
        return paths

    def test_listed_files_on_several_threads(self):
        """cli/plegma_cli.mojo:426, 434-442: `-l` with threads runs the files in workers; the output is each file's
        own output, in the list's order (blank lines and spaces around a name ignored), on stdout or in `-o`'s file."""
        paths = self.sets()
        listed = self.path("list.txt")
        with open(listed, "w") as f:
            f.write(f"{paths[0]}\n\n  {paths[1]}  \n{paths[2]}\n{paths[3]}")
        for more in ([], ["-r", "1"], ["-r", "4"], ["-d", "2"]):
            alone = "".join(run(["poa", *more, p], check=True).stdout for p in paths)
            self.assertTrue(alone)
            for t in ("1", "2", "3", "8"):
                out = run(["poa", "-l", "-t", t, *more, listed])
                self.assertEqual((out.returncode, out.stderr), (0, ""))
                self.assertEqual(out.stdout, alone, f"-t {t} {more}")
        to = self.path("out.fa")
        out = run(["poa", "-l", "-t", "3", "-o", to, listed])
        self.assertEqual((out.returncode, out.stdout), (0, ""))
        with open(to) as f:
            self.assertEqual(f.read(), "".join(run(["poa", p]).stdout for p in paths))

    def test_a_listed_file_that_fails_fails_the_run(self):
        """cli/plegma_cli.mojo:444, 449, 450: one listed file missing (or not FASTA): its worker fails, the file is
        run again on the main thread and its error ends the run, exit 1, no output, the message naming the file as
        on one thread."""
        paths = self.sets()
        bad = self.path("bad.fq")
        with open(bad, "w") as f:
            f.write("@r1\nACGT\n+\nIIII\nnot a record\n")
        for broken, message in ((self.path("missing.fa"), "missing.fa"), (bad, "FASTQ")):
            listed = self.path("list.txt")
            with open(listed, "w") as f:
                f.write("\n".join([paths[0], paths[1], broken, paths[2]]) + "\n")
            one = run(["poa", "-l", listed])
            self.assertEqual(one.returncode, 1)
            self.assertIn(message, one.stderr)
            for t in ("2", "4"):
                out = run(["poa", "-l", "-t", t, listed])
                self.assertEqual((out.returncode, out.stdout, out.stderr), (1, "", one.stderr), f"-t {t}")

    def test_a_file_without_records(self):
        """cli/plegma_cli.mojo:358: an empty file (or blank lines alone) is no reads: `-r 0` and `-r 2` write the one
        empty consensus the C API gives for no reads, the MSA and the GFA outputs nothing; exit 0."""
        self.assertEqual(raw_consensus([]), [""])
        for name, text in (("empty.fa", ""), ("blank.fa", "\n\n")):
            with open(self.path(name), "w") as f:
                f.write(text)
            for command in ("poa", "ref"):
                for r in range(5):
                    out = run([command, "-r", str(r), self.path(name)])
                    self.assertEqual((out.returncode, out.stderr), (0, ""), f"{command} -r {r} {name}")
                    want = [("Consensus_sequence", "")] if r in (0, 2) else []
                    self.assertEqual(records(out.stdout), want, f"{command} -r {r} {name}")
        # In a list: the empty file's output sits between the others'.
        paths = self.sets()[:2]
        listed = self.path("list.txt")
        with open(listed, "w") as f:
            f.write(f"{paths[0]}\n{self.path('empty.fa')}\n{paths[1]}\n")
        want = run(["poa", paths[0]]).stdout + ">Consensus_sequence\n\n" + run(["poa", paths[1]]).stdout
        for t in ("1", "3"):
            self.assertEqual(run(["poa", "-l", "-t", t, listed]).stdout, want)

    def test_header_tags_in_fastq_with_blank_lines_and_crlf(self):
        """cli/records.mojo:95, 97: a record's `anchor=` tag is read from its own header in FASTQ with blank lines
        between records, with CRLF line ends, and both; the consensus is the C API's with those anchors, and not
        what the reads give untagged."""
        rng = random.Random(109)
        truth = random_seq(rng, 400)
        reads = [mutated(rng, truth[: rng.randint(150, 400)], 0.02) for _ in range(10)]
        anchors = [plegma.LEFT if k % 3 else plegma.BOTH for k in range(10)]
        tags = ["anchor=left" if a == plegma.LEFT else "strand=0" for a in anchors]
        want = raw_consensus(reads, anchors=anchors)
        self.assertNotEqual(want, raw_consensus(reads), "the tags must matter for this to check them")

        def fastq(blank, end):
            body = "".join(f"@r{k} {tags[k]}\n{r}\n+\n{'I' * len(r)}\n{blank}" for k, r in enumerate(reads))
            return (blank + body).replace("\n", end)

        fasta = "".join(f">r{k} {tags[k]}\n{r[:70]}\n{r[70:]}\n" for k, r in enumerate(reads))
        texts = {
            "plain.fq": fastq("", "\n"),
            "blank.fq": fastq("\n", "\n"),
            "crlf.fq": fastq("", "\r\n"),
            "blank_crlf.fq": fastq("\n", "\r\n"),
            "two_lines.fa": fasta,
            "crlf.fa": fasta.replace("\n", "\r\n"),
            "blank_crlf.fa": fasta.replace(">", "\n>").replace("\n", "\r\n"),
        }
        for name, text in texts.items():
            with open(self.path(name), "w", newline="") as f:
                f.write(text)
            out = run(["poa", self.path(name)])
            self.assertEqual((out.returncode, out.stderr), (0, ""), name)
            self.assertEqual([s for _, s in records(out.stdout)], want, name)

    def test_a_header_starts_its_line(self):
        """cli/records.mojo `_headers`: a `>` after a space is sequence to the FASTA reader, and no record's header.
        Counted as one, it gave every later record the header before its own: here read b the tag `anchor=left` of a
        line inside read a, and the trace said one left read where every read spans."""
        rng = random.Random(127)
        truth = random_seq(rng, 160)
        text = f">a\n{truth[:80]}\n >fake anchor=left\n{truth[80:]}\n>b\n{truth}\n>c\n{truth}\n"
        with open(self.path("led.fa"), "w") as f:
            f.write(text)
        out = run(["poa", "-r", "1", self.path("led.fa")], env={**os.environ, "PLEGMA_TRACE": "poa"})
        self.assertEqual(out.returncode, 0, out.stderr)
        self.assertIn("3 reads: 3 spanning, 0 left, 0 right", out.stderr)

    def test_a_cluster_of_a_starting_msas_rows_alone(self):
        """cli/plegma_cli.mojo:221: `-i` with `-d 2` where the starting MSA's rows are one haplotype and the reads
        another: the first cluster holds the three rows alone (0,1,2; no read to polish against) and its consensus
        is their sequence; the second holds the six reads (3..8) and is theirs."""
        rng = random.Random(113)
        one = random_seq(rng, 200)
        two = snps(one, 20, 30)
        start = self.path("start.fa")
        with open(start, "w") as f:
            f.write("".join(f">m{k}\n{two}\n" for k in range(3)))
        fa = self.path("reads.fa")
        write_fasta(fa, [one] * 6)
        for more in ([], ["-t", "2"], ["-P", "0,0"]):
            out = run(["poa", "-i", start, "-d", "2", *more, fa])
            self.assertEqual((out.returncode, out.stderr), (0, ""))
            self.assertEqual(
                records(out.stdout),
                [("Consensus_sequence_1 0,1,2", two), ("Consensus_sequence_2 3,4,5,6,7,8", one)],
                more,
            )

    def test_a_read_turned_by_s_is_on_the_other_strand_for_the_model(self):
        """cli/plegma_cli.mojo:96: under `-s -H`, a read given reverse-complemented and tagged strand=0 is what its
        forward twin tagged strand=1 is. The toy model has strand 1 report a run one letter short: five untagged
        reads and three strand 1 reads, all showing TT, are TTT. So are the three given reverse-complemented with
        strand=0, with `-d 1` (the library's consensus) and `-d 2` (the command's own polish, which takes the
        swapped strands); the same reads tagged strand=0 and not turned are TT."""
        rng = random.Random(3)
        truth = no_runs(rng, 150) + "TTT" + no_runs(rng, 150)
        shorter = truth.replace("TTT", "TT", 1)
        model = self.path("toy.csv")
        with open(model, "w") as f:
            f.write(toy_model())

        def consensus(reads, tags, *args):
            fa = self.path("in.fa")
            write_fasta(fa, reads, tags)
            out = run(["poa", "-H", model, *args, fa], check=True)
            return [s for _, s in records(out.stdout)]

        untagged = [shorter] * 5
        forward = consensus(untagged + [shorter] * 3, ["x"] * 5 + ["strand=1"] * 3)
        self.assertEqual(forward, [truth])
        self.assertEqual(consensus(untagged + [shorter] * 3, ["x"] * 5 + ["strand=0"] * 3), [shorter])
        turned = untagged + [reverse_complement(shorter)] * 3
        for more in ([], ["-d", "2"], ["-d", "2", "-t", "2"]):
            self.assertEqual(consensus(turned, ["x"] * 5 + ["strand=0"] * 3, "-s", *more), [truth], more)
            self.assertEqual(consensus(turned, ["x"] * 5 + ["strand=1"] * 3, "-s", *more), [shorter], more)


# ---- the C API -----------------------------------------------------------------------------------------------------


class CApiArguments(unittest.TestCase):
    def test_null_and_missing_arguments(self):
        """capi/plegma_capi.mojo:83, 205, 265, 285: null pointers are refused without a crash: the options of a null
        struct are not written, a model without a path or without text is null with a message that says so, and
        with no buffer (or one of no size) for the message nothing is written."""
        LIB.plegma_options_init(None)
        LIB.plegma_options_init_sized(None, 72)
        err = ctypes.create_string_buffer(b"\xab" * 64, 64)
        self.assertIsNone(LIB.plegma_model_load(None, err, 64))
        self.assertEqual(err.value, b"plegma_model_load: no path")
        err = ctypes.create_string_buffer(b"\xab" * 64, 64)
        self.assertIsNone(LIB.plegma_model_parse(None, 5, err, 64))
        self.assertEqual(err.value, b"plegma_model_parse: no text")
        # No buffer, or no room in it: nothing written, still null.
        self.assertIsNone(LIB.plegma_model_load(None, None, 64))
        self.assertIsNone(LIB.plegma_model_load(b"/nonexistent/model.csv", None, 0))
        self.assertIsNone(LIB.plegma_model_parse(None, 5, None, 0))
        self.assertIsNone(LIB.plegma_model_parse(b"not a model", 11, None, 64))
        err = ctypes.create_string_buffer(b"\xab" * 64, 64)
        self.assertIsNone(LIB.plegma_model_load(None, err, 0))
        self.assertEqual(err.raw, b"\xab" * 64, "a buffer of size 0 was written")
        # A buffer too small holds the message's start, NUL-ended, and nothing past its size.
        err = ctypes.create_string_buffer(b"\xab" * 64, 64)
        self.assertIsNone(LIB.plegma_model_load(None, err, 8))
        self.assertEqual(err.raw, b"plegma_\x00" + b"\xab" * 56)
        err = ctypes.create_string_buffer(b"\xab" * 64, 64)
        self.assertIsNone(LIB.plegma_model_load(None, err, 1))
        self.assertEqual(err.raw, b"\x00" + b"\xab" * 63)
        # No text at length 0 is an empty model's text: refused for what it is, not for the pointer.
        err = ctypes.create_string_buffer(256)
        self.assertIsNone(LIB.plegma_model_parse(None, 0, err, 256))
        self.assertNotIn(b"no text", err.value)
        self.assertTrue(err.value)

    def test_a_read_without_letters_and_missing_haplotypes(self):
        """capi/plegma_capi.mojo:351, 523: a read of a length past 0 with a null pointer, and a phased call without
        haplotypes, are errors that name the read (or the argument), from every entry point; the result holds no
        part, member or CIGAR. A null read of length 0 is an empty read."""
        seqs = (ctypes.c_char_p * 3)(b"ACGTACGT", None, b"ACGTACGT")
        lengths = (ctypes.c_size_t * 3)(8, 5, 8)
        haps = ints([0, 1, 0])
        scratch = LIB.plegma_scratch_create()
        calls = [
            lambda: LIB.plegma_consensus(3, seqs, lengths, None, None, None, None),
            lambda: LIB.plegma_consensus_with_scratch(scratch, 3, seqs, lengths, None, None, None, None),
            lambda: LIB.plegma_clustered_consensus(3, seqs, lengths, None, None, None, None, 2, 0.25),
            lambda: LIB.plegma_clustered_consensus_with_scratch(
                scratch, 3, seqs, lengths, None, None, None, None, 2, 0.25
            ),
            lambda: LIB.plegma_phased_consensus(3, seqs, lengths, None, None, haps, None, None),
            lambda: LIB.plegma_phased_consensus_with_scratch(scratch, 3, seqs, lengths, None, None, haps, None, None),
        ]
        for call in calls:
            got = Held(call(), 3)
            self.assertEqual(got.error, "read 1: no letters for length 5")
            self.assertEqual((got.parts, got.members, got.placements), ([], [], []))
        lengths[1] = 0
        self.assertEqual(Held(calls[0](), 3).whole(), (None, ["ACGTACGT"]))
        seqs[1] = b"ACGTACGT"
        lengths[1] = 8
        for handle in (
            LIB.plegma_phased_consensus(3, seqs, lengths, None, None, None, None, None),
            LIB.plegma_phased_consensus_with_scratch(scratch, 3, seqs, lengths, None, None, None, None, None),
        ):
            got = Held(handle, 3)
            self.assertEqual(got.error, "haplotypes must be given for count > 0")
            self.assertEqual((got.parts, got.members, got.placements), ([], [], []))
        # No reads need no haplotypes: the two haplotypes, empty.
        got = Held(LIB.plegma_phased_consensus(0, None, None, None, None, None, None, None), 0)
        self.assertEqual(got.all(), (None, ["", ""], [[], []], []))
        LIB.plegma_scratch_free(scratch)

    def test_a_result_asked_past_its_parts(self):
        """capi/plegma_capi.mojo:823, 824: a part past the result's (or of a null result) is null and its length 0,
        the caller's length overwritten; without a length pointer nothing is written."""
        seqs, lengths, keep = raw_reads(["ACGTACGTAC"] * 3)
        handle = LIB.plegma_consensus(3, seqs, lengths, None, None, None, None)
        self.assertEqual(LIB.plegma_result_parts(handle), 1)
        for result, part in ((handle, 1), (handle, 7), (handle, 2**63), (handle, 2**64 - 1), (None, 0)):
            n = ctypes.c_size_t(77)
            self.assertFalse(LIB.plegma_result_sequence(result, part, ctypes.byref(n)), part)
            self.assertEqual(n.value, 0, part)
            self.assertFalse(LIB.plegma_result_sequence(result, part, None), part)
        n = ctypes.c_size_t(77)
        self.assertEqual(ctypes.string_at(LIB.plegma_result_sequence(handle, 0, ctypes.byref(n)), n.value), b"ACGTACGTAC")
        self.assertEqual(ctypes.string_at(LIB.plegma_result_sequence(handle, 0, None), 10), b"ACGTACGTAC")
        self.assertEqual(LIB.plegma_result_parts(None), 0)
        self.assertIsNone(LIB.plegma_result_error(None))
        self.assertIsNone(LIB.plegma_result_cigar(handle, 0, None), "a consensus result holds no CIGAR")
        at = ctypes.POINTER(ctypes.c_int32)()
        self.assertEqual(LIB.plegma_result_members(handle, 0, ctypes.byref(at)), 0)
        LIB.plegma_result_free(handle)
        LIB.plegma_result_free(None)


class CApiModelAndScratch(unittest.TestCase):
    """capi/plegma_capi.mojo:407, 531, 718, 734: the clustered and phased calls given a scratch and a model, and
    their batch calls given a model. The toy model has strand 1 report a run one letter short, so reads on strand 1
    showing TT are TTT with it and TT without: each call must have taken the model, and the scratch must change
    nothing."""

    def setUp(self):
        rng = random.Random(127)
        left, right = no_runs(rng, 150), no_runs(rng, 150)
        one = left + "TTT" + right
        two = one
        for at in (40, 100, 250):  # three letters apart, each a lone T among A, C and G: no run made
            two = two[:at] + "T" + two[at + 1 :]
        self.truths = [one, two]
        self.shown = [t.replace("TTT", "TT", 1) for t in self.truths]
        self.reads = [self.shown[k % 2] for k in range(12)]
        self.strands = ints([1] * 12)
        self.haps = [k % 2 if k < 8 else -1 for k in range(12)]
        self.model = model_of(toy_model())
        self.scratch = LIB.plegma_scratch_create()

    def tearDown(self):
        LIB.plegma_model_free(self.model)
        LIB.plegma_scratch_free(self.scratch)

    def check(self, got, truths, what):
        """The two haplotypes, each read with its own, each CIGAR spelling it at its cost."""
        self.assertIsNone(got.error, what)
        self.assertEqual(sorted(got.parts), sorted(truths), what)
        self.assertEqual(sorted(r for m in got.members for r in m), list(range(12)), what)
        for r, (cluster, cigar, cost, c0, c1, r0, r1) in enumerate(got.placements):
            self.assertIn(r, got.members[cluster], what)
            self.assertEqual(got.parts[cluster], truths[r % 2], f"{what}: read {r}")
            self.assertEqual(rebuild(cigar, got.parts[cluster], self.reads[r], c0, r0), (c1, r1), what)
            self.assertEqual((c0, c1, r0, r1), (0, len(got.parts[cluster]), 0, len(self.reads[r])), what)
            self.assertEqual(cost, header_cost(cigar), what)
        self.assertEqual(len(got.placements), 12, what)

    def test_single_calls(self):
        seqs, lengths, keep = raw_reads(self.reads)
        haps = ints(self.haps)
        base = (12, seqs, lengths, None, self.strands)
        clustered = {
            "no model": Held(LIB.plegma_clustered_consensus(*base, None, None, 2, 0.25), 12),
            "model": Held(LIB.plegma_clustered_consensus(*base, self.model, None, 2, 0.25), 12),
            "scratch": Held(
                LIB.plegma_clustered_consensus_with_scratch(self.scratch, *base, None, None, 2, 0.25), 12
            ),
            "scratch, model": Held(
                LIB.plegma_clustered_consensus_with_scratch(self.scratch, *base, self.model, None, 2, 0.25), 12
            ),
            "scratch, model, again": Held(
                LIB.plegma_clustered_consensus_with_scratch(self.scratch, *base, self.model, None, 2, 0.25), 12
            ),
        }
        phased = {
            "no model": Held(LIB.plegma_phased_consensus(*base, haps, None, None), 12),
            "model": Held(LIB.plegma_phased_consensus(*base, haps, self.model, None), 12),
            "scratch": Held(LIB.plegma_phased_consensus_with_scratch(self.scratch, *base, haps, None, None), 12),
            "scratch, model": Held(
                LIB.plegma_phased_consensus_with_scratch(self.scratch, *base, haps, self.model, None), 12
            ),
            "scratch, model, again": Held(
                LIB.plegma_phased_consensus_with_scratch(self.scratch, *base, haps, self.model, None), 12
            ),
        }
        for kind, got in (("clustered", clustered), ("phased", phased)):
            for what, held in got.items():
                self.check(held, self.truths if "model" in what and what != "no model" else self.shown, f"{kind}, {what}")
            self.assertEqual(got["scratch"].all(), got["no model"].all(), kind)
            self.assertEqual(got["scratch, model"].all(), got["model"].all(), kind)
            self.assertEqual(got["scratch, model, again"].all(), got["model"].all(), kind)
        self.assertEqual(phased["model"].parts, self.truths, "haplotype 0's reads are the first haplotype's")
        for r in range(8):
            self.assertEqual(phased["scratch, model"].placements[r][0], self.haps[r])

    def test_batch_calls(self):
        """Three loci (the reads, their first eight, and none) through the batch calls with the model, on 1 and 3
        threads: each locus is the single call's."""
        sets = [self.reads, self.reads[:8], []]
        loci, kept = (plegma._Locus * 3)(), []
        for i, reads in enumerate(sets):
            seqs, lengths, keep = raw_reads(reads)
            haps = ints(self.haps[: len(reads)])
            strands = ints([1] * len(reads))
            kept.append((seqs, lengths, keep, haps, strands))
            loci[i] = plegma._Locus(len(reads), seqs, lengths, None, strands, haps)
        for threads in (1, 3):
            options = raw_options(threads=threads)
            for model in (None, self.model):
                results = (ctypes.c_void_p * 3)()
                LIB.plegma_clustered_consensus_batch(3, loci, model, ctypes.byref(options), 2, 0.25, results)
                clustered = [Held(results[i], len(sets[i])) for i in range(3)]
                results = (ctypes.c_void_p * 3)()
                LIB.plegma_phased_consensus_batch(3, loci, model, ctypes.byref(options), results)
                phased = [Held(results[i], len(sets[i])) for i in range(3)]
                results = (ctypes.c_void_p * 3)()
                LIB.plegma_consensus_batch(3, loci, model, ctypes.byref(options), results)
                whole = [Held(results[i], 0) for i in range(3)]
                for i, reads in enumerate(sets):
                    seqs, lengths, keep, haps, strands = kept[i]
                    base = (len(reads), seqs, lengths, None, strands)
                    what = f"locus {i}, {threads} threads, model {bool(model)}"
                    one = Held(LIB.plegma_clustered_consensus(*base, model, None, 2, 0.25), len(reads))
                    self.assertEqual(clustered[i].all(), one.all(), what)
                    one = Held(LIB.plegma_phased_consensus(*base, haps, model, None), len(reads))
                    self.assertEqual(phased[i].all(), one.all(), what)
                    one = Held(LIB.plegma_consensus(*base, model, None), 0)
                    self.assertEqual(whole[i].whole(), one.whole(), what)
                    self.assertEqual(len(one.parts), 1)
                # Against the haplotypes: TTT with the model, the reads' TT without.
                want = self.truths if model else self.shown
                self.assertEqual(sorted(clustered[0].parts), sorted(want))
                self.assertEqual(phased[0].parts, want)
                self.assertEqual(phased[1].parts, want)
                self.assertEqual(clustered[2].all(), (None, [""], [[]], []))
                self.assertEqual(phased[2].all(), (None, ["", ""], [[], []], []))
                self.assertEqual(whole[2].whole(), (None, [""]))
                self.assertEqual("TTT" in whole[0].parts[0], bool(model), "the one consensus: its run with the model")


class CApiBatchLoci(unittest.TestCase):
    def test_empty_and_broken_loci_among_others(self):
        """capi/plegma_capi.mojo:624: loci with no reads, a count past any read set and no lengths sit among good
        ones (their size, which orders the work, counts as 0); each good locus is the single call's, each broken
        one its own error, on 1 and 4 threads."""
        rng = random.Random(131)
        sets = []
        for length in (150, 400, 260):
            one = random_seq(rng, length)
            two = snps(one, 20, 37)
            sets.append([mutated(rng, (one, two)[k % 2], 0.01) for k in range(10)])
        kept = [raw_reads(reads) for reads in sets]
        loci = (plegma._Locus * 7)()
        loci[0] = plegma._Locus(10, kept[0][0], kept[0][1], None, None, None)
        loci[1] = plegma._Locus(0, None, None, None, None, None)
        loci[2] = plegma._Locus(10, kept[1][0], kept[1][1], None, None, None)
        loci[3] = plegma._Locus(10, kept[1][0], None, None, None, None)  # no lengths
        loci[4] = plegma._Locus(2**64 - 1, kept[1][0], kept[1][1], None, None, None)  # a size_t of -1
        loci[5] = plegma._Locus(10, kept[2][0], kept[2][1], None, None, None)
        loci[6] = plegma._Locus(10, None, kept[2][1], None, None, None)  # no sequences
        good = {0: 0, 2: 1, 5: 2}
        broken = {
            3: "sequences and lengths must be given for count > 0",
            4: "count -1: must be 0 or more",
            6: "sequences and lengths must be given for count > 0",
        }
        for threads in (1, 4):
            options = raw_options(threads=threads)
            results = (ctypes.c_void_p * 7)()
            LIB.plegma_consensus_batch(7, loci, None, ctypes.byref(options), results)
            whole = [Held(results[i], 0) for i in range(7)]
            results = (ctypes.c_void_p * 7)()
            LIB.plegma_clustered_consensus_batch(7, loci, None, ctypes.byref(options), 2, 0.25, results)
            clustered = [Held(results[i], 10) for i in range(7)]
            for i, k in good.items():
                seqs, lengths, keep = kept[k]
                self.assertEqual(whole[i].whole(), (None, raw_consensus(sets[k])), f"locus {i}")
                one = Held(LIB.plegma_clustered_consensus(10, seqs, lengths, None, None, None, None, 2, 0.25), 10)
                self.assertEqual(clustered[i].all(), one.all(), f"locus {i}")
                self.assertEqual(len(one.parts), 2)
            self.assertEqual(whole[1].whole(), (None, [""]))
            self.assertEqual(clustered[1].all(), (None, [""], [[]], []))
            for i, message in broken.items():
                for got in (whole[i], clustered[i]):
                    self.assertIn(message, got.error, f"locus {i}")
                    self.assertEqual((got.parts, got.members, got.placements), ([], [], []), f"locus {i}")


# ---- the traces of clustered_consensus and phased_consensus ---------------------------------------------------------


TRACED = r"""
import sys
sys.path.insert(0, sys.argv[1])
import plegma
exec(sys.stdin.read())
"""


def traced(code, topics):
    """`code` (it prints a repr) run in a new interpreter with PLEGMA_TRACE on: (its value, the trace lines)."""
    env = dict(os.environ, PLEGMA_TRACE=topics)
    out = subprocess.run(
        [sys.executable, "-c", TRACED, HERE], input=code, capture_output=True, text=True, env=env, check=True
    )
    return eval(out.stdout), [line for line in out.stderr.splitlines() if line.startswith("plegma[")]


class Traces(unittest.TestCase):
    def test_the_clustered_trace_says_what_the_result_holds(self):
        """plegma/clustered.mojo:223, 316, 568, 570, 698, 700: with PLEGMA_TRACE=clustered the result is the untraced
        one, and the lines state it: the reads and builders, the first split's sizes, each moving round's sizes (a
        partition of the builders) and floor (0.25 of 14 reads: 4), the pair kept apart, and the clusters' sizes and
        consensus lengths as the result has them."""
        rng = random.Random(137)
        one = random_seq(rng, 300)
        two = snps(one, 25, 50)[:-3]
        reads = [(one, two)[k % 2] for k in range(14)]
        code = (
            f"got = plegma.clustered_consensus({reads!r}, max_clusters=2, min_freq=0.25, pinned=0)\n"
            "print(repr((got.consensus, got.members, [repr(p) for p in got.placements])))\n"
        )
        (consensus, members, placements), lines = traced(code, "clustered")
        plain = plegma.clustered_consensus(reads, max_clusters=2, min_freq=0.25, pinned=0)
        self.assertEqual((consensus, members, placements), (plain.consensus, plain.members, [repr(p) for p in plain.placements]))
        self.assertEqual(sorted(consensus), sorted([one, two]))
        self.assertEqual(lines[0], "plegma[clustered] 14 reads, 14 build; first split: [7, 7]")
        self.assertEqual(lines[1], "plegma[clustered] refinement 0: 0 reads moved, [7, 7] (floor 4)")
        self.assertEqual(lines[2], "plegma[clustered] clusters 0 and 1 apart")
        sizes = ", ".join(str(len(m)) for m in members)
        lengths = ", ".join(str(len(c)) for c in consensus)
        self.assertEqual(lines[3], f"plegma[clustered] 2 clusters of [{sizes}] reads, {lengths} letters")
        self.assertEqual(len(lines), 4)
        self.assertEqual(sorted(len(c) for c in consensus), [297, 300])
        # Other topics on, this one off: no line.
        _, quiet = traced(code, "poa,phased,polish")
        self.assertEqual([line for line in quiet if "[clustered]" in line], [])

    def test_the_clustered_trace_with_a_model_counts_the_runs_apart(self):
        """plegma/clustered.mojo:501: two haplotypes letters apart and with two runs of other lengths (A5 against A7,
        C4 against C6), a model given: the trace counts 2 runs apart and says the clusters stay apart, and they do,
        each consensus its haplotype."""
        rng = random.Random(139)
        parts = [no_runs(rng, 80, "CGT")[:-1] + "G", "T" + no_runs(rng, 80, "AGT")[1:-1] + "G", "T" + no_runs(rng, 80, "ACG")]
        one = parts[0] + "A" * 5 + parts[1] + "C" * 4 + parts[2]
        other = parts[2][:30] + ("G" if parts[2][30] == "A" else "A") + parts[2][31:]
        two = parts[0] + "A" * 7 + parts[1] + "C" * 6 + other
        reads = [(one, two)[k % 2] for k in range(12)]
        code = (
            f"model = plegma.Model.parse({exact_model()!r})\n"
            f"got = plegma.clustered_consensus({reads!r}, model=model, max_clusters=2, min_freq=0.25, pinned=0)\n"
            "print(repr((got.consensus, got.members)))\n"
        )
        (consensus, members), lines = traced(code, "clustered")
        self.assertEqual(sorted(consensus), sorted([one, two]))
        for k, m in enumerate(members):
            self.assertEqual(m, [r for r in range(12) if reads[r] == consensus[k]])
        pair = [line for line in lines if line.startswith("plegma[clustered] clusters 0 and 1")]
        self.assertEqual(pair, ["plegma[clustered] clusters 0 and 1: 2 runs apart, two lengths at one; apart"])
        self.assertEqual(lines[-1], f"plegma[clustered] 2 clusters of [6, 6] reads, {len(consensus[0])}, {len(consensus[1])} letters")

    def test_the_phased_trace_counts_where_the_unlabelled_reads_went(self):
        """plegma/phased.mojo:455, 457: four reads labelled each haplotype; of seven unlabelled, three are the first
        haplotype's, two the second's, one covers no place where they differ (both) and one has the first's letter at
        one place and the second's at another (neither). The trace says so, and the placements agree."""
        rng = random.Random(149)
        one = random_seq(rng, 340)
        two = snps(one, 150, 100)  # apart at 150 and 250
        mixed = two[:200] + one[200:]
        reads = [one, two] * 4 + [one] * 3 + [two] * 2 + [one[:100], mixed]
        haps = [0, 1] * 4 + [-1] * 7
        anchors = ["both"] * 13 + ["left", "both"]
        code = (
            f"got = plegma.phased_consensus({reads!r}, {haps!r}, anchors={anchors!r}, pinned=0)\n"
            "print(repr((got.consensus, got.members, [p.cluster for p in got.placements])))\n"
        )
        (consensus, members, clusters), lines = traced(code, "phased")
        self.assertEqual(consensus, [one, two])
        self.assertEqual(clusters[:13], [0, 1] * 4 + [0] * 3 + [1] * 2)
        self.assertEqual(
            lines,
            [
                "plegma[phased] 4 and 4 labelled reads build; of 7 unlabelled: 3 to haplotype 0, 2 to 1, 1 to both,"
                " 1 to neither"
            ],
        )
        plain = plegma.phased_consensus(reads, haps, anchors=anchors, pinned=0)
        self.assertEqual((consensus, members), (plain.consensus, plain.members))

    def test_handle_of_rejects_non_handle_with_type_error_and_empty_cigar_keeps_cluster(self):
        with self.assertRaises(TypeError):
            plegma.consensus(["ACGT"], model=123)
        with self.assertRaises(TypeError):
            plegma.consensus(["ACGT"], scratch="not-a-scratch")
        got = plegma.clustered_consensus(["", ""], max_clusters=2, min_freq=0.25, pinned=0)
        self.assertEqual(len(got.consensus), 1)
        self.assertEqual(got.placements[0].cigar, "")
        self.assertEqual(got.placements[0].cluster, 0)


if __name__ == "__main__":
    unittest.main()
