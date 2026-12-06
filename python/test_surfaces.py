"""The surfaces against each other and against first-principles oracles: `plegma poa` (the CLI), the C API (raw ctypes)
and python/plegma.py. Run: PLEGMA_LIBRARY=build/libplegma.so python3 python/test_surfaces.py (build-cli, build-capi
first). Regression tests for the bugs the stage review found are here too (OptionsInit, FloatOptions)."""

import ctypes
import math
import os
import random
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import plegma  # noqa: E402

CLI = os.path.join(ROOT, "build", "plegma")
LIB = plegma._lib


# ---- oracles -------------------------------------------------------------------------------------------------------


def random_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutated(rng, s, rate):
    out = []
    for c in s:
        r = rng.random()
        if r < rate / 3:
            out.append(rng.choice("ACGT"))
        elif r < 2 * rate / 3:
            continue
        elif r < rate:
            out.append(c + rng.choice("ACGT"))
        else:
            out.append(c)
    return "".join(out)


def snps(s, first, every):
    """`s` with every `every`-th letter from `first` changed to the next of ACGT: another haplotype."""
    out = list(s)
    for i in range(first, len(out), every):
        out[i] = "ACGT"[("ACGT".index(out[i]) + 1) % 4]
    return "".join(out)


def edit_distance(a, b):
    row = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        diagonal, row[0] = row[0], i
        for j in range(1, len(b) + 1):
            up = row[j]
            row[j] = min(row[j] + 1, row[j - 1] + 1, diagonal + (a[i - 1] != b[j - 1]))
            diagonal = up
    return row[len(b)]


def cigar_ops(cigar):
    ops, n = [], 0
    for ch in cigar:
        if ch.isdigit():
            n = n * 10 + int(ch)
        else:
            ops.append((n, ch))
            n = 0
    return ops


def rebuild(cigar, consensus, read, c0, r0):
    """The consensus and read letters the CIGAR spells from `c0` and `r0`, each `=` equal and each `X` different, or
    None when the CIGAR does not spell them."""
    i, j = c0, r0
    for n, op in cigar_ops(cigar):
        for _ in range(n):
            if op in "=X":
                if i >= len(consensus) or j >= len(read) or (consensus[i] == read[j]) != (op == "="):
                    return None
                i += 1
                j += 1
            elif op == "I":
                j += 1
            elif op == "D":
                i += 1
            else:
                return None
    return i, j


def header_cost(cigar, match=2, mismatch=4, o1=4, e1=2, o2=24, e2=1):
    """A placement's cost as capi/plegma.h states it: twice the scores, a mismatch 2 (mismatch + match), a gap of g
    letters min over the pieces of 2 open + g (2 extend + match) (gap_open2 0: affine)."""
    cost = 0
    for n, op in cigar_ops(cigar):
        if op == "X":
            cost += n * 2 * (mismatch + match)
        elif op in "ID":
            first = 2 * o1 + n * (2 * e1 + match)
            cost += min(first, 2 * o2 + n * (2 * e2 + match)) if o1 > 0 and o2 > 0 else first
    return cost


def write_fasta(path, reads, tags=None):
    with open(path, "w") as f:
        for k, r in enumerate(reads):
            f.write(f">r{k}{(' ' + tags[k]) if tags else ''}\n{r}\n")


def cli(args, reads, tags=None):
    """`plegma poa ARGS` on the reads: its FASTA records as (header, sequence)."""
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "in.fa")
        write_fasta(fa, reads, tags)
        out = subprocess.run([CLI, "poa", *args, fa], capture_output=True, text=True, check=True).stdout
    records, name = [], None
    for line in out.splitlines():
        if line.startswith(">"):
            name = line[1:]
        else:
            records.append((name, line))
    return records


def raw_options(**fields):
    o = plegma._Options()
    LIB.plegma_options_init(ctypes.byref(o))
    for k, v in fields.items():
        setattr(o, k, v)
    return o


def raw_reads(reads):
    letters = [r.encode() for r in reads]
    seqs = (ctypes.c_char_p * len(letters))(*letters)
    lengths = (ctypes.c_size_t * len(letters))(*[len(s) for s in letters])
    return seqs, lengths, letters


def raw_parts(result):
    parts = []
    for p in range(LIB.plegma_result_parts(result)):
        n = ctypes.c_size_t(0)
        data = LIB.plegma_result_sequence(result, p, ctypes.byref(n))
        parts.append(ctypes.string_at(data, n.value).decode() if n.value else "")
    return parts


def raw_consensus(reads, options=None, anchors=None):
    seqs, lengths, keep = raw_reads(reads)
    a = None if anchors is None else (ctypes.c_int32 * len(reads))(*anchors)
    r = LIB.plegma_consensus(len(reads), seqs, lengths, a, None, None, None if options is None else ctypes.byref(options))
    try:
        err = LIB.plegma_result_error(r)
        assert not err, err
        return raw_parts(r)
    finally:
        LIB.plegma_result_free(r)


def raw_clustered(reads, max_clusters, min_freq, options=None):
    seqs, lengths, keep = raw_reads(reads)
    opt = None if options is None else ctypes.byref(options)
    r = LIB.plegma_clustered_consensus(len(reads), seqs, lengths, None, None, None, opt, max_clusters, min_freq)
    try:
        return plegma.Clustered(r, len(reads))
    finally:
        LIB.plegma_result_free(r)


def raw_phased(reads, haps, options=None):
    seqs, lengths, keep = raw_reads(reads)
    h = (ctypes.c_int32 * len(reads))(*haps)
    opt = None if options is None else ctypes.byref(options)
    r = LIB.plegma_phased_consensus(len(reads), seqs, lengths, None, None, h, None, opt)
    try:
        return plegma.Clustered(r, len(reads))
    finally:
        LIB.plegma_result_free(r)


def toy_model():
    """capi/test_capi.cpp's toy model (shasta2's): true lengths 2 and 3; strand 0 reads a run right 90% of the time,
    strand 1 one letter short."""
    lines = ["base,strand,left,right,n,m,count,probability,logProbabilityDb"]
    for base in "ACGT":
        for strand in range(2):
            for n in (2, 3):
                peak = n if strand == 0 else n - 1
                for m in range(5):
                    p = 0.9 if m == peak else 0.025
                    lines.append(f"{base},{strand},*,*,{n},{m},{100 if m == peak else 0},{p},{10 * math.log10(p)}")
    return "\n".join(lines) + "\n"


# ---- tests ---------------------------------------------------------------------------------------------------------


class ClusteredInvariants(unittest.TestCase):
    """Clustered and phased results from the C API, against the reads' known haplotypes."""

    def check_result(self, got, reads, truths, truth_of, opts=None, max_edits=2):
        n = len(reads)
        seen = sorted(r for m in got.members for r in m)
        self.assertEqual(seen, list(range(n)), "members cover every read exactly once")
        for k, m in enumerate(got.members):
            self.assertEqual(m, sorted(m))
            for r in m:
                self.assertEqual(got.placements[r].cluster, k)
        for k, cons in enumerate(got.consensus):
            best = min(edit_distance(cons, t) for t in truths)
            self.assertLessEqual(best, max_edits, f"cluster {k} is {best} edits from every haplotype")
        for r, p in enumerate(got.placements):
            cons = got.consensus[p.cluster]
            ends = rebuild(p.cigar, cons, reads[r], p.consensus_start, p.read_start)
            self.assertIsNotNone(ends, f"read {r}'s CIGAR does not spell it against its consensus")
            self.assertEqual(ends, (p.consensus_end, p.read_end))
            self.assertEqual((p.consensus_start, p.consensus_end, p.read_start, p.read_end), (0, len(cons), 0, len(reads[r])))
            self.assertEqual(p.cost, header_cost(p.cigar, **(opts or {})), f"read {r}: cost against its CIGAR")
            # Each read in the cluster of its own haplotype's consensus.
            mine = edit_distance(cons, truths[truth_of[r]])
            self.assertLessEqual(mine, max_edits, f"read {r} placed in the cluster of another haplotype")

    def test_two_haplotypes(self):
        rng = random.Random(11)
        one = random_seq(rng, 500)
        two = snps(one, 25, 50)
        truths = [one, two]
        truth_of = [k % 2 for k in range(20)]
        reads = [mutated(rng, truths[t], 0.02) for t in truth_of]
        got = raw_clustered(reads, 2, 0.25)
        self.assertEqual(len(got.consensus), 2)
        self.check_result(got, reads, truths, truth_of)
        self.assertEqual(sorted(got.consensus), sorted(truths))

    def test_three_haplotypes_max_clusters_3(self):
        rng = random.Random(5)
        base = random_seq(rng, 600)
        truths = [snps(base, 10, 23), snps(base, 17, 29), base]
        truth_of = [k % 3 for k in range(24)]
        reads = [mutated(rng, truths[t], 0.01) for t in truth_of]
        got = raw_clustered(reads, 3, 0.2)
        self.assertEqual(len(got.consensus), 3)
        self.check_result(got, reads, truths, truth_of, max_edits=1)
        # With max_clusters 2, at most two.
        self.assertLessEqual(len(raw_clustered(reads, 2, 0.2).consensus), 2)

    def test_phased(self):
        rng = random.Random(13)
        one = random_seq(rng, 500)
        two = snps(one, 40, 70)
        truths = [one, two]
        truth_of = [k % 2 for k in range(16)]
        reads = [mutated(rng, truths[t], 0.02) for t in truth_of]
        haps = [t if k < 12 else -1 for k, t in enumerate(truth_of)]
        got = raw_phased(reads, haps)
        self.assertEqual(len(got.consensus), 2)
        self.assertEqual(got.consensus, truths, "each haplotype's consensus is its truth")
        self.check_result(got, reads, truths, truth_of)
        for r in range(12):
            self.assertEqual(got.placements[r].cluster, haps[r], "a labelled read stays on its haplotype")

    def test_affine_and_linear_costs(self):
        rng = random.Random(17)
        one = random_seq(rng, 300)
        two = snps(one, 20, 40)
        truths = [one, two]
        truth_of = [k % 2 for k in range(12)]
        reads = [mutated(rng, truths[t], 0.02) for t in truth_of]
        for o1, o2 in ((4, 0), (0, 24)):
            opts = raw_options(gap_open1=o1, gap_open2=o2)
            got = raw_clustered(reads, 2, 0.25, opts)
            self.check_result(got, reads, truths, truth_of, opts=dict(o1=o1, o2=o2))
        # Every scoring field marshalled to its own place: the placement costs follow each one.
        fields = dict(match=3, mismatch=5, gap_open1=6, gap_extend1=3, gap_open2=30, gap_extend2=1)
        want = dict(match=3, mismatch=5, o1=6, e1=3, o2=30, e2=1)
        self.check_result(raw_clustered(reads, 2, 0.25, raw_options(**fields)), reads, truths, truth_of, opts=want)
        self.check_result(plegma.clustered_consensus(reads, **fields), reads, truths, truth_of, opts=want)


class SurfacesAgree(unittest.TestCase):
    """The same reads through the CLI, the raw C API and plegma.py."""

    def reads(self, seed, length, n=12, rate=0.05):
        rng = random.Random(seed)
        truth = random_seq(rng, length)
        return [mutated(rng, truth, rate) for _ in range(n)]

    def test_consensus_cli_capi_python(self):
        # Four read sets, lengths not multiples of 50 (repro b: there the band's Float32 band_f narrows the band).
        for seed, length in ((1, 437), (2, 613), (3, 271), (4, 1333)):
            reads = self.reads(seed, length)
            on_cli = [s for _, s in cli(["-r", "0"], reads)]
            self.assertEqual(raw_consensus(reads, raw_options()), on_cli, f"seed {seed}")
            self.assertEqual(raw_consensus(reads), on_cli, f"seed {seed}: options NULL")
            self.assertEqual(plegma.consensus(reads), on_cli, f"seed {seed}: plegma.py")

    def test_options_marshalled(self):
        """-M, -X, -O, -E, -b, -B, -N, -P against the same plegma_options fields, polishing off (-P 0,0) but in the
        -P cases: four reads at 15% errors, where most of these options move the consensus."""
        rng = random.Random(4)
        truth = random_seq(rng, 357)
        reads = [mutated(rng, truth, 0.15) for _ in range(4)]
        off = dict(polish_rounds=0, likely_rounds=0)
        cases = [
            (["-P", "0,0", "-M", "3", "-X", "5"], dict(off, match=3, mismatch=5)),
            (["-P", "0,0", "-O", "6,30", "-E", "3,1"], dict(off, gap_open1=6, gap_open2=30, gap_extend1=3, gap_extend2=1)),
            (["-P", "0,0", "-O", "4,0"], dict(off, gap_open2=0)),
            (["-P", "0,0", "-B", "20", "-b", "5"], dict(off, band_max=20, band_b=5)),
            (["-P", "0,0", "-B", "-1"], dict(off, band_max=-1)),
            (["-P", "0,0", "-N"], dict(off, pinned=0)),
            (["-P", "3,1"], dict(polish_rounds=3, likely_rounds=1)),
            ([], {}),
        ]
        base = [s for _, s in cli(["-r", "0", "-P", "0,0"], reads)]
        self.assertEqual(raw_consensus(reads, raw_options(**off)), base)
        moved = []
        for args, fields in cases:
            on_cli = [s for _, s in cli(["-r", "0", *args], reads)]
            self.assertEqual(raw_consensus(reads, raw_options(**fields)), on_cli, " ".join(args))
            self.assertEqual(plegma.consensus(reads, **fields), on_cli, " ".join(args))
            if on_cli != base:
                moved.append(" ".join(args))
        # Only a case whose consensus moves off -P 0,0's tells its fields' marshalling apart; -O 4,0, -B -1 and -N
        # here only show they break nothing (the scoring fields are also told apart by the placement costs,
        # ClusteredInvariants.test_affine_and_linear_costs).
        self.assertEqual(
            moved, ["-P 0,0 -M 3 -X 5", "-P 0,0 -O 6,30 -E 3,1", "-P 0,0 -B 20 -b 5", "-P 3,1", ""]
        )

    def test_min_cover_one_sided(self):
        """-c against min_cover: reads anchored at the left end only."""
        rng = random.Random(9)
        truth = random_seq(rng, 400)
        reads = [mutated(rng, truth[: rng.randint(150, 400)], 0.02) for _ in range(10)]
        for c in (1, 3, 5):
            on_cli = [s for _, s in cli(["-r", "0", "-c", str(c)], reads, ["anchor=left"] * len(reads))]
            got = raw_consensus(reads, raw_options(min_cover=c), anchors=[1] * len(reads))
            self.assertEqual(got, on_cli, f"-c {c}")

    def test_threads_and_batch_are_bit_exact(self):
        reads = self.reads(31, 523, n=20)
        one = cli(["-r", "0"], reads)
        for args in (["-t", "4"], ["--batch", "4"], ["-t", "4", "--batch", "8"]):
            self.assertEqual(cli(["-r", "0", *args], reads), one, " ".join(args))
        self.assertEqual(raw_consensus(reads, raw_options(threads=4, batch_size=4)), [s for _, s in one])

    def test_cli_flags(self):
        out = subprocess.run([CLI, "--version"], capture_output=True, text=True)
        self.assertEqual(out.returncode, 0)
        self.assertEqual(out.stdout.strip(), "plegma " + LIB.plegma_version().decode())
        for h in (["-h"], ["poa", "-h"], ["--help"]):
            out = subprocess.run([CLI, *h], capture_output=True, text=True)
            self.assertEqual(out.returncode, 0)
            self.assertTrue(out.stdout.startswith("Usage: plegma"))
        out = subprocess.run([CLI], capture_output=True, text=True)
        self.assertEqual(out.returncode, 1)
        reads = self.reads(41, 300)
        with tempfile.TemporaryDirectory() as d:
            fa = os.path.join(d, "in.fa")
            write_fasta(fa, reads)
            quiet = subprocess.run([CLI, "poa", fa], capture_output=True, text=True)
            loud = subprocess.run([CLI, "poa", "-v", fa], capture_output=True, text=True)
            self.assertEqual(quiet.stdout, loud.stdout)
            self.assertEqual(quiet.stderr, "")
            self.assertIn("sequences", loud.stderr)
            for bad in (["-t", "0"], ["-d", "0"], ["-q", "2"], ["-r", "9"], ["-Z"], ["-M"], ["-M", "x"]):
                out = subprocess.run([CLI, "poa", *bad, fa], capture_output=True, text=True)
                self.assertEqual(out.returncode, 1, " ".join(bad))
                self.assertTrue(out.stderr.startswith("plegma:"), " ".join(bad))

    def test_cli_d_writes_a_partition(self):
        """`plegma poa -d 2` clusters the MSA's rows (cluster_rows), not clustered_consensus: its headers list a
        partition of the reads, in order of first read, and each consensus is its haplotype."""
        rng = random.Random(51)
        one = random_seq(rng, 400)
        two = snps(one, 20, 40)
        reads = [mutated(rng, (one, two)[k % 2], 0.01) for k in range(16)]
        for d in (2, 3):
            recs = cli(["-r", "0", "-d", str(d)], reads)
            ids = [list(map(int, name.split()[1].split(","))) for name, _ in recs]
            self.assertEqual(sorted(i for m in ids for i in m), list(range(16)))
            self.assertEqual([m[0] for m in ids], sorted(m[0] for m in ids))
            self.assertEqual(len(recs), 2)
            for m, (_, seq) in zip(ids, recs):
                self.assertTrue(all(i % 2 == m[0] % 2 for i in m))
                self.assertLessEqual(edit_distance(seq, (one, two)[m[0] % 2]), 1)

    def test_clustered_and_phased_capi_python(self):
        rng = random.Random(61)
        one = random_seq(rng, 450)
        two = snps(one, 30, 45)
        reads = [mutated(rng, (one, two)[k % 2], 0.02) for k in range(14)]
        raw = raw_clustered(reads, 2, 0.25)
        py = plegma.clustered_consensus(reads, max_clusters=2, min_freq=0.25)
        self.assertEqual((raw.consensus, raw.members), (py.consensus, py.members))
        self.assertEqual([repr(p) for p in raw.placements], [repr(p) for p in py.placements])
        haps = [k % 2 if k < 8 else -1 for k in range(14)]
        raw = raw_phased(reads, haps)
        py = plegma.phased_consensus(reads, haps)
        self.assertEqual((raw.consensus, raw.members), (py.consensus, py.members))
        # The batch calls give what the single calls give.
        batch = plegma.clustered_consensus_batch([reads, reads[:8]], max_clusters=2, min_freq=0.25, threads=2)
        self.assertEqual(batch[0].consensus, plegma.clustered_consensus(reads).consensus)
        self.assertEqual(batch[1].consensus, plegma.clustered_consensus(reads[:8]).consensus)
        pb = plegma.phased_consensus_batch([reads], [haps], threads=2)
        self.assertEqual(pb[0].consensus, py.consensus)

    def test_model_load_parse_and_cli(self):
        """A model loaded from a file, parsed from its text and given to `plegma poa -H` decide a run alike, as the
        toy model says: strand 1 reads a run one short, so five such reads and three strand 0 reads give the truth."""
        rng = random.Random(3)
        truth = ""
        while len(truth) < 120:
            c = rng.choice("ACG")
            if truth and truth[-1] == c:
                continue
            truth += c
            if len(truth) == 60:
                truth += "TTT"
        shorter = truth.replace("TTT", "TT", 1)
        reads = [truth if k < 3 else shorter for k in range(8)]
        strands = [0 if k < 3 else 1 for k in range(8)]
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "toy.csv")
            with open(path, "w") as f:
                f.write(toy_model())
            err = ctypes.create_string_buffer(256)
            handle = LIB.plegma_model_load(path.encode(), err, 256)
            self.assertTrue(handle, err.value)
            LIB.plegma_model_free(handle)
            loaded = plegma.Model.load(path)
            parsed = plegma.Model.parse(toy_model())
            self.assertEqual(plegma.consensus(reads, strands=strands), [shorter])
            self.assertEqual(plegma.consensus(reads, strands=strands, model=loaded), [truth])
            self.assertEqual(plegma.consensus(reads, strands=strands, model=parsed), [truth])
            on_cli = cli(["-r", "0", "-H", path], reads, [f"strand={s}" for s in strands])
            self.assertEqual([s for _, s in on_cli], [truth])


class CApiEdges(unittest.TestCase):
    def test_init_sized_writes_only_its_size(self):
        for size in (4, 8, 20, 48, 52, 64, 68, 72, 84, 100):
            buf = (ctypes.c_uint8 * 128)(*([0xAB] * 128))
            LIB.plegma_options_init_sized(ctypes.cast(buf, ctypes.POINTER(plegma._Options)), size)
            written = min(size, 84)
            self.assertEqual(int.from_bytes(bytes(buf[:4]), "little"), written, f"size {size}")
            self.assertTrue(all(b == 0xAB for b in buf[written:]), f"init_sized({size}) wrote past {written}")
        # Below 4 bytes nothing is written.
        buf = (ctypes.c_uint8 * 8)(*([0xAB] * 8))
        LIB.plegma_options_init_sized(ctypes.cast(buf, ctypes.POINTER(plegma._Options)), 3)
        self.assertTrue(all(b == 0xAB for b in buf))

    def test_a_short_options_struct_takes_defaults_past_its_size(self):
        """An older caller's 64-byte options (no threads, batch_size) gives what full defaults give."""
        rng = random.Random(71)
        truth = random_seq(rng, 333)
        reads = [mutated(rng, truth, 0.04) for _ in range(10)]
        o = plegma._Options()
        LIB.plegma_options_init_sized(ctypes.byref(o), 64)
        o.threads = 99  # past its size: never read
        self.assertEqual(raw_consensus(reads, o), raw_consensus(reads, raw_options()))

    def test_batch_edges(self):
        n = 3
        results = (ctypes.c_void_p * n)()
        LIB.plegma_consensus_batch(n, None, None, None, results)
        for i in range(n):
            self.assertTrue(results[i])
            self.assertIn(b"loci must be given", LIB.plegma_result_error(results[i]))
            LIB.plegma_result_free(results[i])
        # No results array: nothing written, no crash.
        LIB.plegma_consensus_batch(n, None, None, None, None)
        LIB.plegma_clustered_consensus_batch(n, None, None, None, 2, 0.25, None)
        LIB.plegma_phased_consensus_batch(n, None, None, None, None)
        # batch_size 0: results untouched.
        results = (ctypes.c_void_p * 1)()
        LIB.plegma_consensus_batch(0, None, None, None, results)
        self.assertFalse(results[0])
        # Bad options: every locus's result holds the message.
        reads = ["ACGTACGTAC", "ACGTACGTAC"]
        loci, kept = (plegma._Locus * 2)(), []
        for i in range(2):
            g = plegma._Reads(reads, None, None, None, {}, "t", build_settings=False)
            kept.append(g)
            loci[i] = plegma._Locus(g.count, g.sequences, g.lengths, None, None, None)
        bad = plegma._Options()
        bad.size = 0
        for call, extra in (
            (LIB.plegma_consensus_batch, ()),
            (LIB.plegma_clustered_consensus_batch, (2, 0.25)),
            (LIB.plegma_phased_consensus_batch, ()),
        ):
            results = (ctypes.c_void_p * 2)()
            call(2, loci, None, ctypes.byref(bad), *extra, results)
            for i in range(2):
                self.assertIn(b"plegma_options.size", LIB.plegma_result_error(results[i]))
                LIB.plegma_result_free(results[i])
        # Phased batch without haplotypes: an error per locus, not a crash.
        results = (ctypes.c_void_p * 2)()
        LIB.plegma_phased_consensus_batch(2, loci, None, None, results)
        for i in range(2):
            self.assertIn(b"haplotypes must be given", LIB.plegma_result_error(results[i]))
            LIB.plegma_result_free(results[i])

    def test_bad_arguments_are_errors(self):
        seqs, lengths, keep = raw_reads(["ACGT", "ACGT"])
        for max_c, freq, msg in ((0, 0.25, b"max_clusters"), (2, 1.5, b"min_freq"), (2, -0.1, b"min_freq")):
            r = LIB.plegma_clustered_consensus(2, seqs, lengths, None, None, None, None, max_c, freq)
            self.assertIn(msg, LIB.plegma_result_error(r))
            LIB.plegma_result_free(r)
        h = (ctypes.c_int32 * 2)(0, 2)
        r = LIB.plegma_phased_consensus(2, seqs, lengths, None, None, h, None, None)
        self.assertIn(b"haplotype 2", LIB.plegma_result_error(r))
        LIB.plegma_result_free(r)


class OptionsInit(unittest.TestCase):
    def test_the_bare_init_symbol_writes_only_an_older_callers_64_bytes(self):
        """A binary built against plegma.h of 0.3 and before calls the plegma_options_init symbol with a 64-byte
        plegma_options (68 at 5c9e457); the symbol fills those 64 bytes and none past them, and its options run."""
        for old_size in (64, 68):
            buf = (ctypes.c_uint8 * 96)(*([0xAB] * 96))
            LIB.plegma_options_init(ctypes.cast(buf, ctypes.POINTER(plegma._Options)))
            self.assertEqual([i for i in range(64, 96) if buf[i] != 0xAB], [], f"a {old_size}-byte struct overrun")
            self.assertEqual(int.from_bytes(bytes(buf[0:4]), "little"), 64)


class FloatOptions(unittest.TestCase):
    def test_band_f_reaches_the_library_as_the_cli_reads_it(self):
        """band_f is a float in plegma_options: 0.01 reaches the library as 0.0099999998, whose band at 100 letters is a
        letter narrower (Int(band_f * 100) is 0). The library reads it as the decimal 0.01, as `plegma poa -f 0.01`
        does: with -b 0 (no polishing, unpinned) the C API and Python give plegma poa's consensus."""
        rng = random.Random(0)
        truth = random_seq(rng, 100)
        reads = []
        while len(reads) < 4:
            r = mutated(rng, truth, 0.15)
            if len(r) == 100:
                reads.append(r)
        args = ["-r", "0", "-N", "-b", "0", "-P", "0,0"]
        fields = dict(pinned=0, band_b=0, polish_rounds=0, likely_rounds=0)
        on_cli = [s for _, s in cli(args, reads)]
        # The case tells the two apart: the CLI at the float's own value gives another consensus.
        self.assertNotEqual([s for _, s in cli(args + ["-f", repr(ctypes.c_float(0.01).value)], reads)], on_cli)
        self.assertEqual(raw_consensus(reads, raw_options(**fields)), on_cli, "C API against plegma poa")
        self.assertEqual(plegma.consensus(reads, **fields), on_cli, "plegma.py against plegma poa")

    def test_band_f_at_the_default_band(self):
        """band_f at the default band (-b 10 -f 0.01 -B 64), polishing off: five 1,000-letter reads at 15% errors (found
        in 800 such sets: 2 sets, pinned and unpinned; with polishing on, none of 800)."""
        rng = random.Random(1048)
        truth = random_seq(rng, 1000)
        reads = []
        while len(reads) < 5:
            r = mutated(rng, truth, 0.15)
            if len(r) == 1000:
                reads.append(r)
        on_cli = [s for _, s in cli(["-r", "0", "-P", "0,0"], reads)]
        capi = raw_consensus(reads, raw_options(polish_rounds=0, likely_rounds=0))
        self.assertNotEqual([s for _, s in cli(["-r", "0", "-P", "0,0", "-f", repr(ctypes.c_float(0.01).value)], reads)], on_cli)
        self.assertEqual(capi, on_cli)

    def test_min_freq_reaches_the_library_as_the_cli_reads_it(self):
        """min_freq is a float in plegma_clustered_consensus: 0.3 arrives as 0.30000001192, so 90 reads' floor is
        Int(27.0000011 + 0.999999) = 28 reads, not 27. plegma.h: 'a cluster stays apart only with at least min_freq of
        the reads': 27 of 90 is 0.3. `plegma poa -d 2 -q 0.3` (Float64) keeps it."""
        rng = random.Random(81)
        one = random_seq(rng, 300)
        two = snps(one, 20, 40)
        reads = [mutated(rng, two if k % 10 < 3 else one, 0.005) for k in range(90)]
        self.assertEqual(len(cli(["-r", "0", "-d", "2", "-q", "0.3"], reads)), 2, "plegma poa -d 2 -q 0.3")
        bits = ctypes.c_uint32.from_buffer_copy(ctypes.c_float(0.3)).value
        below = ctypes.c_float.from_buffer_copy(ctypes.c_uint32(bits - 1)).value  # the float32 just under 0.3
        self.assertLess(below, 0.3)
        self.assertEqual(len(raw_clustered(reads, 2, below).consensus), 2, "the float32 just under 0.3 keeps it")
        self.assertEqual(len(raw_clustered(reads, 2, 0.3).consensus), 2, "C API at min_freq 0.3")
        self.assertEqual(len(plegma.clustered_consensus(reads, min_freq=0.3).consensus), 2, "plegma.py at 0.3")


class Letters(unittest.TestCase):
    def test_non_acgt_letters_read_alike(self):
        """plegma.h: the C API gives the consensus 'as `plegma poa -r 0` writes it', and reads any byte but ACGT
        (either case) as N. The CLI kept other letters (records.upper) and wrote them; it reads them as N too now.
        Error-free reads with U, R or N at one place in six of nine."""
        rng = random.Random(91)
        truth = random_seq(rng, 300)
        base = [truth] * 9
        for letter in ("U", "R", "N"):
            reads = [r[:150] + letter + r[151:] if k < 6 else r for k, r in enumerate(base)]
            on_cli = [s for _, s in cli(["-r", "0"], reads)]
            self.assertEqual(raw_consensus(reads, raw_options()), on_cli, f"a {letter} in six of nine reads")


class ConcurrentCallers(unittest.TestCase):
    def test_callers_at_once_each_with_threads_finish(self):
        """Two application threads calling at once, each with threads 2, left one blocked for good and four with four
        crashed (the runtime's parallelize entered from two foreign threads; karan 6df18c3 spreads on threads it starts
        itself). In a process of its own, so a hang ends as a timeout: every caller finishes its calls and gets what
        one caller alone gets."""
        script = """
import random, sys, threading
sys.path.insert(0, sys.argv[1])
import plegma
rng = random.Random(3)
truth = "".join(rng.choice("ACGT") for _ in range(600))
other = truth[:300] + "ACGTTGCA" + truth[300:]
reads = [(truth if k % 2 else other) for k in range(16)]
labels = [k % 2 for k in range(16)]
def call(kind, threads):
    if kind == "consensus":
        return plegma.consensus(reads, pinned=False, threads=threads)
    if kind == "clustered":
        return sorted(plegma.clustered_consensus(reads, pinned=False, threads=threads).consensus)
    return plegma.phased_consensus(reads, labels, pinned=False, threads=threads).consensus
for kind, callers, threads in (("clustered", 2, 2), ("consensus", 2, 2), ("phased", 4, 4)):
    want = call(kind, 1)
    done = [0] * callers
    def work(k):
        for _ in range(40):
            assert call(kind, threads) == want
            done[k] += 1
    workers = [threading.Thread(target=work, args=(k,), daemon=True) for k in range(callers)]
    for w in workers:
        w.start()
    for w in workers:
        w.join(timeout=100)
    assert done == [40] * callers, (kind, done)
print("finished")
"""
        out = subprocess.run([sys.executable, "-c", script, HERE], capture_output=True, text=True, timeout=400)
        self.assertEqual((out.returncode, out.stdout.strip()), (0, "finished"), out.stderr[-600:])


class GraphAndRefSurfaces(unittest.TestCase):
    def test_msa_gfa_and_ref_match_cli(self):
        rng = random.Random(103)
        base = random_seq(rng, 200)
        alt = base[:90] + "TTAACC" + base[90:]
        reads = [base, alt, base]
        # msa matches `plegma poa -r 1`
        cli_msa = [seq for _, seq in cli(["-r", "1", "-N"], reads)]
        self.assertEqual(plegma.msa(reads, pinned=False), cli_msa)
        # gfa matches `plegma poa -r 3` and `-r 4` (modulo path names read_i vs r_i; compare normalized lines)
        with tempfile.TemporaryDirectory() as d:
            fasta = os.path.join(d, "in.fa")
            with open(fasta, "w") as f:
                for i, r in enumerate(reads):
                    f.write(f">read_{i}\n{r}\n")
            cli_gfa3 = subprocess.check_output([CLI, "poa", "-N", "-r", "3", fasta], text=True)
            cli_gfa4 = subprocess.check_output([CLI, "poa", "-N", "-r", "4", fasta], text=True)
            self.assertEqual(plegma.gfa(reads, include_consensus=False, pinned=False), cli_gfa3)
            self.assertEqual(plegma.gfa(reads, include_consensus=True, pinned=False), cli_gfa4)
            # ref_msa matches `plegma ref` unpinned and flank-pinned (lowercase + IUPAC preserved)
            ref_reads = [base.lower(), alt[:40] + "R" + alt[41:]]
            with open(fasta, "w") as f:
                for i, r in enumerate(ref_reads):
                    f.write(f">s{i}\n{r}\n")
            flanks_fa = os.path.join(d, "flanks.fa")
            lf, rf = random_seq(rng, 50), random_seq(rng, 50)
            with open(flanks_fa, "w") as f:
                f.write(f">L\n{lf}\n>R\n{rf}\n")
            cli_ref = subprocess.check_output([CLI, "ref", "-r", "1", "-t", "2", fasta], text=True)
            cli_ref_rows = [line for line in cli_ref.splitlines() if line and not line.startswith(">")]
            self.assertEqual(plegma.ref_msa(ref_reads, threads=2), cli_ref_rows)
            cli_ref_pinned = subprocess.check_output([CLI, "ref", "-r", "1", "-F", flanks_fa, fasta], text=True)
            cli_pinned_rows = [line for line in cli_ref_pinned.splitlines() if line and not line.startswith(">")]
            self.assertEqual(plegma.ref_msa(ref_reads, flanks=(lf, rf)), cli_pinned_rows)

    def test_ref_msa_and_new_options_errors(self):
        seqs, lengths, keep = raw_reads(["ACGT", "ACGT"])
        flank = ctypes.c_char_p(b"AAAA")
        r = LIB.plegma_ref_msa(2, seqs, lengths, flank, 4, None, 0, None)
        self.assertIn(b"both left_flank and right_flank", LIB.plegma_result_error(r))
        LIB.plegma_result_free(r)
        with self.assertRaises(ValueError):
            plegma.ref_msa(["ACGT", "ACGT"], flanks=("AAAA",))
        with self.assertRaises(plegma.Error):
            plegma.msa(["ACGT"], anchors=["inside"])
        with self.assertRaises(plegma.Error):
            plegma.gfa(["ACGT"], anchors=["inside"])


if __name__ == "__main__":
    unittest.main()
