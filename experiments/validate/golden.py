#!/usr/bin/env python3
"""Golden outputs: every command and library call over a fixed set of random inputs, written to a directory, so a
change meant to keep behaviour (a refactor, a move) can be checked byte for byte against the outputs before it.

usage: python3 -I experiments/validate/golden.py <plegma binary> <libplegma.so> <out dir> [cases] [seed] [model.csv]
       diff -r <before> <after>

The inputs are fuzz.py's cases (reads, repeats, anchored local assemblies, lower case, N, reverse strands) and
diploid read sets for the clustered and phased calls, each on 1 thread and 4, and the POA with batches of 1 and 4 (outputs equal across threads for one batch size). Each output is one file named for its case and call, so a
diff names what changed. With a homopolymer model (shasta2's csv) the calls are run with it as well.

Beside those (whose files are as they were before these were added), on a part of the cases each:
- further options of both commands (POA_MORE, REF_MORE: scoring, band, -c, -P, -q, -d 3, -a 1, -r 2 and 3, -i, -v),
  the same records gzipped, as FASTQ and with CRLF, lists of files (-l, -o), and through `plegma poa` the diploid
  sets (`dip_*`) and local assemblies of one to three haplotypes, reads spanning, fixed at one anchor or none
  spanning (`asm_*`, SETS); references the other sequences replace a stretch of (`swap_*`) and long rearranged
  sequences, pinned (`long*_*`, `huge_*`);
- the command line's own answers (`cli_*`: help, version, every refused value, files missing, malformed, empty or
  with empty records);
- PLEGMA_TRACE's lines (`trace_*`: one thread, standard error after the output; `library_trace`: the library's);
- the library's other arguments (`library_more`: each local assembly and diploid set with one of LIBRARY's option
  sets and no model, a small one or the given one, with anchors, strands, cluster limits, haplotype labels in part
  or none, a reused scratch; the batch calls; a model's parsing) and the C API called as no wrapper calls it
  (`library_capi`: null and out-of-range arguments, options of other sizes, results read past their end).
The out dir is the working directory and every path named is relative to it; nothing written holds a time.
"""
import ctypes
import gzip
import os
import random
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
import fuzz  # noqa: E402

plegma = None  # python/plegma.py, imported once the library's path is known

POA = {
    "default": [],
    "N": ["-N"],
    "Nn": ["-N", "-n"],
    "L": ["-L"],
    "s": ["-s"],
    "m1": ["-m", "1"],
    "m2": ["-m", "2"],
    "a1": ["-a", "1"],
    "d2": ["-d", "2"],
    "P0": ["-P", "0"],
    "P3": ["-P", "3,2"],
    "B": ["-b", "-1"],
    "t4": ["-t", "4"],
    "b4": ["--batch", "4"],
    "t4b4": ["-t", "4", "--batch", "4"],
}
REF = {"default": [], "t3": ["-t", "3"], "F": ["-F"]}
# Further option sets, each with -r 2, on every fourth case (-c also on every anchored one, -s on those of both
# strands).
POA_MORE = {
    "affine": ["-O", "6,0"],
    "linear": ["-O", "0,0", "-E", "3"],
    "Naffine": ["-N", "-O", "6,0", "-m", "1"],
    "Nlinear": ["-N", "-O", "0,0", "-m", "2"],
    "MX": ["-M", "1", "-X", "3", "-O", "5,30", "-E", "3,1"],
    "b0": ["-N", "-b", "0", "-f", "0"],
    "f": ["-N", "-f", "0.3", "-B", "-1"],
    "B8": ["-B", "8"],
    "c1": ["-c", "1"],
    "c9": ["-c", "9", "-t", "4"],
    "P05": ["-P", "0,5"],
    "P00": ["-P", "0,0", "-a", "1"],
    "pS": ["-n", "-L", "-N", "-p", "-S"],
    "sN": ["-s", "-N", "-t", "4"],
    "sb4": ["-s", "--batch", "4", "-t", "4"],
    "big": ["-N", "-b", "-1", "-M", "30", "-X", "40", "-O", "40,240", "-E", "20,10"],
    "d3": ["-d", "3", "-q", "0.1"],
    "d2a1": ["-d", "2", "-a", "1", "-t", "4"],
    "r3": ["-r", "3"],
    "v": ["-v"],
}
REF_MORE = {
    "r0": ["-r", "0"],
    "r1": ["-r", "1"],
    "r4": ["-r", "4"],
    "a1": ["-a", "1", "-r", "0"],
    "a1r3": ["-a", "1", "-r", "3"],
    "d2": ["-d", "2", "-q", "0.1", "-t", "4"],
    "P0": ["-P", "0", "-r", "0"],
    "Ft3": ["-F", "-t", "3"],
    "Fr4": ["-F", "-r", "4"],
}
# The diploid sets and the local assemblies through `plegma poa -r 2` (-d and -a refuse a read anchored at one end).
SETS = {
    "default": [],
    "N": ["-N"],
    "t4": ["-t", "4"],
    "d2": ["-d", "2"],
    "d2t4": ["-d", "2", "-t", "4", "-N"],
    "d3": ["-d", "3", "-q", "0.1"],
    "d2a1": ["-d", "2", "-a", "1"],
    "d2s": ["-d", "2", "-s", "-q", "0.4"],
    "c2": ["-c", "2", "-r", "4"],
}
TRACED = {"default": ["poa"], "N": ["poa", "-N"], "s": ["poa", "-s", "-L"], "d2": ["poa", "-d", "2"], "ref": ["ref"]}
# plegma_options for the library calls, one set per read set in turn. The sets with threads run one call at a time:
# calls with threads of their own made from several threads at once wait on each other for ever.
LIBRARY = {
    "default": {},
    "unpinned": {"pinned": False},
    "affine": {"gap_open2": 0, "gap_open1": 6},
    "linear": {"gap_open1": 0, "gap_open2": 0, "gap_extend1": 3, "pinned": False},
    "scores": {"match": 1, "mismatch": 3, "gap_open1": 5, "gap_extend1": 3, "gap_open2": 30},
    "band": {"band_b": 2, "band_f": 0.0, "band_max": 8, "pinned": False},
    "wide": {"band_b": -1, "pinned": False},
    "nocap": {"band_max": -1, "band_f": 0.3},
    "cover": {"min_cover": 1},
    "rounds": {"polish_rounds": 0, "likely_rounds": 0},
    "edits": {"polish_rounds": 3, "likely_rounds": 0},
    "noise0": {"noise_run": 0, "two_lengths_db": 0.0},
    "noise6": {"noise_run": 6, "two_lengths_db": 100.0},
    "threads": {"threads": 4},
    "batch": {"batch_size": 4, "threads": 3, "pinned": False},
    "batch1": {"batch_size": 3},
}
# max_clusters and min_freq of the clustered call, one pair per read set in turn.
CLUSTERS = [(2, 0.25), (3, 0.1), (1, 0.25), (3, 0.34), (2, 0.0), (2, 0.5), (5, 1.0)]
# Local assemblies found, by the blocks of the library they run (coverage.py), to take paths no other set here does:
# assembly()'s seed, the set's number, its model and its options. A change to assembly() needs them found again.
REACH = [
    (1007, 0, "H", "scores"),
    (1022, 0, "H", "cover"),
    (2011, 15, "-", "default"),
    (4024, 0, "h", "affine"),
    (4086, 0, "-", "affine"),
    (6082, 0, "h", "threads"),
]
# Command lines refused, or answered without aligning. IN: a FASTA of spanning reads; ONE: of reads of one side.
CLI = [
    [],
    ["-h"],
    ["--version"],
    ["frob", "IN"],
    ["poa"],
    ["poa", "-Z", "IN"],
    ["poa", "IN", "IN"],
    ["ref", "-m", "1", "IN"],
    ["ref", "-H", "IN", "IN"],
    ["poa", "IN", "-t"],
    ["poa", "-b", "x", "IN"],
    ["poa", "-f", "x", "IN"],
    ["poa", "-O", "4,x", "IN"],
    ["poa", "-O", "1,2,3", "IN"],
    ["poa", "-M", "4294967296", "IN"],
    ["poa", "-E", "1,-4294967296", "IN"],
    ["poa", "-r", "7", "IN"],
    ["poa", "-a", "2", "IN"],
    ["poa", "-d", "0", "IN"],
    ["poa", "-q", "2", "IN"],
    ["poa", "-q", "nan", "IN"],
    ["ref", "-t", "0", "IN"],
    ["poa", "-m", "3", "IN"],
    ["poa", "-M", "-1", "IN"],
    ["poa", "-E", "0", "IN"],
    ["poa", "-E", "1,2", "IN"],
    ["poa", "-f", "-1", "IN"],
    ["poa", "-f", "inf", "IN"],
    ["poa", "-c", "0", "IN"],
    ["poa", "-P", "-1", "IN"],
    ["poa", "-P", "1,-1", "IN"],
    ["poa", "--batch", "0", "IN"],
    ["poa", "-d", "2", "ONE"],
    ["poa", "-a", "1", "ONE"],
    ["poa", "inputs/missing.fa"],
    ["ref", "inputs/missing.fa"],
    ["poa", "-H", "inputs/missing.csv", "IN"],
    ["poa", "-H", "IN", "IN"],
    ["poa", "-i", "inputs/missing.fa", "IN"],
    ["poa", "-i", "inputs/ragged.fa", "IN"],
    ["poa", "-i", "inputs/empty.fa", "IN"],
    ["poa", "-i", "inputs/empty.fa", "inputs/empty.fa"],
    ["poa", "-l", "IN"],
    ["poa", "-l", "inputs/missing.txt"],
    ["poa", "-l", "inputs/list_missing.txt"],
    ["poa", "-l", "-t", "4", "inputs/list_missing.txt"],
    ["poa", "-l", "inputs/empty.fa"],
    ["poa", "-o", "inputs/empty.fa/out", "IN"],
    ["ref", "-F", "IN", "IN"],
    ["ref", "-F", "inputs/missing.fa", "IN"],
    ["poa", "-r", "2", "inputs/empty.fa"],
    ["poa", "-r", "1", "inputs/empty.fa"],
    ["ref", "-r", "4", "inputs/empty.fa"],
    ["poa", "-r", "2", "inputs/blank.fa"],
    ["ref", "-r", "2", "inputs/blank.fa"],
    ["poa", "-r", "2", "inputs/spaced.fa"],
    ["poa", "-r", "2", "-d", "2", "-i", "inputs/rows.fa", "inputs/others.fa"],
    ["ref", "-r", "2", "-F", "inputs/ends.fa", "inputs/gone.fa"],
    ["ref", "-r", "2", "-F", "inputs/ends.fa", "inputs/noref.fa"],
    ["ref", "-r", "2", "inputs/noref.fa"],
    ["poa", "-r", "2", "inputs/sides.fa"],
    ["poa", "-r", "2", "-t", "4", "-N", "inputs/sides.fa"],
    ["poa", "-r", "4", "inputs/rights.fa"],
    ["poa", "-r", "2", "-N", "-c", "2", "inputs/rights.fa"],
    ["poa", "-r", "2", "-N", "inputs/rights.fa"],
]
MODEL_HEADER = "base,strand,left,right,n,m,count,probability,logProbabilityDb"
# Lines a model's text is refused for (tiny_model's, whole without them), and texts refused.
MODEL_LINES = [
    "Z,0,*,*,2,0,9,0.3,-5.2",
    "A",
    "A,0",
    "AA,0,*,*,2,0,9,0.3,-5.2",
    "A,x,*,*,2,0,9,0.3,-5.2",
    "A,99999999999999999999,*,*,2,0,9,0.3,-5.2",
    "A,0,*,*,6,0,9,0.3,-5.2,1",
    "*,0,*,*,6,0,9,0.3,-5.2",
    "A,2,*,*,6,0,9,0.3,-5.2",
    "A,0,*,*,1,0,9,0.3,-5.2",
    "A,0,*,*,6,0,9,0.3,5.2",
    "A,0,*,*,6,0,9,0.3,-1e999",
    "A,0,*,*,6,0,9,0.3,-1e",
    "A,0,*,*,6,0,9,0.3,.",
    "A,0,*,*,201,0,9,0.3,-5.2",
    "A,0,*,*,6,201,9,0.3,-5.2",
    "A,0,*,*,2,0,9,0.3,-5.2",
    "A,0,*,*,6,0,9,0.3,-5.2",
    "\n".join("C,0,C,G,7,%d,9,0.3,-5.2" % m for m in range(6)),
]
MODEL_TEXTS = ["", "x\n", MODEL_HEADER, MODEL_HEADER + "\n\n"]


def diploid(rng):
    """Two haplotypes a few edits apart and reads of each, labelled (some unlabelled)."""
    length = rng.choice([40, 150, 600])
    a = "".join(rng.choice("ACGT") for _ in range(length))
    if rng.random() < 0.5:
        at = rng.randint(0, length)
        a = a[:at] + rng.choice("ACGT") * rng.randint(4, 14) + a[at:]
    b = list(a)
    for _ in range(rng.randint(1, 4)):
        i = rng.randrange(len(b))
        b[i] = rng.choice("ACGT")
    b = "".join(b)
    reads, labels = [], []
    for i in range(rng.choice([6, 12, 24])):
        hap = i % 2
        reads.append(fuzz.mutate(rng, a if hap == 0 else b, rng.choice([0.0, 0.01, 0.05])))
        labels.append(hap if rng.random() < 0.8 else -1)
    return reads, labels


def letters(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def assembly(rng):
    """A local assembly of one to three haplotypes, apart by letters, a repeat's copies (a run's length) or an
    insertion: reads spanning it, fixed at one anchor or inside it (a few of these given as spanning), each with its
    anchor, its strand (or None) and its haplotype's label (some -1)."""
    left, right = letters(rng, rng.choice([25, 120, 500, 1200])), letters(rng, rng.choice([25, 120, 500, 1200]))
    unit, copies = letters(rng, rng.choice([1, 1, 2, 6, 23, 61])), rng.randint(3, 30) * rng.choice([1, 1, 1, 4])
    haps = [left + unit * copies + right]
    kind = rng.choice(["letters", "copies", "copies", "insertion", "three", "one"])
    if kind == "letters":
        b = list(haps[0])
        for _ in range(rng.randint(1, 8)):
            b[rng.randrange(len(b))] = rng.choice("ACGT")
        haps.append("".join(b))
    elif kind == "copies":
        haps.append(left + unit * max(0, copies + rng.choice([-2, -1, 1, 2, 5])) + right)
    elif kind == "insertion":
        haps.append(left + unit * copies + letters(rng, rng.randint(15, 150)) + right)
    elif kind == "three":
        haps += [left + unit * (copies + 1) + right, left + letters(rng, 8) + unit * copies + right[:-9] + "ACGTACGTA"]
    layout = rng.choice(["both", "both", "left", "right", "sides", "sides", "mixed", "inside"])
    sides = {"sides": ["left", "right"], "inside": ["both", "both", "inside"]}.get(layout, [layout])
    if layout == "mixed":
        sides = ["both", "both", "left", "right", "inside"]
    reads, anchors, strands, labels = [], [], [], []
    for i in range(rng.choice([4, 8, 16, 40]) if len(haps[0]) < 3000 else 6):
        hap, anchor = i % len(haps), rng.choice(sides)
        s = haps[hap]
        keep = rng.randint(len(s) // 2, len(s))  # the letters of a read ending short of an anchor
        if anchor == "left":
            s = s[:keep]
        elif anchor == "right":
            s = s[len(s) - keep :]
        elif anchor == "inside":
            s = s[(len(s) - keep) // 2 :][: keep // 2 + 1]
        reads.append(fuzz.mutate(rng, s, rng.choice([0.0, 0.01, 0.05])))
        anchors.append("both" if rng.random() < 0.05 else anchor)  # some given as spanning that are not
        strands.append(rng.choice([0, 1, None]))
        labels.append(min(hap, 1) if rng.random() < 0.8 else -1)
    return reads, anchors, strands, labels


def rearranged(rng, most, units):
    """A reference of up to `most` letters before each of its tandem arrays (of units so long) and after the last, and
    sequences apart from it by long deletions and insertions, there or elsewhere, and scattered letters (for the seeds
    and chains of a pinned alignment)."""
    arrays = [letters(rng, rng.randint(most // 2, most)) + letters(rng, unit) * rng.randint(55, 130) for unit in units]
    seqs = ["".join(arrays) + letters(rng, rng.randint(most // 2, most))]
    for _ in range(rng.randint(2, 5)):
        s = seqs[0]
        for _ in range(rng.randint(1, 3)):
            at, size = rng.randrange(len(s)), rng.randint(300, 2500)
            s = s[:at] + letters(rng, size * rng.randint(0, 1)) + s[at + size * rng.randint(0, 1) :]
        seqs.append(fuzz.mutate(rng, s, rng.choice([0.0, 0.01, 0.03])))
    return seqs


def run(cmd, out, trace=None):
    """`cmd`'s exit status and output into the file `out` (of a failure: its last line of standard error). With
    `trace` (PLEGMA_TRACE's topics, "" for none) its whole standard error follows the output, -v's times blanked."""
    env = dict(os.environ, PLEGMA_TRACE=trace or "")
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=600, env=env)
    with open(out, "w") as f:
        f.write("exit %d\n" % proc.returncode)
        if trace is not None:
            f.write(proc.stdout + "standard error:\n" + re.sub(r"[-+.e0-9]+ s\b", "- s", proc.stderr))
        elif proc.returncode != 0:
            f.write((proc.stderr.strip().splitlines() or ["?"])[-1] + "\n")
        else:
            f.write(proc.stdout)


def shown(got):
    """A library call's result as text: a Clustered as its sequences, members and placements."""
    if isinstance(got, list):
        return "[%s]" % ", ".join(shown(g) for g in got)
    return "%r %r %r" % (got.consensus, got.members, got.placements) if hasattr(got, "members") else repr(got)


def call(function, *args, **options):
    """A library call's result as text, or what it raised (the library's message, or the wrapper's)."""
    try:
        return shown(function(*args, **options))
    except (plegma.Error, ValueError) as e:
        return "%s: %s" % (type(e).__name__, e)


def tiny_model(lines=(), bases="ACGT"):
    """A model's text: runs 2, 3 and 5 long of `bases` on both strands, any flanks (and A's between C and G), a read
    two letters or more off next to impossible; then `lines`."""
    off = ["-0.5", "-92.5e-1"] + ["-4e+3"] * 5
    rows = [
        "%s,%d,%s,%d,%d,9,0.2,%s" % (b, s, flanks, n, m, off[abs(m - n)])
        for b in bases
        for s in (0, 1)
        for flanks in ["*,*"] + ["C,G"] * (b == "A")
        for n in (2, 3, 5)
        for m in range(7)
    ]
    return "\r\n".join([MODEL_HEADER, ""] + rows + list(lines)) + "\n"


def library_set(job):
    """The lines of one read set's library calls (`head` names them): the three kinds with a model under one of
    LIBRARY's sets, the clustered call with limits of its own; for every fifth set also the phased call with the
    reads of one haplotype labelled, or none, and the three with every read inside. One scratch for them all."""
    head, c, (reads, anchors, strands, labels), model, name = job
    limits = CLUSTERS[c % len(CLUSTERS)]
    with plegma.Scratch() as scratch:
        given = dict(anchors=anchors, strands=strands, model=model, scratch=scratch, **LIBRARY[name])
        got = call(plegma.clustered_consensus, reads, max_clusters=limits[0], min_freq=limits[1], **given)
        lines = [
            "consensus %s" % call(plegma.consensus, reads, **given),
            "clustered %d,%s %s" % (limits[0], limits[1], got),
            "phased %s" % call(plegma.phased_consensus, reads, labels, **given),
        ]
        for what, keep in (("first", [0]), ("second", [1]), ("none", [])) if c % 5 == 0 else ():
            haplotypes = [h if h in keep else -1 for h in labels]
            lines.append("phased, %s %s" % (what, call(plegma.phased_consensus, reads, haplotypes, **given)))
        if c % 5 == 0:
            given["anchors"] = ["inside"] * len(reads)
            lines.append("consensus, inside %s" % call(plegma.consensus, reads, **given))
            lines.append("clustered, inside %s" % call(plegma.clustered_consensus, reads, **given))
            lines.append("phased, inside %s" % call(plegma.phased_consensus, reads, labels, **given))
    return "".join("%s %s\n" % (head, line) for line in lines)


def library_capi(f, reads, haplotypes):
    """The C API called as no wrapper calls it, a line per call: null and out-of-range arguments, options of other
    sizes, the calls without a scratch, the batch calls' refusals, a result read past its end, a model's errors."""
    lib, c = plegma._lib, ctypes
    n, seqs, lens, _, _ = plegma._Reads(reads, None, None, None, {}, "capi").head()
    haps = plegma._int32s(haplotypes, "haplotype")

    def held(result, count=n):
        if not result:
            return "nothing"
        try:
            return shown(plegma.Clustered(result, count))
        except plegma.Error as e:
            return "Error: %s" % e
        finally:
            lib.plegma_result_free(result)

    def sized(room, **fields):
        options = plegma._Options()
        lib.plegma_options_init_sized(c.byref(options), room)
        for name, value in fields.items():
            setattr(options, name, value)
        return options

    def fields(options):
        return " ".join("%s=%r" % (name, getattr(options, name)) for name, _ in plegma._Options._fields_)

    def lengths(*values):
        return (c.c_size_t * len(values))(*[v % 2**64 for v in values])

    consensus, clustered, phased = lib.plegma_consensus, lib.plegma_clustered_consensus, lib.plegma_phased_consensus
    fives = plegma._int32s([5] * n, "five")
    f.write("version %s\n" % plegma.version())
    f.write("consensus, no options: %s\n" % held(consensus(n, seqs, lens, None, None, None, None)))
    f.write("clustered, no options: %s\n" % held(clustered(n, seqs, lens, None, None, None, None, 2, 0.25)))
    f.write("phased, no options: %s\n" % held(phased(n, seqs, lens, None, None, haps, None, None)))
    f.write("phased, no haplotypes: %s\n" % held(phased(n, seqs, lens, None, None, None, None, None)))
    f.write("phased, haplotype 5: %s\n" % held(phased(n, seqs, lens, None, None, fives, None, None)))
    f.write("clustered, max_clusters 0: %s\n" % held(clustered(n, seqs, lens, None, None, None, None, 0, 0.25)))
    f.write("clustered, min_freq 2: %s\n" % held(clustered(n, seqs, lens, None, None, None, None, 2, 2.0)))
    f.write("clustered, min_freq nan: %s\n" % held(clustered(n, seqs, lens, None, None, None, None, 2, float("nan"))))
    f.write("no reads: %s\n" % held(consensus(0, None, None, None, None, None, None), 0))
    f.write("no reads, clustered: %s\n" % held(clustered(0, None, None, None, None, None, None, 2, 0.25), 0))
    f.write("no reads, phased: %s\n" % held(phased(0, None, None, None, None, None, None, None), 0))
    f.write("no sequences: %s\n" % held(consensus(n, None, lens, None, None, None, None)))
    f.write("no lengths: %s\n" % held(consensus(n, seqs, None, None, None, None, None)))
    f.write("count -1: %s\n" % held(consensus(2**64 - 1, seqs, lens, None, None, None, None)))
    f.write("count 2^40: %s\n" % held(clustered(2**40, seqs, lens, None, None, None, None, 2, 0.25)))
    f.write("length -1: %s\n" % held(consensus(1, seqs, lengths(-1), None, None, None, None), 1))
    f.write("length 2^40: %s\n" % held(phased(1, seqs, lengths(2**40), None, None, haps, None, None), 1))
    f.write("a null read: %s\n" % held(consensus(1, (c.c_char_p * 1)(None), lengths(3), None, None, None, None), 1))
    f.write("an empty read: %s\n" % held(consensus(1, (c.c_char_p * 1)(None), lengths(0), None, None, None, None), 1))
    f.write("anchor 5: %s\n" % held(consensus(n, seqs, lens, fives, None, None, None)))
    f.write("strand 5: %s\n" % held(consensus(n, seqs, lens, None, fives, None, None)))
    legacy = plegma._Options()
    lib.plegma_options_init(None)
    lib.plegma_options_init_sized(None, 72)
    lib.plegma_options_init(c.byref(legacy))
    got = held(consensus(n, seqs, lens, None, None, None, c.byref(legacy)))
    f.write("options, plegma_options_init: %s: %s\n" % (fields(legacy), got))
    for size in (0, 2, 4, 20, 48, 64, 68, 72, 100):
        options = sized(size)
        got = held(consensus(n, seqs, lens, None, None, None, c.byref(options)))
        f.write("options of %d bytes: %s: %s\n" % (size, fields(options), got))
    for size in (3, 4097):
        got = held(clustered(n, seqs, lens, None, None, None, c.byref(sized(72, size=size)), 2, 0.25))
        f.write("options, size %d: %s\n" % (size, got))
    for name, value in (
        ("polish_rounds", -1),
        ("likely_rounds", -1),
        ("min_cover", 0),
        ("match", -1),
        ("gap_extend1", 0),
        ("gap_extend2", 9),
        ("band_f", -1.0),
        ("band_f", float("inf")),
        ("noise_run", -1),
        ("two_lengths_db", float("nan")),
        ("threads", 0),
        ("batch_size", 0),
    ):
        got = held(phased(n, seqs, lens, None, None, haps, None, c.byref(sized(72, **{name: value}))))
        f.write("options, %s %r: %s\n" % (name, value, got))
    # The batch calls: nothing to do, nowhere to write, no loci, options refused, one locus of the two refused.
    locus = plegma._Locus
    loci = (locus * 2)(locus(n, seqs, lens, None, None, None), locus(n, None, lens, None, None, None))
    whole = (locus * 2)(locus(n, seqs, lens, None, None, haps), locus(0, None, None, None, None, None))
    raw = (c.c_void_p * 2)()

    def batch(what, function, *args):
        function(*args)
        f.write("batch, %s: %s\n" % (what, [held(raw[i]) for i in range(2)]))
        raw[0] = raw[1] = None

    batch("of 0", lib.plegma_consensus_batch, 0, loci, None, None, raw)
    batch("of -1", lib.plegma_consensus_batch, 2**64 - 1, loci, None, None, raw)
    batch("no results", lib.plegma_consensus_batch, 2, loci, None, None, None)
    batch("no loci", lib.plegma_consensus_batch, 2, None, None, None, raw)
    batch("options of 0 bytes", lib.plegma_consensus_batch, 2, loci, None, c.byref(sized(0)), raw)
    batch("consensus", lib.plegma_consensus_batch, 2, loci, None, None, raw)
    batch("clustered", lib.plegma_clustered_consensus_batch, 2, loci, None, None, 2, 0.25, raw)
    batch("clustered, max_clusters 0", lib.plegma_clustered_consensus_batch, 2, loci, None, None, 0, 0.25, raw)
    batch("phased, no haplotypes", lib.plegma_phased_consensus_batch, 2, loci, None, None, raw)
    batch("phased, 4 threads", lib.plegma_phased_consensus_batch, 2, whole, None, c.byref(sized(72, threads=4)), raw)
    # A result's accessors: no result, a part or a read past the end, nowhere to write.
    result = clustered(n, seqs, lens, None, None, None, None, 2, 0.25)
    empty = consensus(0, None, None, None, None, None, None)
    ids, length, placement = c.POINTER(c.c_int32)(), c.c_size_t(7), plegma._Placement()
    for r, name in ((None, "no result"), (result, "a result"), (empty, "an empty result")):
        f.write("%s: parts %d, error %r\n" % (name, lib.plegma_result_parts(r), lib.plegma_result_error(r)))
        for part in (0, 1, 99, 2**64 - 1):
            got = lib.plegma_result_members(r, part, c.byref(ids))
            uncounted = lib.plegma_result_members(r, part, None)
            f.write("%s: members of %d: %d %r, %d\n" % (name, part, got, ids[:got] if ids else None, uncounted))
            data = lib.plegma_result_sequence(r, part, c.byref(length))
            text = c.string_at(data, length.value) if data else None
            unsized = bool(lib.plegma_result_sequence(r, part, None))
            f.write("%s: sequence %d: %r, %d letters, %r\n" % (name, part, text, length.value, unsized))
            cigar = lib.plegma_result_cigar(r, part, c.byref(placement))
            unplaced = lib.plegma_result_cigar(r, part, None)
            placed = (placement.cluster, placement.read_end)
            f.write("%s: read %d: %r %r, %r\n" % (name, part, cigar, placed, unplaced))
        lib.plegma_result_free(r)
    # A model: no path, no file, no text, no room for the message; freeing nothing.
    error = c.create_string_buffer(64)
    for what, load in (
        ("load, no path", lambda: lib.plegma_model_load(None, error, 64)),
        ("load, no file", lambda: lib.plegma_model_load(b"inputs/missing.csv", error, 64)),
        ("load, 12 bytes for the message", lambda: lib.plegma_model_load(b"inputs/missing.csv", error, 12)),
        ("load, no message", lambda: lib.plegma_model_load(None, None, 64)),
        ("load, 0 bytes for the message", lambda: lib.plegma_model_load(None, error, 0)),
        ("parse, no text", lambda: lib.plegma_model_parse(None, 5, error, 64)),
        ("parse, no text of length 0", lambda: lib.plegma_model_parse(None, 0, error, 64)),
        ("parse, length -1", lambda: lib.plegma_model_parse(b"x", 2**64 - 1, error, 64)),
    ):
        error.value = b"unwritten"
        f.write("model %s: %r %r\n" % (what, bool(load()), error.value))
    lib.plegma_model_free(None)
    lib.plegma_scratch_free(None)


def traced(path, jobs):
    """`library_set` of each of `jobs` with every trace topic on and the process's standard error in the file `path`
    meanwhile: each job's lines under its name."""
    sys.stderr.flush()
    saved, to = os.dup(2), os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    os.dup2(to, 2)
    os.environ["PLEGMA_TRACE"] = "all"
    try:
        for job in jobs:
            os.write(2, ("# %s\n" % job[0]).encode())
            library_set(job)
    finally:
        del os.environ["PLEGMA_TRACE"]
        ctypes.CDLL(None).fflush(None)
        os.dup2(saved, 2)
        os.close(saved)
        os.close(to)


def main():
    global plegma
    binary, library, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
    cases = int(sys.argv[4]) if len(sys.argv) > 4 else 60
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 11
    rng = random.Random(seed)
    more = random.Random(seed + 1)  # for the inputs added since: `rng`'s draws stay as they were
    model_path = os.path.abspath(sys.argv[6]) if len(sys.argv) > 6 else None
    os.environ["PLEGMA_LIBRARY"] = library
    os.environ.pop("PLEGMA_TRACE", None)
    import plegma

    real = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests", "data", "hg00512_drb1")
    real = os.path.join(real, "reads.fa")
    inputs = "inputs"
    os.makedirs(os.path.join(out, inputs), exist_ok=True)
    os.chdir(out)  # every path written, or named in an output, is relative to it
    jobs = []
    library_cases = []
    spanning, one_sided = None, None
    for c in range(cases):
        kind, seqs = fuzz.make_case(rng)
        fasta = os.path.join(inputs, "case%d.fa" % c)
        with open(fasta, "w") as f:
            for name, s in seqs:
                f.write(">%s strand=%d\n%s\n" % (name, rng.randint(0, 1), s))
        flanks = os.path.join(inputs, "flanks%d.fa" % c)
        with open(flanks, "w") as f:
            for side in ("left", "right"):
                f.write(">%s\n%s\n" % (side, "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 300)))))
        for name, opts in POA.items():
            for result in ("0", "1", "4"):
                jobs.append(([binary, "poa"] + opts + ["-r", result, fasta], "poa_%d_%s_r%s" % (c, name, result)))
        if model_path:
            jobs.append(([binary, "poa", "-N", "-H", model_path, fasta], "poa_%d_H" % c))
        for name, opts in REF.items():
            opts = [x for o in opts for x in ([o, flanks] if o == "-F" else [o])]
            jobs.append(([binary, "ref"] + opts + ["-r", "2", fasta], "ref_%d_%s" % (c, name)))
        anchors = [w.split("=")[1] for name, _ in seqs for w in name.split()[1:] if w.startswith("anchor=")]
        library_cases.append(([s for _, s in seqs], anchors if len(anchors) == len(seqs) else None))
        if kind == "anchored" and one_sided is None and "both" not in anchors:
            one_sided = fasta
        if kind == "reads" and spanning is None and len(seqs) > 2 and len(seqs[0][1]) > 100:
            spanning = fasta
        # The further options: all on every fourth case, on the others those their kind is for.
        for name in POA_MORE if c % 4 == 0 else {"anchored": ["c1", "c9"], "strand": ["sN", "sb4"]}.get(kind, []):
            job = ([binary, "poa", "-r", "2"] + POA_MORE[name] + [fasta], "poa_%d_%s" % (c, name))
            jobs.append(job + ("",) if name == "v" else job)
        if model_path and kind == "strand":
            jobs.append(([binary, "poa", "-r", "2", "-s", "-H", model_path, fasta], "poa_%d_sH" % c))
            jobs.append(([binary, "poa", "-r", "2", "-s", "-d", "2", "-H", model_path, fasta], "poa_%d_sd2H" % c))
        if c % 4:
            continue
        # The traced runs, the records in other formats and after a starting MSA.
        for name, opts in REF_MORE.items():
            opts = [x for o in opts for x in ([o, flanks] if o == "-F" else [o])]
            jobs.append(([binary, "ref", "-r", "2"] + opts + [fasta], "ref_%d_%s" % (c, name)))
        for name, opts in TRACED.items():
            jobs.append(([binary] + opts + ["-r", "2", fasta], "trace_%d_%s" % (c, name), "all"))
        jobs.append(([binary, "ref", "-r", "1", "-F", flanks, fasta], "trace_%d_F" % c, "reference,pins"))
        if model_path:
            jobs.append(([binary, "poa", "-H", model_path, fasta], "trace_%d_H" % c, "polish"))
        text = open(fasta).read()
        with open(fasta + ".crlf", "w", newline="") as f:
            f.write(text.replace("\n", "\r\n"))
        with open(fasta + ".gz", "wb") as f:
            with gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as z:
                z.write(text.encode())
        with open(fasta + ".fq", "w") as f:
            for name, s in seqs:
                f.write("@%s strand=1\n%s\n+\n%s\n\n" % (name, s, "@" * len(s)))
        for suffix in ("crlf", "gz", "fq"):
            jobs.append(([binary, "poa", "-r", "2", "%s.%s" % (fasta, suffix)], "poa_%d_%s" % (c, suffix)))
        # A starting MSA: rows of the first record's letters, some changed, some gaps (a column may be all gaps).
        msa = os.path.join(inputs, "msa%d.fa" % c)
        with open(msa, "w") as f:
            for row in range(more.randint(1, 4)):
                changed = [more.choice("ACGTn-") if more.random() < 0.2 else x for x in seqs[0][1]]
                f.write(">row%d\n%s\n" % (row, "".join(changed)))
        started = {"i": [], "iN": ["-N", "-r", "4"], "id2": ["-d", "2", "-q", "0.1"], "ia1": ["-a", "1", "-P", "0,0"]}
        for name, opts in started.items():
            jobs.append(([binary, "poa", "-r", "2", "-i", msa] + opts + [fasta], "poa_%d_%s" % (c, name)))
    # A real local assembly (HG00512 HLA-DRB1, ONT reads anchored at both ends, one or the other).
    real_options = {"default": [], "N": ["-N"], "d2": ["-d", "2"], "t4": ["-t", "4", "--batch", "4"]}
    if model_path:
        real_options["NH"] = ["-N", "-H", model_path]
    for name, opts in real_options.items():
        jobs.append(([binary, "poa"] + opts + ["-r", "2", real], "drb1_%s" % name))
    jobs.append(([binary, "poa", "-r", "0", real], "trace_drb1", "all"))
    # The diploid sets and the local assemblies as the command takes them: a read's anchor and strand in its header.
    diploids = [diploid(rng) for c in range(cases)]
    assemblies = [assembly(more) for c in range(cases)]
    for c in range(0, cases, 4):
        reads = diploids[c][0]
        both = (reads, ["both"] * len(reads), [more.choice([0, 1, None]) for _ in reads])
        for kind, (reads, anchors, strands) in (("dip", both), ("asm", assemblies[c][:3])):
            fasta = os.path.join(inputs, "%s%d.fa" % (kind, c))
            with open(fasta, "w") as f:
                for r in range(len(reads)):
                    if anchors[r] != "inside":
                        strand = "" if strands[r] is None else " strand=%d" % strands[r]
                        f.write(">r%d anchor=%s%s\n%s\n" % (r, anchors[r], strand, reads[r]))
            for name, opts in SETS.items():
                jobs.append(([binary, "poa", "-r", "2"] + opts + [fasta], "%s_%d_%s" % (kind, c, name)))
            if model_path:
                jobs.append(([binary, "poa", "-r", "2", "-d", "2", "-H", model_path, fasta], "%s_%d_d2H" % (kind, c)))
            if model_path and c % 8 == 0:
                jobs.append(([binary, "poa", "-H", model_path, fasta], "trace_%s_%d_H" % (kind, c), "all"))
            jobs.append(([binary, "poa", fasta], "trace_%s_%d" % (kind, c), "all"))
            jobs.append(([binary, "poa", "-d", "2", "-N", fasta], "trace_%s_%d_d2" % (kind, c), "clustered,poa"))
    # References a stretch of which the other sequences replace with their own (`plegma ref`'s fallback costs).
    for c in range(0, cases, 20):
        left, right = letters(more, 300), letters(more, 300)
        fasta = os.path.join(inputs, "swap%d.fa" % c)
        with open(fasta, "w") as f:
            for r in range(more.randint(2, 7)):
                s = left + letters(more, more.choice([60, 400])) + right
                f.write(">s%d\n%s\n" % (r, fuzz.mutate(more, s, 0.01)))
        for name, opts in (("default", []), ("t3", ["-t", "3"])):
            jobs.append(([binary, "ref", "-r", "2"] + opts + [fasta], "swap_%d_%s" % (c, name)))
        jobs.append(([binary, "ref", "-r", "0", fasta], "trace_swap_%d" % c, "all"))
    # Long sequences rearranged, pinned between flanks and to the POA's consensus; one of them long enough, and its
    # two arrays' seeds common enough, for the commonest to be left out.
    for name, most in [("long%d" % c, 4000) for c in range(0, cases, 50)] + [("huge", 40000)]:
        fasta, flanks = os.path.join(inputs, name + ".fa"), os.path.join(inputs, name + "_flanks.fa")
        seqs = rearranged(more, most, [7, 11] if name == "huge" else [more.choice([20, 35, 60])])
        with open(fasta, "w") as f:
            f.write("".join(">s%d\n%s\n" % (r, s) for r, s in enumerate(seqs)))
        with open(flanks, "w") as f:
            f.write(">left\n%s\n>right\n%s\n" % (letters(more, more.randint(0, 2000)), letters(more, 500)))
        pinned = {"F": ["ref", "-F", flanks], "Ft3": ["ref", "-F", flanks, "-t", "3"], "poa": ["poa", "-t", "4"]}
        for kind, opts in pinned.items():
            jobs.append(([binary] + opts + ["-r", "2", fasta], "%s_%s" % (name, kind)))
        jobs.append(([binary, "ref", "-F", flanks, fasta], "trace_%s_F" % name, "pins,reference"))
        jobs.append(([binary, "poa", fasta], "trace_%s" % name, "poa,pins"))
    # Lists of files (-l; one with a file missing) and -o.
    listed = [os.path.join(inputs, "case%d.fa" % c) for c in range(min(cases, 12))]
    with open(os.path.join(inputs, "list.txt"), "w") as f:
        f.write("".join(" %s \n\n" % name for name in listed))
    with open(os.path.join(inputs, "list_missing.txt"), "w") as f:
        f.write("\n".join(listed[:2] + [os.path.join(inputs, "missing.fa")] + listed[2:]))
    # Inputs empty, of one empty record, with a header after a space; a ragged MSA; an MSA whose rows are a cluster
    # of their own beside the reads'; a record without letters among others (a sequence, the reference, a read
    # fixed at either anchor: the library is given these too); flanks.
    row = letters(more, 300)
    one_side = [("right", row[60 * i :]) for i in range(4)] + [("left", row[: 250 - 40 * i]) for i in range(4)]
    one_side += [("right", ""), ("left", "")]
    gapped = [row, row, "", row[:100] + row[130:]]
    texts = {
        "empty.fa": "",
        "blank.fa": ">blank\n\n",
        "spaced.fa": " >a anchor=left strand=1\n%s\n>b\n%s\n" % (row[:40], row),
        "ragged.fa": ">a\nACGT-A\n>b\nACG\n",
        "rows.fa": ">a\n%s\n>b\n%s\n" % (row, row),
        "others.fa": ">s0\n%s\n" % (row[:20] + row[20:24].translate(fuzz.COMP) + row[24:]) * 3,
        "gone.fa": "".join(">s%d\n%s\n" % (r, s) for r, s in enumerate(gapped)),
        "noref.fa": ">ref\n\n>s\n%s\n>t\n%s\n" % (row, row[:50]),
        "sides.fa": "".join(">r%d anchor=%s\n%s\n" % ((r,) + pair) for r, pair in enumerate(one_side)),
        "rights.fa": "".join(">r anchor=%s\n%s\n" % pair for pair in one_side if pair[0] == "right"),
        "ends.fa": ">left\n%s\n>right\n%s\n" % (letters(more, 200), letters(more, 200)),
    }
    for name, text in texts.items():
        with open(os.path.join(inputs, name), "w") as f:
            f.write(text)
    lists = {
        "poa": ["poa"],
        "poa_t4": ["poa", "-t", "4", "-N"],
        "poa_d2_t3": ["poa", "-d", "2", "-t", "3"],
        "ref_t4": ["ref", "-t", "4"],
        "poa_o": ["poa", "-t", "2", "-o", "list_poa_o.out"],
        "ref_o": ["ref", "-o", "list_ref_o.out"],
    }
    for name, opts in lists.items():
        jobs.append(([binary] + opts + ["-r", "2", "-l", os.path.join(inputs, "list.txt")], "list_" + name))
    for args in CLI:
        named = [{"IN": spanning or listed[0], "ONE": one_sided or listed[0]}.get(a, a) for a in args]
        jobs.append(([binary] + named, "cli_" + re.sub(r"[^-.,A-Za-z0-9]+", "_", " ".join(args) or "no arguments")))
    for topics in ("1", "poa", "pins", "polish", "clustered,phased", "reference , poa", "none,,all"):
        name = "trace_topics_" + re.sub(r"\W+", "_", topics)
        jobs.append(([binary, "poa", "-d", "2", spanning or listed[0]], name, topics))
    with ThreadPoolExecutor(max_workers=os.cpu_count()) as pool:
        list(pool.map(lambda job: run(*job), jobs))

    model = plegma.Model.load(model_path) if model_path else None
    with open("library", "w") as f:
        for c, (reads, anchors) in enumerate(library_cases):
            for pinned in (False, True):
                for threads, batch in ((1, 1), (4, 1), (1, 4), (4, 4)):
                    try:
                        got = plegma.consensus(reads, anchors=anchors, pinned=pinned, threads=threads, batch_size=batch)
                    except plegma.Error as e:
                        got = "error " + str(e)
                    f.write("consensus %d pinned=%s batch=%d threads=%d %r\n" % (c, pinned, batch, threads, got))
                if model:
                    strands = [i % 2 for i in range(len(reads))]
                    got = plegma.consensus(reads, anchors=anchors, strands=strands, model=model, pinned=pinned)
                    f.write("consensus %d H pinned=%s %r\n" % (c, pinned, got))
        for c in range(cases):
            reads, labels = diploids[c]
            for m in [None, model] if model else [None]:
                tag = "H" if m else "-"
                for threads in (1, 4):
                    two = plegma.clustered_consensus(reads, model=m, pinned=False, threads=threads)
                    f.write("clustered %d %s %d %r %r %r\n" % (c, tag, threads, two.consensus, two.members, two.placements))
                    two = plegma.phased_consensus(reads, labels, model=m, pinned=False, threads=threads)
                    f.write("phased %d %s %d %r %r %r\n" % (c, tag, threads, two.consensus, two.members, two.placements))
    # The library's other arguments: each local assembly and each diploid set with one model and one of LIBRARY's
    # sets in turn (those without threads several at a time), REACH's, some assemblies in batches, a model's parsing.
    models = [("-", None), ("h", plegma.Model.parse(tiny_model()))] + ([("H", model)] if model else [])
    names = list(LIBRARY)
    sets = []
    for c in range(cases):
        tag, m = models[c % len(models)]
        name = names[c % len(names)]
        sets.append(("assembly %d %s %s" % (c, tag, name), c, assemblies[c], m, name))
    for c, (reads, labels) in enumerate(diploids):
        tag, m = models[c % len(models)]
        name = names[c // len(models) % len(names)]
        given = (reads, None, [i % 3 for i in range(len(reads))], labels)
        sets.append(("diploid %d %s %s" % (c, tag, name), c, given, m, name))
    given = ([s for _, s in one_side], [side for side, _ in one_side], None, [r % 3 - 1 for r in range(len(one_side))])
    sets.append(("one side, empty reads", 0, given, None, "default"))
    sets.append(("spanning, an empty read", 0, (gapped, None, None, [0, 0, -1, 1]), None, "wide"))
    for seed, c, tag, name in REACH:
        if tag in dict(models):
            given = assembly(random.Random(seed))
            sets.append(("reach %d %s %s" % (seed, tag, name), c, given, dict(models)[tag], name))
    with open("library_more", "w") as f:
        alone = [job for job in sets if "threads" not in LIBRARY[job[4]]]
        with ThreadPoolExecutor(max_workers=os.cpu_count()) as pool:
            texts = dict(zip([job[0] for job in alone], pool.map(library_set, alone)))
        for job in sets:
            f.write(texts.get(job[0]) or library_set(job))
        for start in range(0, cases, 16):
            reads, anchors, strands, labels = zip(*assemblies[start : start + 3])
            tag, m = models[start // 16 % len(models)]
            given = dict(anchors_batch=anchors, strands_batch=strands, model=m, threads=1 + start // 16 % 4)
            head = "%d %s %d" % (start, tag, given["threads"])
            f.write("consensus_batch %s %s\n" % (head, call(plegma.consensus_batch, reads, **given)))
            got = call(plegma.clustered_consensus_batch, reads, max_clusters=3, min_freq=0.2, **given)
            f.write("clustered_batch %s %s\n" % (head, got))
            f.write("phased_batch %s %s\n" % (head, call(plegma.phased_consensus_batch, reads, labels, **given)))
        texts = [tiny_model([line]) for line in MODEL_LINES] + MODEL_TEXTS + [tiny_model(bases="ACG")]
        for k, text in enumerate(texts):
            f.write("model %d %s\n" % (k, call(lambda: plegma.Model.parse(text) and "parsed")))
        f.write("model file %s\n" % call(lambda: plegma.Model.load(os.path.join(inputs, "missing.csv")) and "loaded"))
    with open("library_capi", "w") as f:
        library_capi(f, diploids[0][0], [i % 2 for i in range(len(diploids[0][0]))])
    # The library's trace: one thread, a call at a time, of every twentieth of those sets.
    traced("library_trace", [job[:4] + ("default",) for job in sets[6::20]])
    print("%d command runs, %d library cases written to %s" % (len(jobs), cases, out))


if __name__ == "__main__":
    main()
