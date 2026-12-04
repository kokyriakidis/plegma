"""aardvark_cases.py ROOT CHROM FLANK OUT: every captured case of CHROM (ROOT/CHROM/runall.tsv, `region_cases MODEL -
--consensus` over ROOT/CHROM/named.fa) scored by Aardvark against the truth as tests/score_regions.py scores the
repository's cases, and the scoring data it needs per case, as tests/data/regions holds it.

A case's window is its region with FLANK letters each side, widened to hold every truth indel that can slide into the
region. The truth is GIAB HG002 Q100 v5.0q on CHM13: the small-variant file, and the SV file's records of 50 letters
or more that no small-variant record overlaps (the SV file repeats some, split where the small-variant file keeps one
multi-allelic record), within the union of the two files' benchmark BEDs (the small-variant BED leaves a gap around
each SV: chr19:44182405-44182507 around a 293-letter insertion).

Writes OUT/windows.fa.gz and OUT/truth.tsv.gz (score_regions.py's format), and OUT/cases.tsv: name, errors (-1 where
plegma made no consensus, -2 where Aardvark compared nothing), 1 where the region lies wholly inside the benchmark (else no truth judges it), and the
errors with every candidate the case's own (above the errors where the consensus lacks a truth record that may be
its own: a miss the least of score_regions hides, or one a neighbour's call covers)."""

import bisect
import gzip
import importlib.util
import os
import subprocess
import sys

B = os.path.expanduser("~/micromamba/envs/bench-phasers/bin")
# Aardvark v1.2.0 (v1.0.0 silently drops alleles over 10,000 letters: chr19:7442632-7451822 scored 18,781 for a
# right consensus), with bgzip and tabix.
os.environ["PATH"] = os.path.expanduser("~/.local/bin/aardvark-v1.2.0-x86_64-unknown-linux-gnu") + ":" + B + ":" + \
    os.environ["PATH"]
TRUTH = os.path.expanduser("~/Downloads/pgphase-eval-data/truth_chm13/HG002_CHM13v2.0_v5.0q_")
_spec = importlib.util.spec_from_file_location(
    "score_regions", os.path.join(os.path.dirname(__file__), "..", "..", "tests", "score_regions.py"))
score_regions = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(score_regions)


def genome(chrom):
    """CHM13's letters of `chrom` (pgphase's per-chromosome reference), upper case, 1-based through a leading pad."""
    seq = []
    with open(f"/mnt/sdb/pgexp/held/{chrom}/ref.fa") as f:
        next(f)
        for line in f:
            seq.append(line.strip())
    return " " + "".join(seq).upper()


def truth_records(chrom):
    """(pos, ref, alt, gt) of the small-variant file, and the SV file's of 50 letters or more that no small-variant
    record overlaps, position order."""
    out = {}
    for kind, keep in (("smvar", ""), ("stvar", "-i 'abs(strlen(ALT)-strlen(REF))>=50'")):
        text = subprocess.run(f"{B}/bcftools view -r {chrom} {keep} {TRUTH}{kind}.vcf.gz | "
                              f"{B}/bcftools query -f '%POS\\t%REF\\t%ALT\\t[%GT]\\n'", shell=True, check=True,
                              capture_output=True, text=True).stdout
        out[kind] = sorted({(int(p), r.upper(), a.upper(), g) for p, r, a, g in (x.split("\t") for x in text.splitlines())})
    small = out["smvar"]
    ends = [p + len(r) - 1 for p, r, _, _ in small]
    starts = [p for p, _, _, _ in small]
    keep = list(small)
    for p, r, a, g in out["stvar"]:
        k = bisect.bisect_right(starts, p + len(r) - 1)
        if not any(ends[i] >= p for i in range(max(0, k - 50), k)):
            keep.append((p, r, a, g))
    return sorted(keep)


def bench(chrom):
    """The union of the two benchmark BEDs on `chrom`, 0-based half-open, merged."""
    ivs = []
    for kind in ("smvar", "stvar"):
        for line in open(f"{TRUTH}{kind}.benchmark.bed"):
            c, s, e = line.split()[:3]
            if c == chrom:
                ivs.append((int(s), int(e)))
    ivs.sort()
    merged = []
    for s, e in ivs:
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    return merged


def placements(seq, pos, ref, alt):
    """The reference letters an indel's equivalent placements cover, as (lo, hi), 1-based; None for a substitution or
    a complex record. A deletion slides while the letter after it equals its first (or the one before, its last); an
    insertion's point slides while the next letter equals the inserted ones' first, rotating them."""
    k = 0
    while k < min(len(ref), len(alt)) and ref[k] == alt[k]:
        k += 1
    if k == 0 or (len(ref) > k and len(alt) > k):
        return None
    p = pos + k - 1
    if len(ref) > k:
        n = len(ref) - k
        lo, hi = p, p
        while hi + n + 1 < len(seq) and seq[hi + n + 1] == seq[hi + 1]:
            hi += 1
        while lo > 1 and seq[lo] == seq[lo + n]:
            lo -= 1
        return lo + 1, hi + n
    ins = alt[k:]
    lo, hi, r = p, p, ins
    while hi + 1 < len(seq) and seq[hi + 1] == r[0]:
        r = r[1:] + r[0]
        hi += 1
    r = ins
    while lo > 1 and seq[lo] == r[-1]:
        r = r[-1] + r[:-1]
        lo -= 1
    return lo, hi + 1


def main():
    root, chrom, flank, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    os.makedirs(out, exist_ok=True)
    seq = genome(chrom)
    truth = truth_records(chrom)
    tpos = [t[0] for t in truth]
    ivs = bench(chrom)
    istart = [s for s, _ in ivs]
    # Each truth indel's equivalent placements (slid along its repeat), with the record's own extent.
    reach = []
    for p, r, a, g in truth:
        for x in a.split(","):
            got = placements(seq, p, r, x)
            if got:
                reach.append((got[0], got[1], p, p + len(r) - 1))
    reach.sort()
    rstart = [x[0] for x in reach]
    longest = max((x[1] - x[0] for x in reach), default=0)
    names, scored, cases = [], [], []
    with gzip.open(f"{out}/windows.fa.gz", "wt") as wf, gzip.open(f"{out}/truth.tsv.gz", "wt") as tf:
        for line in open(f"{root}/{chrom}/runall.tsv"):
            f = line.rstrip("\n").split("\t")
            name = f[0]
            beg, end = map(int, name.split(":")[1].split(".")[0].split("-"))
            wb, we = beg - flank, end + flank
            for lo, hi, p, last in reach[bisect.bisect_left(rstart, beg - longest):bisect.bisect_right(rstart, end)]:
                if hi >= beg:
                    wb, we = min(wb, p - 1), max(we, last + 1)
            wb, we = max(1, wb), min(len(seq) - 1, we)
            j = bisect.bisect_right(istart, end) - 1
            scored.append(j >= 0 and ivs[j][0] < beg and ivs[j][1] >= end)
            win = []
            i = max(0, bisect.bisect_right(istart, wb) - 1)
            while i < len(ivs) and ivs[i][0] < we:
                s, e = max(ivs[i][0], wb - 1), min(ivs[i][1], we)
                if e > s:
                    win.append((s - wb + 1, e - wb + 1))
                i += 1
            lo, hi = bisect.bisect_left(tpos, wb + 1), bisect.bisect_right(tpos, we - 1)
            recs = [(p - wb + 1, r, a, g) for p, r, a, g in truth[lo:hi] if p + len(r) - 1 < we]
            letters = seq[wb:we + 1]
            rb, re_ = beg - wb + 1, end - wb + 1
            wf.write(f">{name} rb={rb} re={re_} bench={','.join(f'{s}-{e}' for s, e in win)}\n{letters}\n")
            tf.writelines(f"{name}\t{p}\t{r}\t{a}\t{g}\n" for p, r, a, g in recs)
            names.append(name)
            cases.append((letters, rb, re_, win, recs, f[5:5 + int(f[2])]))
    got = score_regions.score(cases, f"{out}/work", 10)
    with open(f"{out}/cases.tsv", "w") as w:
        for name, s, (e, own), c in zip(names, scored, got, cases):
            w.write(f"{name}\t{-1 if not c[5] else e:g}\t{1 if s else 0}\t{-1 if not c[5] else own:g}\n")
    print(f"{chrom}: {len(cases)} cases, {sum(scored)} inside the benchmark, "
          f"{sum(1 for (e, _), s in zip(got, scored) if s and e < 0)} of them not compared")


if __name__ == "__main__":
    main()
