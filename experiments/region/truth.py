"""truth.py CASES CHROM OUT: each captured case (capture.sh) with HG002's two truth haplotypes over its region appended
(`>truth1`, `>truth2`) and its name (`name=CHROM:BEG-END.K`, K counting repeats of a region) added to its header,
written to OUT; a case the truth cannot spell exactly is left out, with the reason counted.

The truth is GIAB's HG002 Q100 v5.0q on CHM13 (phased, from the diploid assembly): small variants and SVs together
(the SV file's records of 50 letters or more; it repeats small variants next to SVs, in their own
representation, so its smaller ones are left to the small-variant file), each haplotype the case's own
reference letters with that haplotype's alleles applied. Left out:
- outside: the region is not inside one interval of each file's benchmark BED;
- missing: a record over the region has no allele on a haplotype (`.`: the assembly has a gap there);
- boundary: a record crosses the region's ends, or inserts at them (an insertion after `end` or before `beg`);
- overlap: two records on one haplotype overlap;
- refmismatch: a record's REF disagrees with the case's reference (a coordinate bug; expected never).
"""

import bisect
import os
import subprocess
import sys
from collections import Counter

TRUTH = os.path.expanduser("~/Downloads/pgphase-eval-data/truth_chm13/HG002_CHM13v2.0_v5.0q_")
BCFTOOLS = os.path.expanduser("~/micromamba/envs/bench-phasers/bin/bcftools")


def records(chrom):
    """Both files' records on `chrom`, deduplicated: (pos, ref, alleles, (a1, a2)) sorted by position; an allele
    index None where the genotype is `.`."""
    seen, out = set(), []
    for kind in ("smvar", "stvar"):
        text = subprocess.run(
            [BCFTOOLS, "query", "-r", chrom, "-f", "%POS\t%REF\t%ALT\t[%GT]\n", TRUTH + kind + ".vcf.gz"],
            check=True, capture_output=True, text=True).stdout
        for line in text.splitlines():
            pos, ref, alt, gt = line.split("\t")
            key = (int(pos), ref.upper(), alt.upper())
            if key in seen:
                continue
            if kind == "stvar" and max(abs(len(a) - len(ref)) for a in alt.split(",")) < 50:
                continue
            seen.add(key)
            a = gt.replace("/", "|").split("|")
            a = [None if x == "." else int(x) for x in a] + [None] * (2 - len(a))
            out.append((int(pos), ref.upper(), [ref.upper()] + alt.upper().split(","), (a[0], a[1])))
    out.sort(key=lambda r: r[0])
    return out


def bed(chrom, kind):
    starts, ends = [], []
    with open(TRUTH + kind + ".benchmark.bed") as f:
        for line in f:
            c, s, e = line.split()[:3]
            if c == chrom:
                starts.append(int(s))
                ends.append(int(e))
    order = sorted(range(len(starts)), key=lambda i: starts[i])
    return [starts[i] for i in order], [ends[i] for i in order]


def inside(iv, beg, end):
    """Whether 1-based [beg, end] lies inside one 0-based half-open interval."""
    starts, ends = iv
    k = bisect.bisect_right(starts, beg - 1) - 1
    return k >= 0 and ends[k] >= end


def spell(case_ref, beg, end, recs):
    """The two haplotypes over [beg, end], or the reason the truth cannot spell them."""
    for pos, ref, alleles, gt in recs:
        last = pos + len(ref) - 1
        if pos < beg or last > end:
            return "boundary"
        if any(len(a) > len(ref) for a in alleles[1:]) and (pos == end or last == end):
            # An insertion at the region's last letter lands after it: which side it belongs to is unclear.
            if any(g is not None and g > 0 and len(alleles[g]) > len(ref) for g in gt):
                return "boundary"
        if case_ref[pos - beg:last - beg + 1] != ref:
            return "refmismatch"
        if any(g is None for g in gt):
            return "missing"
    out = []
    for h in (0, 1):
        seq, at = [], beg
        for pos, ref, alleles, gt in recs:
            g = gt[h]
            if g == 0:
                continue
            if pos < at:
                return "overlap"
            seq.append(case_ref[at - beg:pos - beg])
            seq.append(alleles[g])
            at = pos + len(ref)
        seq.append(case_ref[at - beg:])
        out.append("".join(seq))
    return out


def main():
    cases, chrom, out_dir = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)
    recs = records(chrom)
    positions = [r[0] for r in recs]
    small, large = bed(chrom, "smvar"), bed(chrom, "stvar")
    why = Counter()
    for name in sorted(os.listdir(cases)):
        with open(os.path.join(cases, name)) as f:
            text = f.read()
        header, case_ref = text.split("\n", 2)[:2]
        words = dict(w.split("=", 1) for w in header.split()[1:])
        beg, end = int(words["beg"]), int(words["end"])
        if not (inside(small, beg, end) and inside(large, beg, end)):
            why["outside"] += 1
            continue
        # Every record whose span touches [beg - 1, end + 1]: one starting before `beg` that reaches it crosses.
        lo = bisect.bisect_left(positions, beg - 1 - 100000)
        hi = bisect.bisect_right(positions, end + 1)
        near = [r for r in recs[lo:hi] if r[0] + len(r[1]) - 1 >= beg - 1 and r[0] <= end + 1]
        # A record ending at beg - 1 or starting at end + 1 only touches: it matters only as an insertion there.
        crossing = [r for r in near if r[0] + len(r[1]) - 1 >= beg and r[0] <= end]
        touching = [r for r in near if r not in crossing]
        if any(r[0] + len(r[1]) - 1 == beg - 1 and any(len(a) > len(r[1]) for a in r[2][1:]) for r in touching):
            why["boundary"] += 1
            continue
        got = spell(case_ref, beg, end, crossing)
        if isinstance(got, str):
            why[got] += 1
            continue
        why["scored"] += 1
        case = f"{chrom}:{name[:-3]}"
        body = text.split("\n", 1)[1]
        with open(os.path.join(out_dir, name), "w") as f:
            f.write(f"{header} name={case}\n")
            f.write(body if body.endswith("\n") else body + "\n")
            f.write(f">truth1\n{got[0]}\n>truth2\n{got[1]}\n")
    print(chrom, " ".join(f"{k}={v}" for k, v in sorted(why.items())))


if __name__ == "__main__":
    main()
