"""score_regions.py DATA RESULTS [--write OUT] [--threads N]: the region cases' consensus (RESULTS: `region_cases MODEL -
--consensus --write RESULTS`) scored against the truth by Aardvark (github.com/PacificBiosciences/aardvark, `aardvark
compare`), which compares haplotype sequences, not records: an indel the truth writes at one placement in a repeat and
the reads at another is one variant. Writes the results as `expected.tsv` holds them (name, path, consensus count,
errors, rules) to OUT, and compares them with DATA/expected.tsv: a case with more errors than it had (or none made
where it made some) fails the run (exit 1); fewer are reported. Needs `aardvark`, `bgzip` and `tabix` on PATH (pixi).

DATA (experiments/region/README.md) holds, beside the cases:
- windows.fa.gz: per case `>NAME rb=RB re=RE bench=S-E,...`, the CHM13 letters of a window around its region (the
  region at window positions RB..RE, 1-based; the GIAB benchmark's intervals over the window, 0-based half-open).
- truth.tsv.gz: per case its window's truth records (GIAB HG002 Q100 v5.0q): name, position (window), REF, ALT, GT.

Each case is a contig of its own. The query is plegma's consensus (one record: REF the region's letters, ALT its
consensus sequences) and every truth record of the window outside the region as a perfect call beside it, so its
BASEPAIR errors (false negatives and positives, which Aardvark doubles; halved here) are plegma's. A truth record
outside the region may still be the case's own (`_ownable`): the reads, and so the consensus, can hold it at another
placement inside (chr19:44182604-44182744 holds a 292-letter insertion the truth writes 148 letters before it). Each
case is scored with each subset of those candidates (and records crossing its ends; the nearest MAX_OWN) left out of
the perfect calls, and keeps the least."""

import gzip
import os
import subprocess
import sys

MAX_OWN = 3
GAP = 300


def _alleles(g):
    """The allele index on each haplotype of a GT (a haploid or missing one counts as reference)."""
    out = [int(x) if x.isdigit() else 0 for x in g.replace("/", "|").split("|")[:2]]
    return out + [0] * (2 - len(out))


def _spell(letters, recs, h, lo, hi, skip=None):
    """Haplotype `h`'s letters over window positions lo..hi (1-based) with the truth records wholly inside applied,
    but `skip`; a record overlapping one already applied on that haplotype is passed over."""
    out, at = [], lo
    for t in recs:
        p, r, a, g = t
        k = _alleles(g)[h]
        if t is skip or k == 0 or a.split(",")[k - 1] == "*" or p < at or p + len(r) - 1 > hi:
            continue
        out.append(letters[at - 1:p - 1])
        out.append(a.split(",")[k - 1])
        at = p + len(r)
    out.append(letters[at - 1:hi])
    return "".join(out)


def _ownable(t, recs, letters, rb, re_):
    """Whether truth record `t`, outside the region rb..re_ (window positions), can be the region's own: on each
    haplotype holding it, the truth still begins with the left flank spelled without it (or ends with the right
    one), so the haplotype also reads as the record's letters inside the region (a record that leaves no haplotype
    changed, such as a `*` allele, is none). That is an indel slid along a repeat,
    also where another record of that haplotype makes the repeat (chr21:27254566: a 549-letter insertion the truth
    writes 121 letters before the region slides into it only past a SNP of its haplotype).
    shortcut: one record at a time; two that only move into the region together are not found."""
    left = t[0] < rb
    held = False
    for h in (0, 1):
        whole = _spell(letters, recs, h, 1, len(letters))
        if whole == _spell(letters, recs, h, 1, len(letters), t):
            continue  # not on this haplotype: reference, `*`, or overlapping a record applied before it
        held = True
        if left:
            flank = _spell(letters, recs, h, 1, rb - 1, t)
            other = _spell(letters, recs, h, re_ + 1, len(letters))
            if not whole.startswith(flank) or len(flank) + len(other) > len(whole):
                return False
        else:
            flank = _spell(letters, recs, h, re_ + 1, len(letters), t)
            other = _spell(letters, recs, h, 1, rb - 1)
            if not whole.endswith(flank) or len(flank) + len(other) > len(whole):
                return False
    return held


def _check():
    """_ownable on small windows: an insertion slides along ACAC into the region (and not past its end); one blocked
    by a SNP on the reference slides on the haplotype holding the SNP, not on the other."""
    i = (2, "G", "GAC", "1|1")
    assert _ownable(i, [i], "GGACACACACTTGG", 9, 10) and not _ownable(i, [i], "GGACACACACTTGG", 12, 13)
    snp, i1, i2 = (6, "G", "C", "1|0"), (2, "G", "GAC", "1|0"), (2, "G", "GAC", "0|1")
    assert _ownable(i1, [i1, snp], "GGACAGACACTTGG", 9, 10) and not _ownable(i2, [i2, snp], "GGACAGACACTTGG", 9, 10)
    star = (12, "T", "C,*", "1|2")
    assert not _ownable(star, [star], "GGACACACACTTGG", 3, 4)


def _sh(cmd):
    subprocess.run(cmd, shell=True, check=True)


def score(cases, out, threads):
    """Each case's errors: `cases` is a list of (letters, rb, re, bench, recs, consensus), recs (position, REF, ALT,
    GT) in window positions and position order. Returns, per case, (errors, errors with every candidate its own),
    errors -2 where Aardvark compared nothing though the case has a consensus record."""
    _check()
    os.makedirs(out, exist_ok=True)
    with open(f"{out}/windows.fa", "w") as f:
        for k, c in enumerate(cases):
            f.write(f">c{k}\n{c[0]}\n")
    head = "##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID=c{k},length={len(c[0])}>\n" for k, c in enumerate(cases)) + \
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n' \
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"

    def write_vcf(path, recs):
        with open(path, "w") as f:
            f.write(head)
            for k, p, r, a, g in recs:
                f.write(f"c{k}\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t{g}\n")
        _sh(f"bgzip -f {path} && tabix -f {path}.gz")

    write_vcf(f"{out}/truth.vcf", [(k,) + t for k, c in enumerate(cases) for t in c[4]])
    query, cand, outside = {}, {}, {}
    for k, (letters, rb, re_, _, recs, cons) in enumerate(cases):
        assert rb >= 2 or re_ < len(letters), "a region needs a letter beside it, for its record's anchor"
        region = letters[rb - 1:re_]
        alts, gt = [], []
        for s in (cons + cons)[:2] if cons else []:
            if s == region:
                gt.append("0")
                continue
            if s not in alts:
                alts.append(s)
            gt.append(str(alts.index(s) + 1))
        if alts and rb >= 2:
            a = letters[rb - 2]
            query[k] = (k, rb - 1, a + region, ",".join(a + x for x in alts), "|".join(gt))
        elif alts:  # a region at the sequence's start: anchored on the letter after it, as VCF does at position 1
            a = letters[re_]
            query[k] = (k, rb, region + a, ",".join(x + a for x in alts), "|".join(gt))
        outside[k] = [t for t in recs if not (t[0] >= rb and t[0] + len(t[1]) - 1 <= re_)]
        near = []
        for t in outside[k]:
            last = t[0] + len(t[1]) - 1
            if (last >= rb and t[0] <= re_) or _ownable(t, recs, letters, rb, re_):
                near.append((min(abs(t[0] - rb), abs(t[0] - re_)), t))
        cand[k] = [t for _, t in sorted(near)[:MAX_OWN]]
    runs = []
    for subset in range(1 << MAX_OWN):
        need = subset.bit_length()
        members = [k for k in range(len(cases)) if len(cand[k]) >= need]
        if not members:
            continue
        recs = []
        for k in members:
            if k in query:
                recs.append(query[k])
            left_out = {cand[k][b] for b in range(need) if subset >> b & 1}
            recs.extend((k,) + t for t in outside[k] if t not in left_out)
        tag = f"{out}/s{subset}"
        write_vcf(f"{tag}.vcf", sorted(recs, key=lambda x: (x[0], x[1])))
        with open(f"{tag}.bed", "w") as f:
            for k in members:
                f.writelines(f"c{k}\t{s}\t{e}\n" for s, e in cases[k][3])
        runs.append((subset, tag, subprocess.Popen(
            f"rm -rf {tag}_out {tag}_debug; aardvark compare --threads {threads} -r {out}/windows.fa "
            f"-t {out}/truth.vcf.gz -q {tag}.vcf.gz -b {tag}.bed -o {tag}_out --output-debug {tag}_debug "
            f"--min-variant-gap {GAP} > {tag}.log 2>&1", shell=True)))
    best, own = {}, {}
    for subset, tag, run in runs:  # the subsets at once: a few large windows hold each one up
        if run.wait():
            raise RuntimeError(f"aardvark failed: {tag}.log")
        errors = {}
        for line in gzip.open(f"{tag}_debug/region_summary.tsv.gz", "rt"):
            f = line.rstrip("\n").split("\t")
            if f[2] != "BASEPAIR" or not f[0].isdigit():
                continue
            k = int(f[1].split(":")[0][1:])
            errors[k] = errors.get(k, 0) + (int(f[5]) + int(f[8])) / 2
        for k, e in errors.items():
            best[k] = min(best.get(k, e), e)
            if subset == (1 << len(cand[k])) - 1:
                own[k] = e
    got = []
    for k in range(len(cases)):
        e = best.get(k, -2 if k in query else 0)
        got.append((e, own.get(k, e) if cand[k] else e))
    return got


def windows(path):
    """windows.fa.gz: name -> (letters, rb, re, bench intervals)."""
    out, name = {}, None
    for line in gzip.open(path, "rt"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            w = line[1:].split()
            name = w[0]
            words = dict(x.split("=", 1) for x in w[1:])
            bench = [tuple(map(int, iv.split("-"))) for iv in words["bench"].split(",") if iv]
            out[name] = ["", int(words["rb"]), int(words["re"]), bench]
        else:
            out[name][0] += line
    return out


def truth(path):
    """truth.tsv.gz: name -> [(position, REF, ALT, GT)] in position order."""
    out = {}
    for line in gzip.open(path, "rt"):
        n, p, r, a, g = line.rstrip("\n").split("\t")
        out.setdefault(n, []).append((int(p), r, a, g))
    for v in out.values():
        v.sort()
    return out


def main():
    data, results = sys.argv[1], sys.argv[2]
    write = sys.argv[sys.argv.index("--write") + 1] if "--write" in sys.argv else None
    threads = int(sys.argv[sys.argv.index("--threads") + 1]) if "--threads" in sys.argv else os.cpu_count()
    win, recs = windows(f"{data}/windows.fa.gz"), truth(f"{data}/truth.tsv.gz")
    rows, cases = [], []
    for line in open(results):
        f = line.rstrip("\n").split("\t")
        n = int(f[2])
        letters, rb, re_, bench = win[f[0]]
        rows.append(f)
        cases.append((letters, rb, re_, bench, recs.get(f[0], []), f[5:5 + n]))
    work = os.path.join(os.path.dirname(os.path.abspath(results)), "score_regions")
    got = score(cases, work, threads)
    table = [f"{f[0]}\t{f[1]}\t{f[2]}\t{-1 if int(f[2]) == 0 else e:g}\t{f[4]}" for f, (e, _) in zip(rows, got)]
    if write:
        with open(write, "w") as w:
            w.writelines(t + "\n" for t in table)
    errors = [float(t.split("\t")[3]) for t in table]
    print(f"{len(table)} cases: {sum(1 for e in errors if e == 0)} exact, {sum(1 for e in errors if e == -1)} "
          f"without a consensus, {sum(e for e in errors if e > 0):g} errors in all (Aardvark)")
    expected = {}
    if os.path.exists(f"{data}/expected.tsv"):
        for line in open(f"{data}/expected.tsv"):
            f = line.rstrip("\n").split("\t")
            expected[f[0]] = float(f[3])
    worse = better = 0
    for t, e in zip(table, errors):
        name = t.split("\t")[0]
        want = expected.get(name)
        if want is None:
            print(f"new case {name}: not in the expected table")
            worse += 1
        elif (e < 0 and want >= 0) or (e >= 0 and want >= 0 and e > want):
            print(f"WORSE {name}: {want:g} -> {e:g} errors")
            worse += 1
        elif (e >= 0 and want < 0) or (e >= 0 and want >= 0 and e < want):
            print(f"better {name}: {want:g} -> {e:g} errors")
            better += 1
    print(f"against {data}/expected.tsv: {worse} worse, {better} better")
    sys.exit(1 if worse else 0)


if __name__ == "__main__":
    main()
