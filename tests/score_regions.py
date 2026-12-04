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
from concurrent.futures import ThreadPoolExecutor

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


def _cut(letters, recs, h, lo, hi):
    """Like `_spell` over lo..hi, but a deletion over either end (on `h`, an allele that is a prefix of its REF)
    removes its letters inside lo..hi: the part of a deletion that crosses the region outside it."""
    out, at = [], lo
    for p, r, a, g in recs:
        k = _alleles(g)[h]
        x = a.split(",")[k - 1] if k else "*"
        if x == "*":
            continue
        if p >= at and p + len(r) - 1 <= hi:
            out.append(letters[at - 1:p - 1])
            out.append(x)
            at = p + len(r)
        elif r.startswith(x) and max(p + len(x), at) <= min(p + len(r) - 1, hi):
            out.append(letters[at - 1:max(p + len(x), at) - 1])
            at = min(p + len(r) - 1, hi) + 1
    out.append(letters[at - 1:hi])
    return "".join(out)


def _placed(letters, t):
    """The placements of deletion `t` (one ALT, a prefix of its REF) along its repeat: (first, last) of the first
    deleted letter, and its length."""
    p, r, a, g = t
    s, e = p + len(a), p + len(r) - 1  # the deleted letters
    lo, hi = s, s
    while lo > 2 and letters[lo - 2] == letters[lo + e - s - 1]:
        lo -= 1
    while hi + e - s < len(letters) - 1 and letters[hi - 1] == letters[hi + e - s]:
        hi += 1
    return lo, hi, e - s + 1


def _at(letters, t, x, n):
    """Deletion `t` with its n deleted letters starting at x."""
    return (x - 1, letters[x - 2:x + n - 1], letters[x - 2], t[3])


def _records(letters, rb, re_, recs, cons, bench=None):
    """The query's records for a case's consensus, (position, REF, ALT, GT), each one to try, and the window
    positions lo..hi they stand for. That is the region, or where truth deletions cross its ends (and only deletions:
    their letters are positions), the span from the first one's start to the last one's end and every truth record
    over it, each haplotype's flanks spelled as the truth's around the consensus: a het deletion over several regions
    leaves each one only its own part (chr6:77904579, 21,778 letters over chr6:77923621-77926401, holds 44 of its
    letters on one haplotype). Tried: each pairing of the consensus sequences to the haplotypes, and each crossing
    deletion at the truth's placement, at its repeat's ends, and where it leaves a consensus sequence's own share of
    its letters in the region (the reads may place it anywhere in its repeat: chr6:66906383-66907554's reads hold all
    794 letters of a deletion the truth places across the region's start)."""
    def crossing(rs):
        return [(p, r, a, g) for p, r, a, g in rs
                if p <= re_ and p + len(r) - 1 >= rb and (p < rb or p + len(r) - 1 > re_)]

    variants = [recs]
    cut = crossing(recs)
    if cut and all(r.startswith(a.split(",")[k - 1]) or a.split(",")[k - 1] == "*"
                   for _, r, a, g in cut for k in _alleles(g) if k):
        whole = [_spell(letters, recs, h, 1, len(letters)) for h in (0, 1)]
        for t in cut:
            if "," in t[2] or not t[1].startswith(t[2]):
                continue
            first, last, n = _placed(letters, t)
            # The repeat's ends, and the placements that leave as many of its letters in the region as a consensus
            # sequence lacks: each consensus is tried at the placement its own length allows.
            want = {first, last}
            for c in cons:
                inside = re_ - rb + 1 - len(c)
                if 0 < inside <= n:
                    want |= {rb + inside - n, re_ - inside + 1}
            for x in sorted(want):
                if first <= x <= last:
                    v = sorted(_at(letters, t, x, n) if u == t else u for u in recs)
                    if v not in variants and all(_spell(letters, v, h, 1, len(letters)) == whole[h] for h in (0, 1)):
                        variants.append(v)
    lo, hi = rb, re_
    if not cons:  # no consensus, no record: the case is judged as its region alone (`main` shows it as -1)
        return [], lo, hi
    for v in variants:
        if not crossing(v):
            continue
        grown = True
        while grown:
            grown = False
            for p, r, _, _ in v:
                if p <= hi and p + len(r) - 1 >= lo and (p < lo or p + len(r) - 1 > hi):
                    lo, hi, grown = min(lo, p), max(hi, p + len(r) - 1), True
    # Aardvark compares only records wholly inside a benchmark interval: a span over a gap would go unjudged while the
    # truth records it holds count as missed (chr19:38819977-38820003, a 12,631-letter deletion over a gap).
    if lo < 2 or (bench is not None and not any(s < lo - 1 and hi <= e for s, e in bench)):
        lo, hi, variants = rb, re_, [recs]
    out = []
    pair = (cons + cons)[:2]
    for v in variants if cons else []:
        flanks = [(_cut(letters, v, h, lo, rb - 1), _cut(letters, v, h, re_ + 1, hi)) for h in (0, 1)]
        for order in ((0, 1), (1, 0)) if pair[0] != pair[1] and flanks[0] != flanks[1] else ((0, 1),):
            ref = letters[lo - 1:hi]
            alleles = [flanks[h][0] + pair[order[h]] + flanks[h][1] for h in (0, 1)]
            alts = [x for i, x in enumerate(alleles) if x != ref and x not in alleles[:i]]
            if not alts:
                continue
            gt = "|".join(str(alts.index(x) + 1) if x != ref else "0" for x in alleles)
            if lo >= 2:
                a = letters[lo - 2]
                got = (lo - 1, a + ref, ",".join(a + x for x in alts), gt)
            else:  # a region at the sequence's start: anchored on the letter after it, as VCF does at position 1
                a = letters[hi]
                got = (lo, ref + a, ",".join(x + a for x in alts), gt)
            if got not in out:
                out.append(got)
    return out, lo, hi


def _check():
    """_ownable on small windows: an insertion slides along ACAC into the region (and not past its end); one blocked
    by a SNP on the reference slides on the haplotype holding the SNP, not on the other. _records: a het deletion over
    the region's start, one the reads place elsewhere in its repeat, and a region at the sequence's start."""
    i = (2, "G", "GAC", "1|1")
    assert _ownable(i, [i], "GGACACACACTTGG", 9, 10) and not _ownable(i, [i], "GGACACACACTTGG", 12, 13)
    snp, i1, i2 = (6, "G", "C", "1|0"), (2, "G", "GAC", "1|0"), (2, "G", "GAC", "0|1")
    assert _ownable(i1, [i1, snp], "GGACAGACACTTGG", 9, 10) and not _ownable(i2, [i2, snp], "GGACAGACACTTGG", 9, 10)
    star = (12, "T", "C,*", "1|2")
    assert not _ownable(star, [star], "GGACACACACTTGG", 3, 4)
    d, snp = (3, "CGTAC", "C", "0|1"), (4, "G", "T", "1|0")
    got, lo, hi = _records("AACGTACGTT", 6, 8, [d, snp], ["ACG", "G"])
    assert (lo, hi) == (3, 9) and got[:2] == [(2, "ACGTACGT", "ACTTACGT,ACGT", "1|2"),
                                              (2, "ACGTACGT", "ACTTGT,ACACGT", "1|2")], got
    # The reads end the deletion at its right-most placement, past the region: the slid try spells the truth.
    assert _records("TTGACACACAGTT", 5, 8, [(3, "GAC", "G", "0|1")], ["CACA"]) == (
        [(2, "TGACACACA", "TGCACACA", "0|1"), (2, "TGACACACA", "TGACACA", "0|1")], 3, 10)
    assert _records("ACGT", 1, 2, [], ["T"]) == ([(1, "ACG", "TG", "1|1")], 1, 2)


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
    for k, (letters, rb, re_, bench, recs, cons) in enumerate(cases):
        assert rb >= 2 or re_ < len(letters), "a region needs a letter beside it, for its record's anchor"
        got, lo, hi = _records(letters, rb, re_, recs, cons, bench)
        if got:
            query[k] = [(k,) + x for x in got]
        outside[k] = [t for t in recs if not (t[0] >= lo and t[0] + len(t[1]) - 1 <= hi)]
        near = []
        for t in outside[k]:
            last = t[0] + len(t[1]) - 1
            if (last >= rb and t[0] <= re_) or _ownable(t, recs, letters, rb, re_):
                near.append((min(abs(t[0] - rb), abs(t[0] - re_)), t))
        cand[k] = [t for _, t in sorted(near)[:MAX_OWN]]
    runs = []
    tries = max((len(q) for q in query.values()), default=1)
    for subset, order in [(s, o) for o in range(tries) for s in range(1 << MAX_OWN)]:
        need = subset.bit_length()
        members = [k for k in range(len(cases))
                   if len(cand[k]) >= need and (not order or len(query.get(k, [])) > order)]
        if not members:
            continue
        recs = []
        for k in members:
            if k in query:
                recs.append(query[k][order])
            left_out = {cand[k][b] for b in range(need) if subset >> b & 1}
            recs.extend((k,) + t for t in outside[k] if t not in left_out)
        tag = f"{out}/s{subset}p{order}"
        write_vcf(f"{tag}.vcf", sorted(recs, key=lambda x: (x[0], x[1])))
        with open(f"{tag}.bed", "w") as f:
            for k in members:
                f.writelines(f"c{k}\t{s}\t{e}\n" for s, e in cases[k][3])
        runs.append((subset, tag))
    # Eight runs at once: a few large windows hold each one up.
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(lambda r: _sh(
            f"rm -rf {r[1]}_out {r[1]}_debug; aardvark compare --threads {threads} -r {out}/windows.fa "
            f"-t {out}/truth.vcf.gz -q {r[1]}.vcf.gz -b {r[1]}.bed -o {r[1]}_out --output-debug {r[1]}_debug "
            f"--min-variant-gap {GAP} > {r[1]}.log 2>&1"), runs))
    best, own = {}, {}
    for subset, tag in runs:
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
                own[k] = min(own.get(k, e), e)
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
