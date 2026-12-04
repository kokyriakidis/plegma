"""select.py ROOT SCORES OUT PER_STRATUM CHROM...: the region cases the repository keeps (tests/data/regions), of those
inside the benchmark, from ROOT/<chrom> (the captured cases, named.fa, and region_cases' runall.tsv of them) and
SCORES/<chrom> (aardvark_cases.py's): every case plegma gets wrong, every case where a region rule fires (top-up, thin
cluster, polish), and of the rest up to PER_STRATUM per stratum (chromosome, path, homopolymer, truth het or hom over
the region, region length under 100, 500, 2000 or more), chosen by a hash of the name, so the choice is the same each
run. Writes OUT/cases.fa.gz, OUT/windows.fa.gz and OUT/truth.tsv.gz (the cases and their scoring data, in name
order); `tests/score_regions.py --write` then makes expected.tsv."""

import gzip
import hashlib
import os
import sys
from collections import defaultdict


def length_bin(n):
    return "<100" if n < 100 else "<500" if n < 500 else "<2000" if n < 2000 else ">=2000"


def records(path, key):
    """FASTA records of `path` (gzip or not) by `key(header)`: the header line and the lines up to the next."""
    out, name = {}, None
    for line in (gzip.open(path, "rt") if path.endswith(".gz") else open(path)):
        if line.startswith(">"):
            k = key(line)
            if k is not None:
                name = k
                out[name] = []
        out[name].append(line)
    return out


def main():
    root, scores, out, per = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    os.makedirs(out, exist_ok=True)
    keep, strata = [], defaultdict(list)
    cases, windows, truth = {}, {}, defaultdict(list)
    for c in sys.argv[5:]:
        errors = {}
        for line in open(f"{scores}/{c}/cases.tsv"):
            name, e, inside, _ = line.split("\t")
            if inside == "1":
                errors[name] = float(e)
        cases.update(records(f"{root}/{c}/named.fa",
                             lambda h: h.rsplit("name=", 1)[1].strip() if h.startswith(">ref") else None))
        windows.update(records(f"{scores}/{c}/windows.fa.gz", lambda h: h[1:].split()[0]))
        for line in gzip.open(f"{scores}/{c}/truth.tsv.gz", "rt"):
            truth[line.split("\t", 1)[0]].append(line)
        for line in open(f"{root}/{c}/runall.tsv"):
            f = line.rstrip("\n").split("\t")
            name, path, rules = f[0], f[1], f[4]
            if name not in errors:
                continue
            fired = "topup=1" in rules or "polish=1" in rules or ("thin=" in rules and "thin=-2" not in rules)
            if errors[name] != 0 or fired:
                keep.append(name)
                continue
            head = dict(w.split("=", 1) for w in cases[name][0].split()[1:])
            words = dict(w.split("=", 1) for w in windows[name][0].split()[1:])
            rb, re_ = int(words["rb"]), int(words["re"])
            het = False
            for t in truth[name]:
                _, p, r, a, g = t.rstrip("\n").split("\t")
                if int(p) >= rb and int(p) + len(r) - 1 <= re_:
                    het |= len(set(g.replace("/", "|").split("|"))) > 1
            flag = head.get("homopolymer", head.get("spanning_only"))
            key = (c, path, flag, "het" if het else "hom", length_bin(re_ - rb + 1))
            strata[key].append((hashlib.sha1(name.encode()).hexdigest(), name))
    for key in sorted(strata):
        keep.extend(name for _, name in sorted(strata[key])[:per])
    keep.sort()
    with gzip.open(f"{out}/cases.fa.gz", "wt", compresslevel=9) as w:
        for name in keep:
            w.writelines(cases[name])
    with gzip.open(f"{out}/windows.fa.gz", "wt", compresslevel=9) as w:
        for name in keep:
            w.writelines(windows[name])
    with gzip.open(f"{out}/truth.tsv.gz", "wt", compresslevel=9) as w:
        for name in keep:
            w.writelines(truth[name])
    print(f"{len(keep)} cases, {len(strata)} strata of exact cases")


if __name__ == "__main__":
    main()
