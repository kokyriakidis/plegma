"""select.py ROOT OUT PER_STRATUM CHROM...: the region cases the repository keeps (tests/data/regions), from ROOT/<chrom>
(truth.py's scored/ and region_cases' run1.tsv of them): every case plegma gets wrong, every case where a region rule
fires (top-up, thin cluster, polish), and of the rest up to PER_STRATUM per stratum (chromosome, path, homopolymer,
truth het or hom, region length under 100, 500, 2000 or more), chosen by a hash of the name, so the choice is the same
each run. Writes OUT/cases.fa.gz (the cases, in name order) and OUT/expected.tsv (their run1.tsv lines without the
consensus sequences)."""

import gzip
import hashlib
import os
import sys
from collections import defaultdict


def length_bin(n):
    return "<100" if n < 100 else "<500" if n < 500 else "<2000" if n < 2000 else ">=2000"


def main():
    root, out, per = sys.argv[1], sys.argv[2], int(sys.argv[3])
    chroms = sys.argv[4:]
    os.makedirs(out, exist_ok=True)
    keep, strata = [], defaultdict(list)
    for c in chroms:
        for line in open(f"{root}/{c}/run1.tsv"):
            f = line.rstrip("\n").split("\t")
            name, path, errors, rules = f[0], f[1], int(f[3]), f[4]
            fired = "topup=1" in rules or "polish=1" in rules or ("thin=" in rules and "thin=-2" not in rules)
            row = "\t".join(f[:5])
            file = f"{root}/{c}/scored/{name.split(':')[1]}.fa"
            if errors != 0 or fired:
                keep.append((name, file, row))
                continue
            with open(file) as fh:
                lines = fh.read().split("\n")
            head = dict(w.split("=", 1) for w in lines[0].split()[1:])
            hom = lines[-4] == lines[-2]
            flag = head.get("homopolymer", head.get("spanning_only"))
            key = (c, path, flag, "hom" if hom else "het", length_bin(int(head["end"]) - int(head["beg"]) + 1))
            strata[key].append((hashlib.sha1(name.encode()).hexdigest(), name, file, row))
    for key in sorted(strata):
        for _, name, file, row in sorted(strata[key])[:per]:
            keep.append((name, file, row))
    keep.sort()
    with gzip.open(f"{out}/cases.fa.gz", "wt", compresslevel=9) as w:
        for name, file, _ in keep:
            with open(file) as fh:
                w.write(fh.read())
    with open(f"{out}/expected.tsv", "w") as w:
        for _, _, row in keep:
            w.write(row + "\n")
    print(f"{len(keep)} cases, {len(strata)} strata of exact cases")


if __name__ == "__main__":
    main()
