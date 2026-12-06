#!/usr/bin/env python3
"""The inputs of timing.sh's `la` and `ref` workloads (its `regions` workload reads a captured named.fa as it is).

usage: python3 -I experiments/validate/timing_inputs.py la <shasta2 dump> <out dir> [every (17)]
       python3 -I experiments/validate/timing_inputs.py ref <packages.jsonl.gz> <reference fasta> <out dir>
           [regions (300)] [largest (20)]

la: of the dump's local assemblies (`#la <A> <B> <Method>`, then the reads' FASTA records) whose method is not
FastPath, every `every`-th as <out dir>/<n>.fa, and <out dir>/list.txt naming them (the input of `plegma poa -l`).

ref: of a pgrealign extract's packages that realign_plegma.py would align (status ok, two distinct alleles or more),
the `largest` by total letters and an even sample of the rest in size order, `regions` in all, each as
<out dir>/<id>/alleles.fa (the distinct alleles, the reference's first) and flanks.fa (1,500 letters of the reference
each side), built as experiments/chr20/realign_plegma.py builds them; <out dir>/list.txt names the ids, largest first.
"""
import gzip
import json
import os
import sys

FLANK = 1500  # realign_plegma.py's


def la(dump, out, every=17):
    os.makedirs(out, exist_ok=True)
    seen, f, names = 0, None, []
    for line in open(dump):
        if line.startswith("#la"):
            if f is not None:
                f.close()
                f = None
            if line.split()[3] != "FastPath":
                if seen % every == 0:
                    names.append(os.path.join(out, "%05d.fa" % len(names)))
                    f = open(names[-1], "w")
                seen += 1
        elif f is not None:
            f.write(line)
    if f is not None:
        f.close()
    with open(os.path.join(out, "list.txt"), "w") as f:
        f.write("".join(n + "\n" for n in names))
    print("%d local assemblies not FastPath, %d written" % (seen, len(names)))


def ref(packages, reference, out, regions=300, largest=20):
    contigs, name = {}, None
    for line in open(reference):
        if line.startswith(">"):
            name = line[1:].split()[0]
            contigs[name] = []
        else:
            contigs[name].append(line.strip())
    contigs = {k: "".join(v) for k, v in contigs.items()}
    sizes = []  # (total letters, line number): the packages are read again for the chosen ones
    for n, line in enumerate(gzip.open(packages, "rt")):
        p = json.loads(line)
        distinct = {a["seq"].upper() for a in p.get("alleles", [])}
        if p.get("status") == "ok" and len(distinct) >= 2 and p.get("contig") in contigs and p.get("ref_end"):
            sizes.append((sum(map(len, distinct)), n))
    sizes.sort(reverse=True)
    rest = sizes[largest:]
    picked = sizes[:largest] + [rest[k * len(rest) // (regions - largest)] for k in range(regions - largest)]
    assert len(set(picked)) == regions, "fewer packages than regions asked for"
    order = {n: k for k, (_, n) in enumerate(picked)}
    ids = [None] * regions
    for n, line in enumerate(gzip.open(packages, "rt")):
        if n not in order:
            continue
        p = json.loads(line)
        alleles = p["alleles"]
        first = next((a for a in alleles if a["id"] == p.get("ref")), None)
        first = first or max(alleles, key=lambda a: a["weight"])
        distinct = list(dict.fromkeys([first["seq"].upper()] + [a["seq"].upper() for a in alleles]))
        contig, s0, e0 = contigs[p["contig"]], int(p["ref_start"]), int(p["ref_end"])
        d = os.path.join(out, p["id"])
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "alleles.fa"), "w") as f:
            f.write("".join(">s%d\n%s\n" % (k, s) for k, s in enumerate(distinct)))
        with open(os.path.join(d, "flanks.fa"), "w") as f:
            left, right = contig[max(0, s0 - FLANK) : s0], contig[e0 : e0 + FLANK]
            f.write(">left\n%s\n>right\n%s\n" % (left.upper(), right.upper()))
        ids[order[n]] = p["id"]
    with open(os.path.join(out, "list.txt"), "w") as f:
        f.write("".join(i + "\n" for i in ids))
    print("%d packages to align, %d written (%d letters)" % (len(sizes), regions, sum(s for s, _ in picked)))


if __name__ == "__main__":
    command, args = sys.argv[1], sys.argv[2:]
    if command == "la":
        la(args[0], args[1], *map(int, args[2:]))
    else:
        ref(args[0], args[1], args[2], *map(int, args[3:]))
