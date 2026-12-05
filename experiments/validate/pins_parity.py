#!/usr/bin/env python3
"""plegma's port of minimap2 (seeds, chain, pins, pinned CIGAR) against minimap2 2.31 itself, stage by stage.

usage: python3 -I experiments/validate/pins_parity.py <pins_dump> <minimap2 with pins printed> [cases per family]
       [--minimap2-old <another minimap2>] [--fixture <out.tsv>] [--no-flanks]

<pins_dump> is experiments/validate/pins_dump.mojo built. The minimap2 must print its pins: minimap2 2.31's align.c
with experiments/validate/minimap2_pins.patch applied (`git apply` in a clone at 3c28777, then `make`): in mm_align1, `PB rev rs qs` after `re1 = rs, qe1 = qs;`, `PN re qe` at each gap fill, `PZ` on a Z-drop and
`PE rs1 re1 qs1 qe1` before `r->rs = rs1` (each under `getenv("MM_PINS")`). Every case is a pair between the same two
unique 1,500-letter flanks, as `plegma ref -F` runs it; minimap2 runs `-cx asm5 -z200000,10000 -r2k` (dipcall's).

Per case the first stage where plegma and minimap2 differ: `seeds` (forward anchors, as a set, then their order),
`chain` (minimap2's best chain, CN 0, against `primary_chain`), `pins` (minimap2's gap-fill points against `pins`),
`cigar` (the primary alignment's CIGAR against `pinned_pairing`'s), then `same`; `skip` where minimap2's primary is
not one forward end-to-end alignment (reverse strand, Z-drop split, clipped). Where the CIGARs differ, both costs
at asm5's scores as costs (mismatch 40, a k-gap min(78 + 7k, 162 + 3k)). With --fixture, the cases minimap2
aligned end to end are written for tests/test_verify_pins_reference.mojo: id, left flank, reference, right flank,
query, minimap2's chain 0 (x,q;...), its pins (r,q;...) and its CIGAR's cost.
"""
import os
import random
import re
import subprocess
import sys
import tempfile

FLANK = 1500


def rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng, s, rate, indel=True):
    out = []
    for c in s:
        r = rng.random()
        if r < rate / 3 or (not indel and r < rate):
            out.append(rng.choice([b for b in "ACGT" if b != c]))
        elif r < 2 * rate / 3:
            continue
        elif r < rate:
            out.append(c)
            out.append(rng.choice("ACGT"))
        else:
            out.append(c)
    return "".join(out)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def family_cases(rng, family):
    """(reference, query) of one family."""
    if family == "random":
        r = rand(rng, rng.randint(2000, 5000))
        return r, mutate(rng, r, rng.choice([0.005, 0.01, 0.03]))
    if family == "indels":
        r = rand(rng, 4000)
        q = r
        for _ in range(rng.randint(2, 6)):
            at = rng.randint(100, len(q) - 100)
            k = rng.randint(1, 60)
            q = q[:at] + q[at + k :] if rng.random() < 0.5 else q[:at] + rand(rng, k) + q[at:]
        return r, mutate(rng, q, 0.003)
    if family == "tandem_short":
        unit = rand(rng, rng.randint(2, 15))
        n = rng.randint(20, 120)
        a, b = rand(rng, 800), rand(rng, 800)
        d = rng.randint(-8, 8)
        return a + unit * n + b, mutate(rng, a + unit * max(1, n + d) + b, 0.002)
    if family == "tandem_long":
        unit = rand(rng, rng.randint(40, 300))
        n = rng.randint(4, 15)
        a, b = rand(rng, 800), rand(rng, 800)
        copies = [mutate(rng, unit, 0.01) for _ in range(n)]
        d = rng.randint(-3, 3)
        qcopies = copies[:]
        if d < 0:
            at = rng.randint(0, n + d)
            del qcopies[at : at - d]
        elif d > 0:
            at = rng.randint(0, n - 1)
            qcopies[at:at] = [mutate(rng, copies[at], 0.005) for _ in range(d)]
        return a + "".join(copies) + b, mutate(rng, a + "".join(qcopies) + b, 0.002)
    if family == "segdup":
        a = rand(rng, rng.randint(500, 2500))
        x = rand(rng, rng.randint(300, 3000))
        a2 = mutate(rng, a, rng.choice([0.002, 0.01]), indel=False)
        r = rand(rng, 300) + a + x + a2 + rand(rng, 300)
        q = r[:300] + a + a2 + r[-300:] if rng.random() < 0.5 else r[:300] + a + x + a2 + a2 + r[-300:]
        return r, mutate(rng, q, 0.002)
    if family == "high_occ":
        unit = rand(rng, rng.randint(20, 40))
        n = rng.randint(60, 140)
        a, b = rand(rng, 1000), rand(rng, 1000)
        return a + unit * n + b, a + unit * (n - rng.randint(1, 10)) + b
    if family == "big_deletion":
        k = rng.choice([2500, 4000, 11000, 15000])
        r = rand(rng, k + 4000)
        at = rng.randint(1000, 3000)
        return r, mutate(rng, r[:at] + r[at + k :], 0.002)
    if family == "big_insertion":
        k = rng.choice([2500, 4000, 11000])
        r = rand(rng, 4000)
        at = rng.randint(1000, 3000)
        return r, mutate(rng, r[:at] + rand(rng, k) + r[at:], 0.002)
    if family == "inversion":
        r = rand(rng, 5000)
        at = rng.randint(1000, 3000)
        k = rng.choice([300, 1000, 2000])
        return r, r[:at] + revcomp(r[at : at + k]) + r[at + k :]
    if family == "query_dup":
        r = rand(rng, 4000)
        at = rng.randint(500, 3000)
        k = rng.choice([50, 200, 500, 1500])
        return r, mutate(rng, r[: at + k] + r[at : at + k] + r[at + k :], 0.002)
    raise ValueError(family)


FAMILIES = [
    "random",
    "indels",
    "tandem_short",
    "tandem_long",
    "segdup",
    "high_occ",
    "big_deletion",
    "big_insertion",
    "inversion",
    "query_dup",
]


def cost(cigar, t, q):
    """asm5's scores as costs (plegma ref's): mismatch 40, a gap of k letters min(78 + 7k, 162 + 3k)."""
    total, i, j = 0, 0, 0
    for n, op in cigar:
        if op == "M":
            total += 40 * sum(1 for k in range(n) if t[i + k] != q[j + k])
            i += n
            j += n
        elif op == "I":
            total += min(78 + 7 * n, 162 + 3 * n)
            j += n
        else:
            total += min(78 + 7 * n, 162 + 3 * n)
            i += n
    assert i == len(t) and j == len(q), (i, len(t), j, len(q))
    return total


def parse_cigar(text):
    out = []
    for n, o in re.findall(r"(\d+)([MIDX=])", text):
        o = "M" if o in "=X" else o
        if out and out[-1][1] == o:
            out[-1][0] += int(n)
        else:
            out.append([int(n), o])
    return out


def run_minimap2(minimap2, t, q, work):
    tf, qf = os.path.join(work, "t.fa"), os.path.join(work, "q.fa")
    open(tf, "w").write(">t\n%s\n" % t)
    open(qf, "w").write(">q\n%s\n" % q)
    got = subprocess.run(
        [minimap2, "-cx", "asm5", "-z200000,10000", "-r2k", "--secondary=no", "-t1", "--print-seeds", tf, qf],
        capture_output=True,
        text=True,
        env=dict(os.environ, MM_PINS="1"),
    )
    seeds, chain0, regions, cur = [], [], [], None
    for line in got.stderr.splitlines():
        f = line.split("\t")
        if f[0] == "SD" and f[3] == "+":
            seeds.append((int(f[2]), int(f[4]), int(f[5])))
        elif f[0] == "CN" and f[1] == "0":
            chain0.append((int(f[3]), int(f[5]), int(f[6]), f[4]))
        elif f[0] == "PB":
            cur = {"rev": int(f[1]), "pins": [(int(f[2]), int(f[3]))], "z": False}
        elif f[0] == "PN":
            cur["pins"].append((int(f[1]), int(f[2])))
        elif f[0] == "PZ":
            cur["z"] = True
        elif f[0] == "PE":
            cur["coords"] = tuple(int(x) for x in f[1:5])
            regions.append(cur)
    primary = [line.split("\t") for line in got.stdout.splitlines() if "tp:A:P" in line]
    return seeds, chain0, regions, primary


def plegma_dump(dump, cases, work):
    path = os.path.join(work, "cases.tsv")
    with open(path, "w") as f:
        for c in cases:
            f.write("\t".join([c["id"], c["left"], c["ref"], c["right"], c["query"]]) + "\n")
    out = subprocess.run([dump, path], capture_output=True, text=True, check=True).stdout
    got, cur = {}, None
    for line in out.splitlines():
        f = line.split("\t")
        if f[0] == "C":
            cur = got[f[1]] = {"SD": [], "CN": [], "PN": [], "CG": None}
        elif f[0] == "SD":
            cur["SD"].append((int(f[1]), int(f[2]), int(f[3])))
        elif f[0] == "CN":
            cur["CN"].append((int(f[1]), int(f[2]), int(f[3])))
        elif f[0] == "PN":
            cur["PN"].append((int(f[1]), int(f[2])))
        else:
            cur["CG"] = parse_cigar(f[1])
    return got


def compare(c, mine, mm, minimap2_old_chain):
    seeds, chain0, regions, primary = mm
    t = c["left"] + c["ref"] + c["right"]
    q = c["left"] + c["query"] + c["right"]
    row = {"id": c["id"], "family": c["family"]}
    old_differs = minimap2_old_chain is not None and minimap2_old_chain != chain0
    row["old"] = "old-differs" if old_differs else ""
    if sorted(seeds) != sorted(mine["SD"]):
        row["stage"] = "seeds"
        row["note"] = "minimap2 %d forward seeds, plegma %d" % (len(seeds), len(mine["SD"]))
        return row
    seeds_order = seeds == mine["SD"]
    row["order"] = "" if seeds_order else "seed-order"
    fwd0 = [(x, y, s) for x, y, s, strand in chain0 if strand == "+"]
    row["chain"] = fwd0
    if chain0 and chain0[0][3] == "+" and fwd0 != mine["CN"]:
        row["stage"] = "chain"
        row["note"] = "minimap2 chain 0: %d anchors, plegma %d" % (len(fwd0), len(mine["CN"]))
        return row
    if len(primary) != 1 or primary[0][4] != "+":
        row["stage"] = "skip"
        row["note"] = "primary: %d, strand %s" % (len(primary), primary[0][4] if primary else "-")
        return row
    p = primary[0]
    coords = (int(p[7]), int(p[8]), int(p[2]), int(p[3]))
    region = [r for r in regions if r.get("coords") == coords and r["rev"] == 0]
    if len(region) != 1 or region[0]["z"]:
        row["stage"] = "skip"
        row["note"] = "primary %s of %d x %d, z-drop %s" % (coords, len(t), len(q), bool(region and region[0]["z"]))
        return row
    pins = region[0]["pins"]
    if pins != mine["PN"]:
        row["stage"] = "pins"
        first = next((k for k in range(min(len(pins), len(mine["PN"]))) if pins[k] != mine["PN"][k]), None)
        row["note"] = "minimap2 %d pins, plegma %d, first differing #%s" % (len(pins), len(mine["PN"]), first)
        return row
    if coords != (0, len(t), 0, len(q)):
        row["stage"] = "skip"
        row["note"] = "pins agree; primary %s of %d x %d not end to end" % (coords, len(t), len(q))
        return row
    theirs = parse_cigar([x for x in p if x.startswith("cg:Z:")][0][5:])
    row["mm2_cost"] = cost(theirs, t, q)
    row["plegma_cost"] = cost(mine["CG"], t, q)
    row["pins"] = pins
    if theirs != mine["CG"]:
        row["stage"] = "cigar"
        row["note"] = "cost minimap2 %d, plegma %d" % (row["mm2_cost"], row["plegma_cost"])
        return row
    row["stage"] = "same"
    row["note"] = ""
    return row


def main():
    dump, minimap2 = sys.argv[1], sys.argv[2]
    rest = sys.argv[3:]
    per = int(rest[0]) if rest and not rest[0].startswith("--") else 12
    old = rest[rest.index("--minimap2-old") + 1] if "--minimap2-old" in rest else None
    fixture = rest[rest.index("--fixture") + 1] if "--fixture" in rest else None
    rng = random.Random(20261205 + (1 if "--no-flanks" in rest else 0))
    flank = 0 if "--no-flanks" in rest else FLANK
    left, right = rand(rng, flank), rand(rng, flank)
    cases = []
    for family in FAMILIES:
        for k in range(per):
            r, q = family_cases(rng, family)
            cases.append({"id": "%s_%d" % (family, k), "family": family, "left": left, "right": right, "ref": r,
                          "query": q})
    work = tempfile.mkdtemp()
    mine = plegma_dump(dump, cases, work)
    rows = []
    tally = {}
    for c in cases:
        t = c["left"] + c["ref"] + c["right"]
        q = c["left"] + c["query"] + c["right"]
        mm = run_minimap2(minimap2, t, q, work)
        old_chain = run_minimap2(old, t, q, work)[1] if old else None
        row = compare(c, mine[c["id"]], mm, old_chain)
        rows.append((c, row))
        key = (c["family"], row["stage"])
        tally[key] = tally.get(key, 0) + 1
        extra = " ".join(x for x in [row.get("order", ""), row.get("old", "")] if x)
        print("%-16s %-6s %s %s" % (row["id"], row["stage"], row["note"], extra))
    print()
    stages = ["seeds", "chain", "pins", "cigar", "same", "skip"]
    print("%-14s %s" % ("family", " ".join("%6s" % s for s in stages)))
    for family in FAMILIES:
        print("%-14s %s" % (family, " ".join("%6d" % tally.get((family, s), 0) for s in stages)))
    worse = [(c, r) for c, r in rows if r["stage"] == "cigar" and r["plegma_cost"] > r["mm2_cost"]]
    better = [(c, r) for c, r in rows if r["stage"] == "cigar" and r["plegma_cost"] < r["mm2_cost"]]
    ties = [(c, r) for c, r in rows if r["stage"] == "cigar" and r["plegma_cost"] == r["mm2_cost"]]
    print("cigar differs: %d at equal cost, %d plegma cheaper, %d plegma dearer" % (len(ties), len(better),
                                                                                   len(worse)))
    print("seed order differs (same set): %d" % sum(1 for _, r in rows if r.get("order")))
    if old:
        print("minimap2 old version's chain 0 differs from 2.31's: %d" % sum(1 for _, r in rows if r.get("old")))
    if fixture:
        with open(fixture, "w") as f:
            for c, r in rows:
                if r["stage"] in ("same", "cigar"):
                    pins = ";".join("%d,%d" % p for p in r["pins"])
                    chain = ";".join("%d,%d" % (x, y) for x, y, _ in r["chain"])
                    f.write("\t".join([c["id"], c["left"], c["ref"], c["right"], c["query"], chain, pins,
                                       str(r["mm2_cost"])]) + "\n")


if __name__ == "__main__":
    main()
