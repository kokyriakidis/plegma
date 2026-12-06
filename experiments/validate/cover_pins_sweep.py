#!/usr/bin/env python3
"""Scratch: plegma's seeds/chain/pins/CIGAR against minimap2 2.31 over families aimed at the untested blocks."""
import os, random, sys, tempfile
sys.path.insert(0, "/mnt/sdb/plegma-bench/review2/pins/experiments/validate")
from pins_parity import compare, plegma_dump, rand, run_minimap2, mutate, revcomp

def fam(rng, f):
    a, b = rand(rng, rng.randint(300, 1500)), rand(rng, rng.randint(300, 1500))
    if f == "occ_cap":
        unit = rand(rng, rng.randint(5, 40)); n = rng.randint(520, 1500)
        return a + unit * n + b, mutate(rng, a, 0.004) + unit * rng.randint(3, 400) + b
    if f == "occ_max":
        unit = rand(rng, rng.randint(5, 12)); n = rng.randint(4100, 5000)
        return a + unit * n + b, a + unit * rng.randint(5, 200) + mutate(rng, b, 0.004)
    if f == "occ_mixed":
        us = [rand(rng, rng.randint(8, 35)), rand(rng, rng.randint(8, 35)), rand(rng, rng.randint(6, 12))]
        r = a + us[0] * rng.randint(510, 700) + rand(rng, 300) + us[1] * rng.randint(800, 1200) + rand(rng, 300) + us[2] * rng.randint(2000, 4300) + b
        order = [0, 1, 2]; rng.shuffle(order)
        q = a + "".join(us[k] * rng.randint(2, 60) + (rand(rng, rng.randint(0, 80))) for k in order) + b
        return r, q
    if f == "low_start":
        unit = rand(rng, rng.randint(1, 9)); n = rng.randint(20, 120) // len(unit) + 3
        body = rand(rng, 1500)
        return unit * n + body, unit * (n + rng.randint(-2, 2)) + mutate(rng, body, 0.004)
    if f == "n_runs":
        r = list(rand(rng, 3000)); q = list(mutate(rng, "".join(r), 0.004))
        for s in (r, q):
            for _ in range(rng.randint(1, 6)):
                at = rng.randint(0, len(s) - 30); k = rng.choice([1, 1, 2, 5, 20])
                s[at:at + k] = "N" * k
        return "".join(r), "".join(q)
    if f == "lowercase":
        r = rand(rng, 3000); q = mutate(rng, r, 0.004)
        at = rng.randint(200, 2000)
        return r[:at] + r[at:at + 600].lower() + r[at + 600:], q[:at - 100] + q[at - 100:at + 300].lower() + q[at + 300:]
    if f == "inversion_plus":
        r = rand(rng, 6000); at = rng.randint(1000, 3000); k = rng.choice([300, 1000, 2000])
        q = r[:at] + revcomp(r[at:at + k]) + r[at + k:]
        if rng.random() < 0.5:
            c = rng.randint(4500, 5500); q = q[:c] + q[c + rng.choice([40, 2500]):]
        return r, mutate(rng, q, 0.002)
    if f == "short":
        r = rand(rng, 800); at = rng.randint(0, 700); k = rng.randint(19, 90)
        return r, r[at:at + k]
    if f == "far_gaps":
        r = rand(rng, 12000); k = rng.choice([15, 45, 50, 60, 200]); dist = rng.choice([900, 3000, 4900, 4990, 5010, 5100, 6500])
        at = rng.randint(2600, 3000)
        q = r[:at] + rand(rng, k) + r[at:at + dist] + r[at + dist + k + rng.choice([0, 0, 3, -3]):]
        return r, q
    if f == "far_long_gaps":
        g1, g2 = rng.choice([40, 500, 3000]), rng.choice([40, 500, 3000]); m = rng.choice([30, 400, 1000, 1900, 2100, 2500, 4500, 5200])
        a2, b2 = rand(rng, 2700), rand(rng, 2700); mid = rand(rng, m)
        if rng.random() < 0.5:
            return a2 + rand(rng, g1) + mid + b2, a2 + mid + rand(rng, g2) + b2
        return a2 + mid + rand(rng, g2) + b2, a2 + rand(rng, g1) + mid + b2
    raise ValueError(f)

FAMS = ["occ_cap", "occ_max", "occ_mixed", "low_start", "n_runs", "lowercase", "inversion_plus", "short", "far_gaps", "far_long_gaps"]

def main():
    dump, mm, per, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    rng = random.Random(seed)
    cases = []
    for f in FAMS:
        for k in range(per):
            r, q = fam(rng, f)
            fl = rng.choice([0, 0, 1500])
            cases.append({"id": "%s_%d" % (f, k), "family": f, "left": rand(rng, fl), "right": rand(rng, fl), "ref": r, "query": q})
    work = tempfile.mkdtemp()
    mine = plegma_dump(dump, cases, work)
    tally = {}
    for c in cases:
        t = c["left"] + c["ref"] + c["right"]; q = c["left"] + c["query"] + c["right"]
        row = compare(c, mine[c["id"]], run_minimap2(mm, t, q, work), None)
        if row["stage"] == "cigar" and row["plegma_cost"] <= row["mm2_cost"]:
            row["stage"] = "cigar<=" if row["plegma_cost"] < row["mm2_cost"] else "cigar=="
        tally[(c["family"], row["stage"])] = tally.get((c["family"], row["stage"]), 0) + 1
        if row["stage"] in ("seeds", "chain", "pins", "cigar"):
            print("%-20s %-6s %s" % (row["id"], row["stage"], row["note"]))
            open(os.path.join(os.path.dirname(__file__), "sweep_%s_%d.tsv" % (row["id"], seed)), "w").write("\t".join([c["id"], c["left"], c["ref"], c["right"], c["query"]]) + "\n")
    stages = ["seeds", "chain", "pins", "cigar", "cigar==", "cigar<=", "same", "skip"]
    print("%-16s %s" % ("family", " ".join("%7s" % s for s in stages)))
    for f in FAMS:
        print("%-16s %s" % (f, " ".join("%7d" % tally.get((f, s), 0) for s in stages)))

main()
