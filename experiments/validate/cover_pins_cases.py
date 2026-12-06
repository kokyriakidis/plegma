#!/usr/bin/env python3
"""minimap2 2.31's own seeds, best chain, pins and CIGAR cost for the inputs that reach the blocks of seeds.mojo no
other check runs: minimizers tied in a sequence's first window (a low-complexity start, and again after an N), and
reference minimizers occurring past mid_occ's cap (500) and past max_max_occ (4095), which mm_seed_select thins.

usage: python3 -I experiments/validate/cover_pins_cases.py <minimap2 with pins printed> <out.tsv>

The minimap2 is the one pins_parity.py takes (2.31 with minimap2_pins.patch), run the same way. Each line of
<out.tsv>, read by tests/test_cover_pins_reference.mojo: id, reference, query, minimap2's forward seeds sorted
(`x,q,span;...`), its chain 0 (`x,q;...`, `.` when that chain is on the reverse strand or absent), its pins
(`r,q;...`, `.` unless it has one primary alignment, forward and not cut by a Z-drop) and that alignment's cost at
asm5's costs (-1 unless it is end to end).
"""
import os
import random
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pins_parity import cost, parse_cigar, rand, run_minimap2  # noqa: E402


def cases(rng):
    a, b = rand(rng, 1200), rand(rng, 1200)
    body = rand(rng, 1500)
    out = []
    # The first window's ties: every k-mer of a homopolymer or a short-period start has the least hash.
    out.append(("first_window_homopolymer", "A" * 60 + body, "A" * 60 + body[:700] + body[730:]))
    out.append(("first_window_dinucleotide", "AC" * 40 + body, "AC" * 40 + body[:700] + "GATTACA" + body[700:]))
    out.append(("first_window_period7", "ACGGTCA" * 12 + body, "ACGGTCA" * 12 + body))
    after_n = a + "NNNNN" + "T" * 50
    out.append(("first_window_after_n", after_n + body, after_n + body[:900] + body[905:]))
    out.append(("first_window_short", "C" * 40, "C" * 40))
    # The least K-mer of the last windows before an N is never written (mm_sketch drops it at the N).
    out.append(("least_before_n", body[:400] + "NN" + b, body[:400]))
    # Reference minimizers past the cap of 500: unit x 600. The query's copies stay under its own filter.
    unit = rand(rng, 30)
    ref600 = a + unit * 600 + b
    out.append(("occ600_streak_of_12", ref600, a + unit * 12 + b))
    out.append(("occ600_streak_of_100", ref600, a + unit * 100 + b))
    out.append(("occ600_streak_of_3", ref600, a + unit * 3 + b))
    out.append(("occ600_at_both_ends", ref600, unit * 14 + a + unit * 14))
    out.append(("occ600_nothing_else", ref600, unit * 30))
    unit2 = rand(rng, 30)
    out.append(("occ600_and_900", a + unit * 600 + body[:400] + unit2 * 900 + b, a + unit2 * 20 + unit * 20 + b))
    # Past max_max_occ: unit x 4200.
    unit7 = "ACGGTCA"
    out.append(("occ4200", a + unit7 * 4200 + b, a + unit7 * 60 + b))
    # Long gaps too far apart to be one stretch: two cancelling 50-letter indels 6 kb apart (mm_filter_bad_seeds
    # stops at max_gap / 2 = 5 kb), and a 3 kb deletion and insertion 2.5 kb apart (mm_filter_bad_seeds_alt's 5 kb
    # counts the second gap); each beside the same gaps close enough to be joined.
    r9 = rand(rng, 9000)
    ins = rand(rng, 50)
    out.append(("cancelling_indels_6kb_apart", r9, r9[:1500] + ins + r9[1500:7500] + r9[7550:]))
    out.append(("cancelling_indels_1kb_apart", r9, r9[:1500] + ins + r9[1500:2500] + r9[2550:]))
    d, m, i3 = rand(rng, 3000), rand(rng, 2500), rand(rng, 3000)
    # (flanks of 2.6 kb: mm_fix_bad_ends cuts a chain's end at a long gap nearer than -r 2k of matches.)
    a2, b2 = rand(rng, 2600), rand(rng, 2600)
    out.append(("long_gaps_2500_apart", a2 + d + m + b2, a2 + m + i3 + b2))
    out.append(("long_gaps_1000_apart", a2 + d + m[:1000] + b2, a2 + m[:1000] + i3 + b2))
    return out


def main():
    minimap2, out_path = sys.argv[1], sys.argv[2]
    rng = random.Random(20261206)
    work = tempfile.mkdtemp()
    with open(out_path, "w") as f:
        for name, t, q in cases(rng):
            seeds, chain0, regions, primary = run_minimap2(minimap2, t, q, work)
            chain = "."
            if chain0 and chain0[0][3] == "+":
                chain = ";".join("%d,%d" % (x, y) for x, y, _, strand in chain0 if strand == "+")
            pins, total = ".", -1
            if len(primary) == 1 and primary[0][4] == "+":
                p = primary[0]
                coords = (int(p[7]), int(p[8]), int(p[2]), int(p[3]))
                region = [r for r in regions if r.get("coords") == coords and r["rev"] == 0]
                if len(region) == 1 and not region[0]["z"]:
                    pins = ";".join("%d,%d" % x for x in region[0]["pins"])
                    if coords == (0, len(t), 0, len(q)):
                        total = cost(parse_cigar([x for x in p if x.startswith("cg:Z:")][0][5:]), t, q)
            f.write("\t".join([name, t, q, ";".join("%d,%d,%d" % s for s in sorted(seeds)), chain, pins, str(total)])
                    + "\n")
            print("%-28s %6d seeds, chain %s, pins %s, cost %d" % (name, len(seeds), "." if chain == "." else
                  str(chain.count(";") + 1), "." if pins == "." else str(pins.count(";") + 1), total))


if __name__ == "__main__":
    main()
