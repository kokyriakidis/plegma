"""The abPOA fixtures of tests/test_verify_kernel_graph.mojo (`_abpoa_pairs`, `_abpoa_msas`).

python3 -I experiments/validate/verify_kernel_graph_abpoa.py pairs|msas TMPDIR prints the Mojo list items; abPOA 1.5.7 at
~/micromamba/envs/vntr/bin/abpoa."""
import os, random, re, subprocess, sys

def pairs(tmp):
    AB = os.path.expanduser("~/micromamba/envs/vntr/bin/abpoa")
    rng = random.Random(20261205)
    def rs(n): return "".join(rng.choice("ACGT") for _ in range(n))
    def mutate(s):
        out = []
        i = 0
        while i < len(s):
            r = rng.random()
            if r < 0.06: out.append(rng.choice("ACGT")); i += 1
            elif r < 0.09: i += 1
            elif r < 0.12: out.append(rng.choice("ACGT")); out.append(s[i]); i += 1
            else: out.append(s[i]); i += 1
        return "".join(out)
    pairs = []
    for k in range(16):
        a = rs(rng.randint(12, 50))
        b = mutate(a)
        if k % 4 == 1:  # a long deletion
            x = rng.randint(1, len(b) // 2); y = min(len(b), x + rng.randint(5, 25)); b = b[:x] + b[y:]
        if k % 4 == 2:  # a long insertion
            x = rng.randint(1, len(b)); b = b[:x] + rs(rng.randint(5, 25)) + b[x:]
        if k % 4 == 3:  # unrelated head and tail
            b = rs(rng.randint(3, 10)) + b + rs(rng.randint(3, 10))
        if k == 15: b = rs(len(b))
        pairs.append((a, b))
    scorings = [("4,24", "2,1"), ("4,10", "2,1"), ("4,0", "2,0"), ("0,0", "2,0")]
    
    rows = []
    for a, b in pairs:
        with open(f"{tmp}/pair.fa", "w") as f: f.write(f">a\n{a}\n>b\n{b}\n")
        vals = []
        for O, E in scorings:
            for m in (0, 1, 2):
                p = subprocess.run([AB, "-b", "-1", "-m", str(m), "-O", O, "-E", E, "-V", "2", f"{tmp}/pair.fa"], capture_output=True, text=True)
                got = re.findall(r"best_score: \(\d+, \d+\) -> (-?\d+)", p.stdout + p.stderr)
                assert len(got) == 1, (p.stdout, p.stderr)
                vals.append(int(got[0]))
        rows.append((a, b, vals))
    for a, b, vals in rows:
        print(f'    _AbpoaPair("{a}", "{b}", [{", ".join(map(str, vals))}]),')

def msas(tmp):
    AB = os.path.expanduser("~/micromamba/envs/vntr/bin/abpoa")
    rng = random.Random(77)
    
    out = []
    for k in range(24):
        nrows = rng.randint(3, 9)
        ncols = rng.randint(12, 36)
        cols = []
        for c in range(ncols):
            if rng.random() < 0.25:  # an insertion column: a few rows hold a letter
                letter = rng.choice("ACGT")
                col = [letter if rng.random() < 0.35 else "-" for _ in range(nrows)]
            else:
                letter = rng.choice("ACGT")
                col = []
                for _ in range(nrows):
                    r = rng.random()
                    col.append(rng.choice("ACGT") if r < 0.15 else "-" if r < 0.27 else letter)
            if all(x == "-" for x in col):
                col[rng.randrange(nrows)] = rng.choice("ACGT")
            cols.append(col)
        rows = ["".join(cols[c][r] for c in range(ncols)) for r in range(nrows)]
        rows = [r for r in rows if r.strip("-")]
        with open(f"{tmp}/m.fa", "w") as f:
            for i, r in enumerate(rows): f.write(f">r{i}\n{r}\n")
        open(f"{tmp}/e.fa", "w").close()
        p = subprocess.run([AB, "-i", f"{tmp}/m.fa", f"{tmp}/e.fa"], capture_output=True, text=True)
        cons = p.stdout.split("\n")[1]
        out.append((rows, cons))
    for rows, cons in out:
        print("    _AbpoaMsa([" + ", ".join(f'"{r}"' for r in rows) + f'], "{cons}"),')

if __name__ == "__main__":
    {"pairs": pairs, "msas": msas}[sys.argv[1]](sys.argv[2])
