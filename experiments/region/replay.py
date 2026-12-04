"""replay.py RUN.tsv DEBUG_DIR: whether region_cases --consensus (RUN.tsv) made, for each case, the consensus sequences
pgphase made for that region in the same capture (DEBUG_DIR's msa_*.tsv: per region its bounds, consensus count and
each consensus's letters), proving the case file holds plegma's whole input. Prints the counts and the first few
cases that differ."""
import glob, sys
from collections import defaultdict

run, debug = sys.argv[1:3]
pg = defaultdict(list)
for path in glob.glob(f"{debug}/**/msa_*.tsv", recursive=True):
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        n = int(f[5])
        pg[(int(f[1]), int(f[2]))].append(tuple(f[6 + 2 * c] for c in range(min(n, 2))))
same = differ = missing = 0
shown = 0
for line in open(run):
    f = line.rstrip("\n").split("\t")
    beg, end = map(int, f[0].split(":")[1].split(".")[0].split("-"))
    ours = tuple(f[5:5 + int(f[2])])
    if (beg, end) not in pg:
        missing += 1
        continue
    if ours in pg[(beg, end)]:
        same += 1
    else:
        differ += 1
        if shown < 5:
            shown += 1
            print("differs", f[0], [len(x) for x in ours], [[len(x) for x in t] for t in pg[(beg, end)]])
print(f"same {same}, differ {differ}, not in pgphase's dump {missing}")
