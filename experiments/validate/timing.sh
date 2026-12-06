#!/bin/bash
# experiments/validate/timing.sh DIR [DIR...] [-n 5] [-w regions,la,la_pinned,ref] [-o table.txt]: is one build slower
# than another? Each DIR holds a build as gate.sh leaves it (plegma, region_cases, model.csv). Every workload is run
# -n times with each DIR's binaries, the DIRs in turn within a round and the turn's start moved each round, so drift
# of the machine hits all alike. The inputs are read once first (page cache), on 10 threads:
#   regions    pgphase's path: region_cases over every captured region of $REGIONS (chr21's named.fa), as gate.sh
#   la         shasta2's path: plegma poa -l -N -H over $TIMING/la/list.txt (local assemblies, not seeded)
#   la_pinned  the same, seeded (plegma poa's default)
#   ref        pgrealign's path: plegma ref -F flanks.fa -r 1 alleles.fa, one process per region of $TIMING/ref
# ($TIMING, default /mnt/sdb/plegma-bench/timing; timing_inputs.py writes la/ and ref/.) A build from before f8e08a8,
# whose region_cases takes MODEL EXPECTED FILE..., needs a region_cases script passing `-` for EXPECTED ($TIMING/base).
#
# Per run: wall seconds (perf's duration_time), user + system CPU seconds and peak resident memory (/usr/bin/time),
# and user-space instructions of every thread and child process (perf stat -e instructions:u, which inherits). The
# table gives each one's least, median and spread ((most - least) / least, in %); `same` says whether every run of
# that DIR wrote the same bytes, `vs first` whether they are the first DIR's. `instr` repeated to 0.01% on every
# workload (2026-12-05, 5 runs), so it shows any change of the work done; it does not show the same instructions
# running slower (cache, branches, code layout). `cpu` does: it repeated to 0.5% on regions and la_pinned, 1.6% on la
# (a 0.8 s run) and 3.5% on ref; `wall` to 1.6%, 3.6% and 7.6%. Both follow the machine's load.
# One line per run is kept in <table>.runs (workload, DIR, round, wall, cpu, MB, instructions, md5, load average).
set -u
T=${TIMING:-/mnt/sdb/plegma-bench/timing}
REGIONS=${REGIONS:-/mnt/sdb/plegma-bench/regions/chr21/named.fa}
ONT=${ONT:-/mnt/sdb/shasta2-plegma-pr/src-main/conf/HomopolymerModel-ONT-R10.4.1-sup5.0.0-2026-09-28.csv}

# --run WORKLOAD DIR OUT: one run, what perf and time measure
if [ "${1:-}" = --run ]; then
    case $2 in
        regions)
            exec "$3/region_cases" --threads 10 --consensus --write "$4" "$3/model.csv" "$REGIONS" > /dev/null 2>&1 ;;
        la) exec "$3/plegma" poa -l -t 10 -r 0 -N -H "$ONT" "$T/la/list.txt" > "$4" ;;
        la_pinned) exec "$3/plegma" poa -l -t 10 -r 0 -H "$ONT" "$T/la/list.txt" > "$4" ;;
        ref)
            while read -r r; do
                "$3/plegma" ref -F "$T/ref/$r/flanks.fa" -r 1 -t 10 "$T/ref/$r/alleles.fa" || exit 1
            done < "$T/ref/list.txt" > "$4" ;;
        *) echo "timing.sh: no workload $2" >&2; exit 2 ;;
    esac
    exit
fi

n=5 workloads=regions,la,la_pinned,ref table= dirs=()
while [ $# -gt 0 ]; do
    case $1 in
        -n) n=$2; shift 2 ;;
        -w) workloads=$2; shift 2 ;;
        -o) table=$2; shift 2 ;;
        *) dirs+=("$1"); shift ;;
    esac
done
[ ${#dirs[@]} -gt 0 ] || { sed -n '2p' "$0"; exit 2; }
out=$T/out
mkdir -p "$out"
table=${table:-$out/table.txt}
: > "$table.runs"
cat "$REGIONS" "$ONT" > /dev/null
find "$T/la" "$T/ref" -type f -exec cat {} + > /dev/null 2>&1
before=$(uptime)
for w in ${workloads//,/ }; do
    for ((i = 1; i <= n; i++)); do
        for ((k = 0; k < ${#dirs[@]}; k++)); do
            d=${dirs[(k + i - 1) % ${#dirs[@]}]}
            name=$(basename "$d")
            o=$out/$w.$name
            load=$(cut -d' ' -f1 /proc/loadavg)
            perf stat -x, -e instructions:u,duration_time -o "$o.perf" -- \
                /usr/bin/time -f '%U %S %M' -o "$o.time" bash "$0" --run "$w" "$d" "$o.out" 2> "$o.err"
            read -r user sys kb < "$o.time"
            instructions=$(awk -F, '$3 ~ /^instructions/ { print $1 }' "$o.perf")
            ns=$(awk -F, '$3 == "duration_time" { print $1 }' "$o.perf")
            # A run that failed (time's file then starts with "Command exited") or was not counted is no measurement.
            case "$user$sys$kb$instructions$ns" in
                *[!0-9.]* | "") echo "timing.sh: $w with $d failed: $o.time $o.perf $o.err" >&2; exit 1 ;;
            esac
            line="$w $name $i $(echo "scale=3; $ns / 1000000000" | bc) $(echo "$user + $sys" | bc) $((kb / 1024))"
            echo "$line $instructions $(md5sum < "$o.out" | cut -d' ' -f1) $load" | tee -a "$table.runs" >&2
        done
    done
done
python3 -I - "$table.runs" "$before" "$(uptime)" << 'EOF' | tee "$table"
import collections, statistics, sys
runs = collections.defaultdict(list)
for line in open(sys.argv[1]):
    w, d, _, wall, cpu, mb, instructions, md5, _ = line.split()
    runs[w, d].append((float(wall), float(cpu), float(mb), float(instructions) / 1e9, md5))
print("load before:%s\nload after: %s" % (sys.argv[2].split("average:")[1], sys.argv[3].split("average:")[1]))
print("%-10s %-8s %2s |%8s %8s %5s |%8s %8s %5s |%6s %5s |%9s %9s %5s | %-4s %s" % (
    "workload", "dir", "n", "wall s", "median", "+%", "cpu s", "median", "+%", "MB", "+%", "instr G", "median", "+%",
    "same", "vs first"))
first = {}
for (w, d), v in runs.items():
    cells = []
    for c in range(4):
        x = sorted(r[c] for r in v)
        cells += [x[0], statistics.median(x), 100 * (x[-1] - x[0]) / x[0]]
    md5s = {r[4] for r in v}
    same = "yes" if len(md5s) == 1 else "NO"
    vs = "-" if w not in first else ("same" if md5s == first[w] else "differs")
    first.setdefault(w, md5s)
    print("%-10s %-8s %2d |%8.3f %8.3f %5.1f |%8.2f %8.2f %5.1f |%6.0f %5.1f |%9.3f %9.3f %5.2f | %-4s %s" % (
        w, d, len(v), *cells[0:6], cells[7], cells[8], *cells[9:12], same, vs))
EOF
