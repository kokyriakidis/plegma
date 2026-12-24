#!/bin/bash
# experiments/validate/gate.sh BASE OUT [CHROM...]: the check for a change meant to keep every output (a refactor, a
# move, a cleanup). Builds the CLI, the C API and region_cases at the working tree, writes golden.py's outputs and runs
# every captured HG002 region of each CHROM (default chr21 chr20 chr18 chr19 chr12 chr6; REGIONS, default
# /mnt/sdb/plegma-bench/regions, holds <chrom>/named.fa) with the HiFi homopolymer model, into OUT, then compares OUT
# byte for byte with BASE, the same made before the change. Exit 1 on any difference. Times and peak memory of the
# region runs are in OUT/time.txt beside BASE's.
#
# A BASE is made once, from the commit before: `gate.sh BASE BASE`, which writes it and compares it with itself.
#
# The working tree is copied to OUT/src first and built there, so editing it while the gate runs changes nothing.
set -u

abspath() {
    python3 -c "import os, sys; print(os.path.abspath(sys.argv[1]))" "$1"
}

run_timed() {
    local label=$1 time_file=$2
    shift 2
    if /usr/bin/time -f "%e" true >/dev/null 2>&1; then
        /usr/bin/time -f "$label %e s %M KB" -a -o "$time_file" "$@"
    else
        python3 - "$label" "$time_file" "$@" << "PYEOF"
import resource, subprocess, sys, time
label, time_file, cmd = sys.argv[1], sys.argv[2], sys.argv[3:]
t0 = time.monotonic()
rc = subprocess.call(cmd)
elapsed = time.monotonic() - t0
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
kb = ru.ru_maxrss // 1024 if sys.platform == "darwin" else ru.ru_maxrss
with open(time_file, "a", encoding="utf-8") as fh:
    fh.write(f"{label} {elapsed:.2f} s {kb} KB\n")
sys.exit(rc)
PYEOF
    fi
}

base=$(abspath "$1")
out=$(abspath "$2")
shift 2
chroms=("$@")
[ ${#chroms[@]} -eq 0 ] && chroms=(chr21 chr20 chr18 chr19 chr12 chr6)
regions=${REGIONS:-/mnt/sdb/plegma-bench/regions}
pixi=${PIXI:-$HOME/.pixi/bin/pixi}
threads=${THREADS:-$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 1)}
tree=$(abspath "$(dirname "$0")/../..")
mkdir -p "$out"
rsync -a --delete --exclude .git --exclude build --exclude .pixi "$tree/" "$out/src/"
ln -sfn "$tree/.pixi" "$out/src/.pixi"
cd "$out/src"
$pixi run build-cli > "$out/build.log" 2>&1 && $pixi run build-capi >> "$out/build.log" 2>&1 &&
    $pixi run build-region-cases >> "$out/build.log" 2>&1 || { echo "build failed: $out/build.log"; exit 1; }
cp build/plegma build/libplegma.so build/region_cases "$out/"
gzip -dc tests/data/regions/hifi_homopolymer_model.csv.gz > "$out/model.csv"
rm -rf "$out/golden" "$out/time.txt"
$pixi run -- python3 -I experiments/validate/golden.py "$out/plegma" "$out/libplegma.so" "$out/golden" 200 1 \
    "$out/model.csv" > "$out/golden.log" 2>&1 || { echo "golden.py failed: $out/golden.log"; exit 1; }
for c in "${chroms[@]}"; do
    run_timed "$c" "$out/time.txt" "$out/region_cases" --threads "$threads" --consensus \
        --write "$out/runall_$c.tsv" "$out/model.csv" "$regions/$c/named.fa" > /dev/null 2>&1 ||
        { echo "region_cases failed on $c"; exit 1; }
done
status=0
d=$(diff -rq "$base/golden" "$out/golden" | wc -l)
[ "$d" -eq 0 ] && echo "golden: identical" || { echo "golden: $d files differ (diff -r $base/golden $out/golden)"; status=1; }
for c in "${chroms[@]}"; do
    if cmp -s "$base/runall_$c.tsv" "$out/runall_$c.tsv"; then echo "$c: identical"
    else echo "$c: $(diff "$base/runall_$c.tsv" "$out/runall_$c.tsv" | grep -c "^>") cases differ"; status=1; fi
done
paste "$base/time.txt" "$out/time.txt" | awk "{printf \"%s  %s s -> %s s, %d -> %d MB\n\", \$1, \$2, \$7, \$4/1024, \$9/1024}"
exit $status
