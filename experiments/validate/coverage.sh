#!/bin/bash
# experiments/validate/coverage.sh OUT [CHROM...]: which blocks of the library each check runs (coverage.py).
# Copies the working tree to OUT/src, marks its blocks, builds everything gate.sh and `pixi run test-all` build, and
# runs them with a table each:
#   OUT/golden.cov   golden.py, as gate.sh runs it
#   OUT/regions.cov  the captured HG002 regions of each CHROM (default chr21; REGIONS as in gate.sh)
#   OUT/tests.cov    `pixi run test` (the unit tests and the region cases), the C API's tests, Python's, the fuzzer
# then prints the report: per file, and every block the gate (golden + regions) does not run, and every block
# nothing runs. A marked build is several times slower; its outputs are the unmarked build's.
set -u
out=$(realpath -m "$1")
shift
chroms=("$@")
[ ${#chroms[@]} -eq 0 ] && chroms=(chr21)
regions=${REGIONS:-/mnt/sdb/plegma-bench/regions}
pixi=${PIXI:-$HOME/.pixi/bin/pixi}
tree=$(realpath "$(dirname "$0")/../..")
mkdir -p "$out"
rsync -a --delete --exclude .git --exclude build --exclude .pixi "$tree/" "$out/src/"
ln -sfn "$tree/.pixi" "$out/src/.pixi"
cd "$out/src"
python3 -I experiments/validate/coverage.py instrument . && cc -O2 -fPIC -c cov.c -o cov.o || exit 1
# Every `mojo build` of the copy links the table's code.
sed -i "s|mojo build |mojo build -Xlinker $out/src/cov.o |g" pixi.toml tests/run.sh
rm -f "$out"/*.cov "$out/tests.log"
$pixi run build-cli > "$out/build.log" 2>&1 && $pixi run build-capi >> "$out/build.log" 2>&1 &&
    $pixi run build-region-cases >> "$out/build.log" 2>&1 || { echo "build failed: $out/build.log"; exit 1; }
zcat tests/data/regions/hifi_homopolymer_model.csv.gz > "$out/model.csv"
PLEGMA_COV="$out/golden.cov" $pixi run -- python3 -I experiments/validate/golden.py build/plegma build/libplegma.so \
    "$out/golden" 200 1 "$out/model.csv" > "$out/golden.log" 2>&1 || { echo "golden.py failed: $out/golden.log"; exit 1; }
for c in "${chroms[@]}"; do
    PLEGMA_COV="$out/regions.cov" build/region_cases --threads "$(nproc)" --consensus --write "$out/runall_$c.tsv" \
        "$out/model.csv" "$regions/$c/named.fa" > /dev/null 2>&1 || { echo "region_cases failed on $c"; exit 1; }
done
# test-all without the static library's tests (the same code as the shared one, linked without the table).
export PLEGMA_COV="$out/tests.cov"
for t in "run test" "run test-capi" "run test-python" "run -- python3 -I experiments/validate/fuzz.py build/plegma build/fuzz 300"; do
    $pixi $t >> "$out/tests.log" 2>&1 || echo "failed: pixi $t ($out/tests.log)"
done
unset PLEGMA_COV
python3 -I experiments/validate/coverage.py report . golden="$out/golden.cov" regions="$out/regions.cov" \
    tests="$out/tests.cov" > "$out/report.txt"
python3 -I experiments/validate/coverage.py report . golden="$out/golden.cov" regions="$out/regions.cov" \
    --missing golden+regions | sed -n '/^marked by none/,$p' > "$out/gate_missing.txt"
python3 -I experiments/validate/coverage.py report . golden="$out/golden.cov" regions="$out/regions.cov" \
    tests="$out/tests.cov" --missing golden+regions+tests | sed -n '/^marked by none/,$p' > "$out/all_missing.txt"
cat "$out/report.txt"
unbuilt=$(grep -c '^BUILD' "$out/tests.log")
[ "$unbuilt" -eq 0 ] || echo "WARNING: $unbuilt tests did not build marked ($out/tests.log): what only they run counts as unrun"
echo "the gate misses $(($(wc -l < "$out/gate_missing.txt") - 1)) blocks ($out/gate_missing.txt); every check together $(($(wc -l < "$out/all_missing.txt") - 1)) ($out/all_missing.txt)"
