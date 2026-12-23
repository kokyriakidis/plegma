#!/bin/bash
# tests/run.sh [TEST...]: build every tests/test_*.mojo (or the TESTs named, without .mojo) and the region cases'
# runner in parallel on all cores, then run them in parallel; each one's output in build/tests/<name>.log, a line per
# test, exit 1 if any failed to build or failed. The region cases (tests/data/regions) run last, on all cores, and
# tests/score_regions.py scores them with Aardvark.
set -u
cd "$(dirname "$0")/.."
mkdir -p build/tests
names=("$@")
[ ${#names[@]} -eq 0 ] && names=($(ls tests/test_*.mojo | xargs -n1 basename | sed 's/\.mojo$//') region_cases)
inc="-I . -I deps/sporos -I deps/karan -I tests"
cores=$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 1)
for n in "${names[@]}"; do rm -f build/tests/$n.failed build/tests/$n.log; done
export INC="$inc"
printf "%s\n" "${names[@]}" | xargs -P "$cores" -n 1 sh -c 'n="$1"; mojo build $INC "tests/$n.mojo" -o "build/tests/$n" > "build/tests/$n.build.log" 2>&1 || echo "$n" > "build/tests/$n.failed"' _
R=tests/data/regions
printf "%s\n" "${names[@]}" | grep -v '^region_cases$' | xargs -P "$cores" -n 1 sh -c     'n="$1"; [ -e "build/tests/$n.failed" ] || "./build/tests/$n" > "build/tests/$n.log" 2>&1 || echo "$n" > "build/tests/$n.failed"' _
if printf "%s\n" "${names[@]}" | grep -q '^region_cases$' && [ ! -e build/tests/region_cases.failed ]; then
    { ./build/tests/region_cases --threads "$cores" --consensus --write build/tests/regions.tsv         $R/hifi_homopolymer_model.csv.gz $R/cases.fa.gz &&
        python3 -I tests/score_regions.py $R build/tests/regions.tsv --threads "$cores"; }         > build/tests/region_cases.log 2>&1 || echo region_cases > build/tests/region_cases.failed
fi
status=0
for n in "${names[@]}"; do
    if [ -e build/tests/$n.failed ]; then
        status=1
        if [ -s build/tests/$n.log ]; then echo "FAIL  $n (build/tests/$n.log)"; else echo "BUILD $n (build/tests/$n.build.log)"; fi
    elif [ $n = region_cases ]; then
        echo "ok    $n  $(tail -2 build/tests/$n.log | tr '\n' ' ')"
    else
        echo "ok    $n  $(grep -h 'Summary' build/tests/$n.log | tail -1 | sed 's/Summary //')"
    fi
done
exit $status
