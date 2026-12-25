#!/usr/bin/env bash
# Usage: bash benchmarks/momentum-simple-2026-12-25/compare-fine.sh /path/to/main/fvm [beta] [inlet-speed]
set -euo pipefail
cd "$(dirname "$0")/../.."
main=${1:?Pass the pristine main executable as an absolute path}
beta=${2:-0.5}
velocity=${3:-0.1}
if [[ ! $beta =~ ^0([.][0-9]+)?$ ]]; then
    echo "beta must be at least 0 and below 1" >&2
    exit 2
fi
if [[ ! $velocity =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)$ ]] ||
    ! awk -v u="$velocity" 'BEGIN { exit !(u > 0) }'; then
    echo "inlet-speed must be a positive number" >&2
    exit 2
fi
out="$PWD/benchmarks/momentum-simple-2026-12-25/fine-comparison"
[[ $beta == 0.5 ]] || out="$out-beta-$beta"
[[ $velocity == 0.1 ]] || out="$out-u-$velocity"
mkdir -p "$out"
for name in main momentum; do
    dir="$out/$name"
    mkdir -p "$dir"
    sed -e "s|^mesh .*|mesh $PWD/tests/meshes/flat_plate_fine.msh|" \
        -e "s|^output .*|output $dir/result.vtk|" \
        -e 's/^outerIter .*/outerIter 30000/' \
        -e "s/^patch left .*/patch left inlet $velocity 0/" \
        tests/simple/flat_plate_fine/case.txt > "$dir/case.txt"
    if [[ $name == momentum ]]; then
        printf '\nmomentumBeta %s\n' "$beta" >> "$dir/case.txt"
    fi
    exe="$PWD/fvm"
    [[ $name != main ]] || exe="$main"
    if ! "$exe" "$dir/case.txt" > "$dir/warmup.log" 2>&1; then
        echo "$name warm-up failed; measured runs will record the failure"
    fi
done
printf 'repeat,version,seconds,status,iterations\n' > "$out/timings.csv"
for rep in 1 2 3; do
    if ((rep % 2)); then names=(main momentum)
    else names=(momentum main); fi
    for name in "${names[@]}"; do
        dir="$out/$name"
        exe="$PWD/fvm"
        [[ $name != main ]] || exe="$main"
        log="$dir/run-$rep.log"
        status=0
        /usr/bin/time -f '%e' -o "$dir/time-$rep.txt" \
            "$exe" "$dir/case.txt" > "$log" 2>&1 || status=$?
        seconds=$(tail -n 1 "$dir/time-$rep.txt")
        iterations=$(sed -n 's/^SIMPLE converged in \([0-9]*\) iterations.*/\1/p' "$log")
        if [[ $status == 0 && -n $iterations ]] && ! grep -q '^warning:' "$log"; then
            python3 tests/simple/check.py blasius "$dir/result.vtk" --tol 0.15 --u0 "$velocity" \
                > "$dir/check-$rep.txt" 2>&1 || status=$?
            if [[ $name == momentum ]]; then
                python3 tests/simple/check.py same "$dir/result.vtk" \
                    --ref "$out/main/result.vtk" --tol 1e-6 \
                    > "$dir/same-$rep.txt" 2>&1 || status=$?
            fi
        elif [[ $status == 0 ]]; then
            status=1
        fi
        printf '%s,%s,%s,%s,%s\n' "$rep" "$name" "$seconds" "$status" "${iterations:-NA}" \
            | tee -a "$out/timings.csv"
    done
done
