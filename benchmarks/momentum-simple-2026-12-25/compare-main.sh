#!/usr/bin/env bash
# Usage: bash benchmarks/momentum-simple-2026-12-25/compare-main.sh /path/to/main/fvm
set -euo pipefail
cd "$(dirname "$0")/../.."
main=${1:?Pass the pristine main executable as an absolute path}
out="$PWD/benchmarks/momentum-simple-2026-12-25/main-comparison"
mkdir -p "$out"
for name in main current-zero momentum; do
    dir="$out/$name"
    mkdir -p "$dir"
    sed -e "s|^mesh .*|mesh $PWD/tests/meshes/flat_plate.msh|" \
        -e "s|^output .*|output $dir/result.vtk|" \
        -e 's/^outerIter .*/outerIter 20000/' \
        tests/simple/flat_plate/case.txt > "$dir/case.txt"
    case "$name" in
        current-zero) printf '\nmomentumBeta 0\n' >> "$dir/case.txt" ;;
        momentum) printf '\nmomentumBeta 0.5\n' >> "$dir/case.txt" ;;
    esac
    exe="$PWD/fvm"
    [[ $name != main ]] || exe="$main"
    "$exe" "$dir/case.txt" > "$dir/warmup.log" 2>&1
done
printf 'repeat,version,seconds,status,iterations\n' > "$out/timings.csv"
for rep in 1 2 3; do
    case $rep in
        1) names=(main current-zero momentum) ;;
        2) names=(current-zero momentum main) ;;
        3) names=(momentum main current-zero) ;;
    esac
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
            python3 tests/simple/check.py blasius "$dir/result.vtk" --tol 0.15 \
                > "$dir/check-$rep.txt" 2>&1 || status=$?
            if [[ $name != main ]]; then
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
