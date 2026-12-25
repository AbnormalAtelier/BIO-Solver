#!/usr/bin/env bash
# Sequential coarse-plate runs; timings include startup, mesh input and VTK output.
# Usage: bash benchmarks/momentum-simple-2026-12-25/run.sh [repeats, default 3]
set -euo pipefail
cd "$(dirname "$0")/../.."
out="$PWD/benchmarks/momentum-simple-2026-12-25"
repeats=${1:-3}
mkdir -p "$out/results"
for beta in 0 0.5 0.9; do
    dir="$out/results/beta-$beta"
    mkdir -p "$dir"
    sed -e "s|^mesh .*|mesh $PWD/tests/meshes/flat_plate.msh|" \
        -e "s|^output .*|output $dir/result.vtk|" \
        -e 's/^outerIter .*/outerIter 20000/' \
        tests/simple/flat_plate/case.txt > "$dir/case.txt"
    printf '\nmomentumBeta %s\n' "$beta" >> "$dir/case.txt"
done
printf 'repeat,beta,seconds,status,iterations\n' > "$out/timings.csv"
# One unmeasured warm-up of the ordinary SIMPLE path.
./fvm "$out/results/beta-0/case.txt" > "$out/results/warmup.log" 2>&1
for ((rep=1; rep<=repeats; ++rep)); do
    # Rotate order so startup/thermal effects do not always favor the same beta.
    case $((rep % 3)) in
        1) betas=(0 0.5 0.9) ;;
        2) betas=(0.5 0.9 0) ;;
        0) betas=(0.9 0 0.5) ;;
    esac
    for beta in "${betas[@]}"; do
        dir="$out/results/beta-$beta"
        log="$dir/run-$rep.log"
        status=0
        /usr/bin/time -f '%e' -o "$dir/time-$rep.txt" \
            ./fvm "$dir/case.txt" > "$log" 2>&1 || status=$?
        seconds=$(tail -n 1 "$dir/time-$rep.txt")
        iterations=$(sed -n 's/^SIMPLE converged in \([0-9]*\) iterations.*/\1/p' "$log")
        if [[ $status == 0 && -n $iterations ]] && ! grep -q '^warning:' "$log"; then
            python3 tests/simple/check.py blasius "$dir/result.vtk" --tol 0.15 \
                > "$dir/check-$rep.txt" 2>&1 || status=$?
            if [[ $beta != 0 && -f "$out/results/beta-0/result.vtk" ]]; then
                python3 tests/simple/check.py same "$dir/result.vtk" \
                    --ref "$out/results/beta-0/result.vtk" --tol 1e-6 \
                    > "$dir/same-$rep.txt" 2>&1 || status=$?
            fi
        elif [[ $status == 0 ]]; then
            status=1
        fi
        printf '%s,%s,%s,%s,%s\n' "$rep" "$beta" "$seconds" "$status" "${iterations:-NA}" \
            | tee -a "$out/timings.csv"
    done
done
