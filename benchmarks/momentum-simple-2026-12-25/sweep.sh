#!/usr/bin/env bash
# One timed fine-mesh run for each Reynolds number / relaxation combination.
# Usage: bash benchmarks/momentum-simple-2026-12-25/sweep.sh /path/to/instrumented-main/fvm [cg|amg]
set -euo pipefail
cd "$(dirname "$0")/../.."
main=${1:?Pass the instrumented main executable as an absolute path}
pressure=${2:-cg}
case "$pressure" in
    cg|amg) ;;
    *) echo "pressure solver must be cg or amg" >&2; exit 2 ;;
esac
out="$PWD/benchmarks/momentum-simple-2026-12-25/reynolds-sweep"
[[ $pressure == cg ]] || out="$out-$pressure"
mkdir -p "$out"
if [[ -e "$out/timings.csv" ]]; then
    echo "Existing sweep results: $out. Use a new output directory to rerun." >&2
    exit 2
fi
printf 'Re_L,inlet_speed,version,wall_seconds,outer,inner_u,inner_v,inner_p,inner_total,status\n' > "$out/timings.csv"
index=0
for reynolds in 1200 50000 100000 250000; do
    velocity=$(awk -v re="$reynolds" 'BEGIN { printf "%.17g", re * 0.001 / 12 }')
    case $((index % 3)) in
        0) names=(main beta-0.25 beta-0.5) ;;
        1) names=(beta-0.25 beta-0.5 main) ;;
        2) names=(beta-0.5 main beta-0.25) ;;
    esac
    for name in "${names[@]}"; do
        dir="$out/Re-$reynolds/$name"
        mkdir -p "$dir"
        # An old file must never be mistaken for a newly converged solution.
        if [[ -e "$dir/case.txt" ]]; then
            echo "Existing sweep case: $dir. Use a new output directory to rerun." >&2
            exit 2
        fi
        sed -e "s|^mesh .*|mesh $PWD/tests/meshes/flat_plate_fine.msh|" \
            -e "s|^output .*|output $dir/result.vtk|" \
            -e 's/^outerIter .*/outerIter 30000/' \
            -e "s/^patch left .*/patch left inlet $velocity 0/" \
            tests/simple/flat_plate_fine/case.txt > "$dir/case.txt"
        printf '\npSolver %s\n' "$pressure" >> "$dir/case.txt"
        exe="$PWD/fvm"
        if [[ $name == main ]]; then exe="$main"
        else printf '\nmomentumBeta %s\n' "${name#beta-}" >> "$dir/case.txt"; fi
        code=0
        /usr/bin/time -f '%e' -o "$dir/time.txt" \
            "$exe" "$dir/case.txt" > "$dir/run.log" 2>&1 || code=$?
        seconds=$(tail -n 1 "$dir/time.txt")
        outer=NA iu=NA iv=NA ip=NA total=NA
        read -r outer iu iv ip total < <(
            awk '/^SIMPLE work:/ { print $4, $6, $8, $10, $12 }' "$dir/run.log"
        ) || true
        status=solver_error
        if grep -q 'error: SIMPLE diverged' "$dir/run.log"; then status=diverged
        elif grep -q 'warning: SIMPLE stopped after' "$dir/run.log"; then status=iteration_limit
        elif [[ $code == 0 ]] && grep -q '^SIMPLE converged' "$dir/run.log"; then
            status=converged
            # stderr can be interleaved with a buffered stdout line.
            if grep -q 'warning:' "$dir/run.log"; then status=converged_with_warnings; fi
            python3 tests/simple/check.py blasius "$dir/result.vtk" --tol 0.15 --u0 "$velocity" \
                > "$dir/blasius.txt" 2>&1 || true
        fi
        printf '%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n' \
            "$reynolds" "$velocity" "$name" "$seconds" "$outer" "$iu" "$iv" "$ip" "$total" "$status" \
            | tee -a "$out/timings.csv"
    done
    ref="$out/Re-$reynolds/main"
    if grep -q '^SIMPLE converged' "$ref/run.log" && [[ -e "$ref/result.vtk" ]]; then
        for name in beta-0.25 beta-0.5; do
            dir="$out/Re-$reynolds/$name"
            if grep -q '^SIMPLE converged' "$dir/run.log" && [[ -e "$dir/result.vtk" ]]; then
                python3 tests/simple/check.py same "$dir/result.vtk" \
                    --ref "$ref/result.vtk" --tol 1e-6 > "$dir/same.txt" 2>&1 || true
            fi
        done
    fi
    index=$((index + 1))
done
