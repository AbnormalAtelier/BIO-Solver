#!/usr/bin/env bash
# One timed fine-mesh run per Re / method, with independent main and implicit builds.
# Usage: bash benchmarks/implicit-momentum-sweep/run.sh /path/to/instrumented-main/fvm [amg|cg]
set -euo pipefail
cd "$(dirname "$0")/../.."
if ! grep -q 'static __global__ void recordMomentumStep' src/solver/simple/simple_implicit.cu; then
    echo "This benchmark requires the implicit momentum source and its built executable, not post-solve momentum." >&2
    exit 2
fi
main=${1:?Pass the main executable with passive inner-iteration counters}
pressure=${2:-amg}
case "$pressure" in
    amg|cg) ;;
    *) echo "pressure solver must be amg or cg" >&2; exit 2 ;;
esac
out="$PWD/benchmarks/implicit-momentum-sweep/results-$pressure"
if [[ -e "$out" ]]; then
    echo "Refusing to overwrite previous results: $out" >&2
    exit 2
fi
mkdir -p "$out"
git rev-parse main > "$out/main.commit"
git rev-parse HEAD > "$out/implicit-base.commit"
git diff HEAD -- src/solver/simple/simple.c src/solver/simple/simple_explicit.cu \
    src/solver/simple/simple_implicit.cu src/solver/simple/simple.h \
    src/solver/simple/momentum.h src/io/case.h src/io/case.c \
    > "$out/implicit-implementation.patch"
printf 'Re_L,inlet_speed,method,pressure_solver,wall_seconds,outer,inner_u,inner_v,inner_p,inner_total,status\n' \
    > "$out/timings.csv"

# Small unmeasured start-up checks for both executables before the timed sweep.
for name in main implicit-beta-0.25; do
    file="$out/warmup-$name"
    sed -e "s|^mesh .*|mesh $PWD/tests/meshes/quads.msh|" \
        -e "s|^output .*|output $file.vtk|" tests/simple/cavity/case.txt > "$file.txt"
    printf '\npSolver %s\n' "$pressure" >> "$file.txt"
    exe="$main"
    if [[ $name != main ]]; then
        exe="$PWD/fvm"
        printf 'momentumForm implicit\nmomentumBeta 0.25\n' >> "$file.txt"
    fi
    "$exe" "$file.txt" > "$file.log" 2>&1
    if grep -q 'warning:\|error:' "$file.log" || ! grep -q '^SIMPLE converged' "$file.log"; then
        cat "$file.log"
        exit 1
    fi
done

index=0
for reynolds in 1200 50000 100000 250000; do
    velocity=$(awk -v re="$reynolds" 'BEGIN { printf "%.17g", re * 0.001 / 12 }')
    if ((index % 2)); then names=(implicit-beta-0.25 main)
    else names=(main implicit-beta-0.25); fi
    for name in "${names[@]}"; do
        dir="$out/Re-$reynolds/$name"
        mkdir -p "$dir"
        sed -e "s|^mesh .*|mesh $PWD/tests/meshes/flat_plate_fine.msh|" \
            -e "s|^output .*|output $dir/result.vtk|" \
            -e 's/^outerIter .*/outerIter 30000/' \
            -e "s/^patch left .*/patch left inlet $velocity 0/" \
            tests/simple/flat_plate_fine/case.txt > "$dir/case.txt"
        printf '\npSolver %s\n' "$pressure" >> "$dir/case.txt"
        exe="$main"
        if [[ $name != main ]]; then
            exe="$PWD/fvm"
            printf 'momentumForm implicit\nmomentumBeta 0.25\n' >> "$dir/case.txt"
        fi
        code=0
        /usr/bin/time -f '%e' -o "$dir/time.txt" \
            "$exe" "$dir/case.txt" > "$dir/run.log" 2>&1 || code=$?
        seconds=$(tail -n 1 "$dir/time.txt")
        outer=NA iu=NA iv=NA ip=NA total=NA
        work=$(awk '/^SIMPLE work:/ { print $4, $6, $8, $10, $12 }' "$dir/run.log")
        if [[ -n $work ]]; then read -r outer iu iv ip total <<< "$work"; fi
        status=solver_error
        if grep -q 'error: SIMPLE diverged' "$dir/run.log"; then status=diverged
        elif grep -q 'warning: SIMPLE stopped after' "$dir/run.log"; then status=iteration_limit
        elif [[ $code == 0 ]] && grep -q '^SIMPLE converged' "$dir/run.log"; then
            status=converged
            if grep -q 'warning:' "$dir/run.log"; then status=converged_with_warnings; fi
            python3 tests/simple/check.py blasius "$dir/result.vtk" --tol 0.15 --u0 "$velocity" \
                > "$dir/blasius.txt" 2>&1 || true
        fi
        printf '%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n' \
            "$reynolds" "$velocity" "$name" "$pressure" "$seconds" \
            "$outer" "$iu" "$iv" "$ip" "$total" "$status" | tee -a "$out/timings.csv"
    done
    ref="$out/Re-$reynolds/main"
    target="$out/Re-$reynolds/implicit-beta-0.25"
    if grep -q '^SIMPLE converged' "$ref/run.log" && grep -q '^SIMPLE converged' "$target/run.log"; then
        python3 tests/simple/check.py same "$target/result.vtk" --ref "$ref/result.vtk" --tol 1e-6 \
            > "$target/same.txt" 2>&1 || true
    fi
    index=$((index + 1))
done
