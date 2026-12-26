#!/usr/bin/env bash
# Reuse saved main rows; run the low-alpha pairs or one specified alphaU/alphaP pair.
# Usage: bash benchmarks/implicit-momentum-sweep/run_low_alpha.sh [beta [alphaU alphaP]]
set -euo pipefail
cd "$(dirname "$0")/../.."
if (( $# != 0 && $# != 1 && $# != 3 )); then
    echo "usage: $0 [beta [alphaU alphaP]]" >&2
    exit 2
fi
beta=${1:-0.9}
if [[ ! $beta =~ ^0([.][0-9]+)?$ ]]; then
    echo "beta must be at least 0 and below 1" >&2
    exit 2
fi
specific=0
if (( $# == 3 )); then
    specific=1
    requestedU=$2 requestedP=$3
    for value in "$requestedU" "$requestedP"; do
        if [[ ! $value =~ ^([0-9]+([.][0-9]*)?|[.][0-9]+)$ ]] ||
            ! awk -v a="$value" 'BEGIN { exit !(a > 0 && a <= 1) }'; then
            echo "alphaU and alphaP must be above 0 and at most 1" >&2
            exit 2
        fi
    done
fi
if ! grep -q 'static __global__ void recordMomentumStep' src/solver/simple/simple_implicit.cu; then
    echo "Requires the implicit momentum implementation and its built executable." >&2
    exit 2
fi
base="$PWD/benchmarks/implicit-momentum-sweep"
baseline="$base/results-amg/timings.csv"
out="$base/results-amg-beta-$beta-low-alpha"
if (( specific )); then out="$base/results-amg-beta-$beta-alphaU-$requestedU-alphaP-$requestedP"; fi
[[ -f $baseline ]] || { echo "Missing saved baseline: $baseline" >&2; exit 2; }
if [[ -e $out ]]; then
    echo "Refusing to overwrite existing results: $out" >&2
    exit 2
fi
mkdir -p "$out"
sha256sum "$baseline" > "$out/baseline.sha256"
sha256sum fvm > "$out/executable.sha256"
git rev-parse HEAD > "$out/implicit-base.commit"
git diff HEAD -- src/solver/simple/simple.c src/solver/simple/simple_explicit.cu \
    src/solver/simple/simple_implicit.cu src/solver/simple/simple.h \
    src/solver/simple/momentum.h src/io/case.h src/io/case.c \
    > "$out/implicit-implementation.patch"
printf '%s\n' 'Re_L,inlet_speed,method,beta,alphaU,alphaP,pressure_solver,wall_seconds,outer,inner_u,inner_v,inner_p,inner_total,status,measurement' \
    > "$out/timings.csv"

# Short unmeasured startup check, using the already-tested cavity configuration.
sed -e "s|^mesh .*|mesh $PWD/tests/meshes/quads.msh|" \
    -e "s|^output .*|output $out/warmup.vtk|" tests/simple/cavity/case.txt > "$out/warmup.txt"
printf '\npSolver amg\nmomentumForm implicit\nmomentumBeta 0.25\n' >> "$out/warmup.txt"
./fvm "$out/warmup.txt" > "$out/warmup.log" 2>&1
if grep -q 'warning:\|error:' "$out/warmup.log" || ! grep -q '^SIMPLE converged' "$out/warmup.log"; then
    cat "$out/warmup.log"
    exit 1
fi

index=0
for reynolds in 1200 50000 100000 250000; do
    # Baseline remains alphaU=0.7, alphaP=0.3, beta=0; no baseline rerun.
    awk -F, -v re="$reynolds" '
        $1==re && $3=="main" {
            print $1 "," $2 ",main,0,0.7,0.3," $4 "," $5 "," $6 "," $7 "," $8 "," $9 "," $10 "," $11 ",reused_baseline"
            n++
        }
        END { if (n != 1) exit 1 }
    ' "$baseline" | tee -a "$out/timings.csv"
    velocity=$(awk -v re="$reynolds" 'BEGIN { printf "%.17g", re * 0.001 / 12 }')
    if (( specific )); then pairs=("$requestedU:$requestedP")
    elif ((index % 2)); then pairs=("0.05:0.05" "0.1:0.1")
    else pairs=("0.1:0.1" "0.05:0.05"); fi
    for pair in "${pairs[@]}"; do
        IFS=: read -r alphaU alphaP <<< "$pair"
        if [[ $alphaU == "$alphaP" ]]; then method="implicit-beta-$beta-alpha-$alphaU"
        else method="implicit-beta-$beta-alphaU-$alphaU-alphaP-$alphaP"; fi
        dir="$out/Re-$reynolds/$method"
        mkdir -p "$dir"
        sed -e "s|^mesh .*|mesh $PWD/tests/meshes/flat_plate_fine.msh|" \
            -e "s|^output .*|output $dir/result.vtk|" \
            -e 's/^outerIter .*/outerIter 30000/' \
            -e "s/^alphaU .*/alphaU $alphaU/" \
            -e "s/^alphaP .*/alphaP $alphaP/" \
            -e "s/^patch left .*/patch left inlet $velocity 0/" \
            tests/simple/flat_plate_fine/case.txt > "$dir/case.txt"
        printf '\npSolver amg\nmomentumForm implicit\nmomentumBeta %s\n' "$beta" >> "$dir/case.txt"
        code=0
        /usr/bin/time -f '%e' -o "$dir/time.txt" \
            ./fvm "$dir/case.txt" > "$dir/run.log" 2>&1 || code=$?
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
            ref="$base/results-amg/Re-$reynolds/main/result.vtk"
            if [[ -f $ref ]]; then
                python3 tests/simple/check.py same "$dir/result.vtk" --ref "$ref" --tol 1e-6 \
                    > "$dir/same.txt" 2>&1 || true
            fi
        fi
        printf '%s,%s,%s,%s,%s,%s,amg,%s,%s,%s,%s,%s,%s,%s,new_run\n' \
            "$reynolds" "$velocity" "$method" "$beta" "$alphaU" "$alphaP" "$seconds" \
            "$outer" "$iu" "$iv" "$ip" "$total" "$status" | tee -a "$out/timings.csv"
    done
    index=$((index + 1))
done
sha256sum -c "$out/baseline.sha256" > "$out/baseline-verification.txt"
awk -F, '
    BEGIN { print "Re,method,convergence_status,wall_clock_seconds,outer,total_inner,inner_u,inner_v,pressure_PCG" }
    NR > 1 { print $1 "," $3 "," $14 "," $8 "," $9 "," $13 "," $10 "," $11 "," $12 }
' "$out/timings.csv" > "$out/table.csv"
