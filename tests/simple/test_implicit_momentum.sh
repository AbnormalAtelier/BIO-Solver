#!/usr/bin/env bash
# At zero history, implicit momentum must equal ordinary SIMPLE with both
# alpha values multiplied by (1-beta). A post-solve velocity blend does not.
set -euo pipefail
cd "$(dirname "$0")/../.."
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
for pressure in cg amg; do
    if [[ $pressure == amg ]] && ! ldd ./fvm 2>/dev/null | grep -q libamgx; then
        echo "SKIP implicit momentum AMG integration: built without AmgX"
        continue
    fi
    for beta in 0.25 0.5; do
        alphaU=$(awk -v b="$beta" 'BEGIN { printf "%.17g", 0.7 * (1-b) }')
        alphaP=$(awk -v b="$beta" 'BEGIN { printf "%.17g", 0.3 * (1-b) }')
        for mode in ordinary implicit; do
            file="$dir/$pressure-$beta-$mode"
            sed -e "s|^mesh .*|mesh $PWD/tests/meshes/quads.msh|" \
                -e "s|^output .*|output $file.vtk|" -e 's/^outerIter .*/outerIter 1/' \
                tests/simple/cavity/case.txt > "$file.txt"
            printf '\npSolver %s\n' "$pressure" >> "$file.txt"
            if [[ $mode == ordinary ]]; then
                printf 'alphaU %s\nalphaP %s\n' "$alphaU" "$alphaP" >> "$file.txt"
            else
                printf 'momentumForm implicit\nmomentumBeta %s\n' "$beta" >> "$file.txt"
            fi
            ./fvm "$file.txt" > "$file.log" 2>&1
            if grep -E 'error:|warning:' "$file.log" | grep -v 'warning: SIMPLE stopped after 1 iterations'; then
                cat "$file.log"
                exit 1
            fi
        done
        printf 'implicit momentum first step, %s beta %s: ' "$pressure" "$beta"
        python3 tests/simple/check.py same "$dir/$pressure-$beta-implicit.vtk" \
            --ref "$dir/$pressure-$beta-ordinary.vtk" --tol 1e-12
    done
done

# Equal scaled stopping thresholds need not imply equal absolute field errors.
# Compare the rotated symmetry case at tighter stopping criteria, without
# weakening its absolute agreement threshold.
for mode in ordinary implicit; do
    file="$dir/half-$mode"
    sed -e "s|^mesh .*|mesh $PWD/tests/meshes/channel_half.msh|" \
        -e "s|^output .*|output $file.vtk|" \
        -e 's/^outerIter .*/outerIter 10000/' \
        -e 's/^outerTolerance .*/outerTolerance 1e-9/' \
        tests/simple/channel_half/case.txt > "$file.txt"
    if [[ $mode == implicit ]]; then printf '\nmomentumForm implicit\nmomentumBeta 0.25\n' >> "$file.txt"; fi
    ./fvm "$file.txt" > "$file.log" 2>&1
    if grep -q 'warning:\|error:' "$file.log" || ! grep -q '^SIMPLE converged' "$file.log"; then
        cat "$file.log"
        exit 1
    fi
done
printf 'implicit half-channel beta 0.25, outerTolerance 1e-9: '
python3 tests/simple/check.py same "$dir/half-implicit.vtk" --ref "$dir/half-ordinary.vtk" --tol 1e-6
