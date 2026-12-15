#!/usr/bin/env bash
# Diffusion tests: every case in this folder against its exact solution, the order of accuracy, and the
# non-orthogonal correction's warnings. Usage: tests/diffusion/run.sh [--no-build]
source "$(dirname "$0")/../lib.sh" "$@"

echo "== diffusion"
run_case diffusion/poisson  poisson 1e-4
# non-zero fixedGradient with the diffusion solver, on triangles: phi = 10 + 50 x
run_case diffusion/gradient linear  1e-3 --a 10 --b 50
# distorted quads: the non-orthogonal correction must recover the linear field
run_case diffusion/skewed   linear  1e-6

# second-order diffusion: halving h quarters the error
order_test order-diffusion diffusion/poisson tests/meshes/quads.geo N 21 41 3.6 4.4 poisson

# too few correctors on the distorted mesh -> warning; a tolerance instead of a fixed count -> converges quietly
expect_warning nonorth-unconverged diffusion/skewed 's/^nonOrthCorrectors.*/nonOrthCorrectors 1/' "non-orthogonal correction not converged"
nonorth_tolerance_test() {
    local dir; dir=$(mktemp -d)
    cp tests/diffusion/skewed/plate.msh "$dir/"
    sed 's/^nonOrthCorrectors.*/nonOrthCorrectors 100\nnonOrthTolerance 1e-8/' tests/diffusion/skewed/case.txt > "$dir/case.txt"
    local log; log=$(./fvm "$dir/case.txt" 2>&1)
    local passes; passes=$(grep -c "pass" <<< "$log")
    printf '%-22s ' "nonorth-tolerance"
    if grep -q "^warning" <<< "$log"; then echo "FAIL unexpected warning"; fail=1
    elif (( passes >= 101 )); then echo "FAIL did not stop early ($passes passes)"; fail=1
    else python3 tests/diffusion/check.py linear "$dir/result.vtk" --tol 1e-5 | sed "s/\$/  (stopped after $passes of 101 passes)/" ; [[ ${PIPESTATUS[0]} == 0 ]] || fail=1; fi
    rm -rf "$dir"
}
nonorth_tolerance_test

finish "diffusion tests"
