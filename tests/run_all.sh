#!/usr/bin/env bash
# Run every test: the three groups (tests/<group>/run.sh), then the checks that belong to no group: the
# linear-solver unit tests, invalid case files and an inverted mesh.
# Usage: tests/run_all.sh [--no-build] [--long]     (--long also runs the flat plate against Blasius)
# Exit status 0 = all passed.
source "$(dirname "$0")/lib.sh" "$@"

groupArgs=(--no-build) # built once above
(( long )) && groupArgs+=(--long)
for g in diffusion convection_diffusion simple; do
    tests/$g/run.sh "${groupArgs[@]}" | grep -v "^all .* passed$" || fail=1
done

echo "== linear solvers (unit tests)"
if nvcc -O2 ${ARCH:--arch=native} -o build/test_linear tests/test_linear.cu src/solver/common/linear.cu -lcusparse -lcublas > /dev/null 2>&1; then
    build/test_linear || fail=1
else
    echo "FAIL could not build tests/test_linear.cu"; fail=1
fi

echo "== invalid input"
BCS=$'patch left fixedValue 1\npatch right fixedValue 0\npatch top zeroGradient\npatch bottom zeroGradient'
expect_error "bad-solver"          $'solver foo\nmesh quads.msh\n'"$BCS"
expect_error "no-fixed-value"      $'mesh quads.msh\npatch left zeroGradient\npatch right zeroGradient\npatch top zeroGradient\npatch bottom zeroGradient'
# values that make no sense are rejected by the case-file reader
expect_error "gamma-zero"          $'mesh quads.msh\ngamma 0\n'"$BCS"
# flow patches (wall | inlet | outlet) and scalar patches cannot be mixed up
expect_error "flow-patch-scalar"   $'mesh quads.msh\npatch left wall\npatch right wall\npatch top wall 1 0\npatch bottom wall'
expect_error "outlet-one-gradient" $'solver simple\nmu 0.01\nmesh quads.msh\npatch left inlet 1 0\npatch right outlet 0 1\npatch top wall\npatch bottom wall'
expect_error "scalar-patch-flow"   $'solver simple\nmu 0.01\nmesh quads.msh\n'"$BCS"
FLOW=$'solver simple\nmu 0.01\nmesh quads.msh\npatch left inlet 1 0\npatch right outlet 0\npatch bottom wall'
expect_error "symmetry-value"      "$FLOW"$'\npatch top symmetry 0'
# SIMPLE corrects non-orthogonality every outer iteration: a pass count would mean nothing
expect_error "simple-nonorth"      "$FLOW"$'\npatch top symmetry\nnonOrthCorrectors 2'
expect_error "ptol-one"            "$FLOW"$'\npatch top symmetry\npTolerance 1'
expect_error "ptol-scalar"         $'mesh quads.msh\npTolerance 0.1\n'"$BCS"
expect_error "psolver-bad"         "$FLOW"$'\npatch top symmetry\npSolver gamg'

# a mesh distorted so far that cells invert must stop the run with an error and write no result
mesh_inverted_test() {
    local dir; dir=$(mktemp -d)
    python3 tests/meshes/make_skewed_mesh.py "$QUADS" "$dir/plate.msh" 0.25
    printf 'mesh plate.msh\nnonOrthCorrectors 200\nnonOrthTolerance 1e-6\n%s\n' "$BCS" > "$dir/case.txt"
    local log status; log=$(./fvm "$dir/case.txt" 2>&1); status=$?
    printf '%-22s ' "mesh-inverted"
    if ! grep -q "^error: .*point away from their neighbour" <<< "$log"; then echo "FAIL expected 'error: ... point away from their neighbour'"; fail=1
    elif [[ $status == 0 || -e "$dir/result.vtk" ]]; then echo "FAIL an inverted mesh must stop the run"; fail=1
    else echo "PASS error as expected"; fi
    rm -rf "$dir"
}
mesh_inverted_test

finish "tests"
