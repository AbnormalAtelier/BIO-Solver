#!/usr/bin/env bash
# SIMPLE tests: the cavity, channels and (with --long) flat plate against reference data, answers that must not
# depend on alphaU or the pressure solver, the order of accuracy, and divergence.
# Usage: tests/simple/run.sh [--no-build] [--long]
source "$(dirname "$0")/../lib.sh" "$@"

echo "== SIMPLE"
momentum_test=$(mktemp)
if "${CC:-gcc}" -std=c99 -O2 -Wall -Wextra tests/simple/test_momentum.c -lm -o "$momentum_test" &&
    "$momentum_test"; then :
else fail=1; fi
rm -f "$momentum_test"
bash tests/simple/test_implicit_momentum.sh || fail=1
# Re = 100 lid-driven cavity, 20x20: first-order upwind is ~0.04 off Ghia here (a sign error is off by > 0.2)
run_case simple/cavity       cavity  0.05
# channel on triangles (non-orthogonal faces): 0.016; 0.030 without the Rhie-Chow and viscous corrections
run_case simple/channel      channel 0.02
# its lower half turned by 30 degrees, symmetry on the centreline (an oblique plane): 0.004
run_case simple/channel_half channel 0.01 --angle 30
# the converged answer must not depend on alphaU: the cavity with alphaU 0.5 against the run above (0.7).
# Without Majumdar's correction in the face flux they differ by 0.013.
same_as_case "cavity alphaU 0.5 = 0.7" simple/cavity 1e-6 -e 's/^alphaU.*/alphaU 0.5/'
same_as_case "cavity momentumBeta 0 = default" simple/cavity 1e-12 -e '$a momentumBeta 0'
same_as_case "cavity momentumBeta 0.5 = default" simple/cavity 1e-6 -e '$a momentumBeta 0.5'
same_as_case "explicit selector = default" simple/cavity 1e-12 -e '$a momentumForm explicit'
same_as_case "implicit beta 0 = vanilla" simple/cavity 1e-10 -e '$a momentumForm implicit\nmomentumBeta 0'
same_as_case "implicit beta 0.25 = vanilla" simple/cavity 1e-6 -e '$a momentumForm implicit\nmomentumBeta 0.25'
# 'pSolver amg' (AmgX) must converge to the same answer as CG; only when ./fvm was built with AmgX (./build.sh amgx)
if ldd ./fvm 2> /dev/null | grep -q libamgx; then
    same_as_case "cavity pSolver amg = cg" simple/cavity 1e-5 -e '$a pSolver amg'
    same_as_case "implicit beta 0.25 AMG = vanilla" simple/cavity 1e-6 \
        -e '$a momentumForm implicit\nmomentumBeta 0.25\npSolver amg'
else printf '%-38s SKIP (built without AmgX)\n' "cavity pSolver amg = cg"; fi
# flat plate with free stream ahead of it: displacement thickness against Blasius at x = 3, 6, 10: 0.106
# (the inlet on the leading edge, without the free-stream section: 0.53)
if (( long )); then run_case simple/flat_plate blasius 0.15
else printf '%-38s SKIP (slow; run with --long)\n' "simple/flat_plate"; fi

# first-order upwind against Ghia: 20x20 -> 40x40 measured 2.07
order_test order-simple simple/cavity tests/meshes/quads.geo N 21 41 1.6 2.5 cavity

# SIMPLE that blows up (alphaU 0.9 is too aggressive for the cavity) must stop early with an error and write no result
expect_error "simple-diverged" $'solver simple\nmu 0.01\nalphaU 0.9\ntolerance 1e-3\nmaxIter 1000\nmesh quads.msh\npatch top wall 1 0\npatch left wall\npatch right wall\npatch bottom wall'
expect_error "implicit beta 0.5 divergence" $'solver simple\nmu 0.01\nmomentumForm implicit\nmomentumBeta 0.5\nalphaU 0.7\nalphaP 0.3\nouterIter 2000\ntolerance 1e-3\nmaxIter 1000\nmesh quads.msh\npatch top wall 1 0\npatch left wall\npatch right wall\npatch bottom wall'
expect_error "bad momentumForm" $'solver simple\nmu 0.01\nmomentumForm unknown\nmesh quads.msh'
expect_error "missing momentumForm" $'solver simple\nmu 0.01\nmomentumForm\nmesh quads.msh'
expect_error "form needs SIMPLE" $'mesh quads.msh\nmomentumForm implicit'
for beta in -0.1 1 nan inf; do
    expect_error "momentumBeta $beta" "solver simple
mu 0.01
momentumBeta $beta
mesh quads.msh"
done

finish "SIMPLE tests"
