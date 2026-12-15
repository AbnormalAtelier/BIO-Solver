#!/usr/bin/env bash
# Convection-diffusion tests: every case in this folder against its exact solution, and the order of accuracy.
# Usage: tests/convection_diffusion/run.sh [--no-build]
source "$(dirname "$0")/../lib.sh" "$@"

echo "== convection-diffusion"
run_case convection_diffusion/basic              convection          2.5   --pe 5
# non-zero fixedGradient at the inlet
run_case convection_diffusion/inflow_gradient    convection_gradient 4.0   --pe -1 --phi0 10 --g 50
# diagonal flow on triangles, crossing the zeroGradient top/bottom patches
run_case convection_diffusion/diagonal_triangles convection          3.5   --pe 5 --unstructured 1
# Pe = 100: unresolved boundary layer, large error by design; must stay bounded and monotone
run_case convection_diffusion/high_pe            convection          25    --pe 100
# non-zero source with convection (checks the sign convention of 'source')
run_case convection_diffusion/source             convection_source   0.045 --pe 5 --su 1

# first-order upwind: halving h halves the error
order_test order-upwind convection_diffusion/basic tests/meshes/quads.geo N 21 41 1.6 2.2 convection --pe 5

finish "convection-diffusion tests"
