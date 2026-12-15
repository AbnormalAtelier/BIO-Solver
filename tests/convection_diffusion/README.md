# Convection-diffusion tests

    tests/convection_diffusion/run.sh              # builds ./fvm first
    tests/convection_diffusion/run.sh --no-build   # uses the existing ./fvm

Each case is a folder with a `case.txt` (`solver convectionDiffusion`); run one by hand with
`./fvm tests/convection_diffusion/basic/case.txt`. Meshes are in [../meshes/](../meshes/README.md).

| Case                 | Mesh        | Problem                                              | Exact solution | Tolerance |
|----------------------|-------------|------------------------------------------------------|----------------|-----------|
| `basic`              | `quads40`   | Pe = 5, flow along +x, 100 left / 0 right            | `100 - 100 (e^(Pe x) - 1)/(e^Pe - 1)` | 2.5 |
| `diagonal_triangles` | `triangles` | velocity (1, 1): flow crosses the zeroGradient top/bottom | same as `basic` (nothing varies in y) | 3.5 |
| `inflow_gradient`    | `quads`     | flow along -x, `phi(0) = 10`, `fixedGradient 50` at the inlet, Pe = -1 | `phi0 + (g/Pe) e^(-Pe) (e^(Pe x) - 1)` | 4.0 |
| `high_pe`            | `quads`     | Pe = 100 (cell Peclet 5): must stay bounded and monotone; large error is expected | same as `basic` | 25 |
| `source`             | `quads`     | Pe = 5, `source 1`, `phi = 0` left/right             | `-(s/(rho u)) (x - (e^(Pe x) - 1)/(e^Pe - 1))` | 0.045 |

Besides the error, this folder's `check.py` requires a bounded, monotone profile that does not vary in y (on triangles only the
bounds), and for `source` no variation in y.

Upwind is first order, so the `basic` error shrinks about 1/N as the mesh is refined (3.7 on 20x20, 2.0 on
40x40, 1.0 on 80x80, 0.5 on 160x160). `order-upwind` checks this: `basic` on 20x20 and 40x40 meshes made from
`quads.geo`, error ratio 1.6 to 2.2. Needs `gmsh`, skipped otherwise.
