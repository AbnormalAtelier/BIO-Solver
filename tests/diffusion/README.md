# Diffusion tests

    tests/diffusion/run.sh              # builds ./fvm first
    tests/diffusion/run.sh --no-build   # uses the existing ./fvm

Each case is a folder with a `case.txt` (`solver diffusion`); run one by hand with
`./fvm tests/diffusion/poisson/case.txt`. Meshes are in [../meshes/](../meshes/README.md); only `skewed` has its
own `plate.msh`.

| Case       | Mesh        | Problem                                              | Exact solution         | Tolerance |
|------------|-------------|------------------------------------------------------|------------------------|-----------|
| `poisson`  | `quads80`   | `div(grad phi) = -1`, `phi = 0` on all sides         | centre value 0.0736713 | 1e-4      |
| `gradient` | `triangles` | `phi(0) = 10`, `fixedGradient 50` on the right, zero gradient top/bottom | `phi = 10 + 50 x` | 1e-3 |
| `skewed`   | `plate.msh`: `quads` distorted by `tests/meshes/make_skewed_mesh.py` | 100 left / 0 right, 20 correctors | `phi = 100 (1 - x)` | 1e-6 |

The script also checks:
- `order-diffusion`: `poisson` on 20x20 and 40x40 meshes made from `quads.geo`; the error ratio must be 3.6 to
  4.4 (second order: halving h quarters the error). Needs `gmsh`, skipped otherwise.
- `nonorth-unconverged`: `skewed` with 1 correction pass must print a warning.
- `nonorth-tolerance`: `skewed` with `nonOrthTolerance 1e-8` must stop early, without a warning, and be accurate.
