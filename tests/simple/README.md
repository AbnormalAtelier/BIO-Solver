# SIMPLE tests

    tests/simple/run.sh              # builds ./fvm first
    tests/simple/run.sh --no-build   # uses the existing ./fvm
    tests/simple/run.sh --long       # also the flat plate against Blasius (about 13 s more)

Each case is a folder with a `case.txt` (`solver simple`); run one by hand with
`./fvm tests/simple/cavity/case.txt`. Meshes are in [../meshes/](../meshes/README.md).

| Case              | Mesh              | Problem                                              | Checked against |
|-------------------|-------------------|------------------------------------------------------|-----------------|
| `cavity`          | `quads`           | lid-driven cavity, Re = 100 (lid `wall 1 0` on top, no outlet) | Ghia et al. (1982) centrelines |
| `cavity40`        | `quads40`         | the same on 40x40                                    | not run by the tests (`order-simple` makes its own 40x40 mesh) |
| `channel`         | `channel`         | channel 3 x 1 on triangles, `inlet 1 0` left, `outlet 0` right, walls, `mu 1` (Re = 1) | fully developed `u = 6 y (1 - y)`, `v = 0`, `dp/dx = -12` |
| `channel_half`    | `channel_half`    | its lower half, turned by 30 degrees, `symmetry` on the centreline | the same, in the channel's frame |
| `flat_plate`      | `flat_plate`      | laminar flat plate, 12 x 2, plus 2 of free stream ahead of it (`symmetry` floor); `inlet 0.1 0` left, `wall` on the plate, `outlet 0` top and right, `mu 0.001` (Re_L = 1200) | Blasius displacement thickness at x = 3, 6, 10 |
| `flat_plate_fine` | `flat_plate_fine` | the same on the finer mesh                           | not run by the tests |

What each check guards:

| Check | What | Result | Tolerance | Before the fix it guards |
|-------|------|--------|-----------|--------------------------|
| `cavity` | Ghia centrelines | 0.038 | 0.05 | a sign error is off by > 0.2 |
| `channel` (triangles) | Poiseuille `u`, `v`, `dp/dx` | 0.016 | 0.02 | 0.030 with Rhie-Chow along `S` and no viscous non-orthogonal correction |
| `channel_half` (turned 30 degrees, `symmetry`) | the same, in the channel's frame | 0.004 | 0.01 | `symmetry` did not exist |
| `flat_plate` (`--long`) | Blasius displacement thickness at x = 3, 6, 10 (relative) | 0.106 | 0.15 | 0.53 with the inlet on the leading edge |
| `cavity alphaU 0.5 = 0.7` | `same`: the cavity at `alphaU 0.5` against the `alphaU 0.7` run | 1e-8 | 1e-6 | 0.013 without Majumdar's correction |
| `momentum` | C99 unit test: pressure EMA, implicit coupled equations, history source and face consistency | roundoff | 1e-12 | - |
| `cavity momentumBeta 0 = default` | `same`: explicit zero history coefficient preserves the default answer | 0 | 1e-12 | - |
| `cavity momentumBeta 0.5 = default` | `same`: history relaxation converges to the same answer | 1.4e-7 | 1e-6 | - |
| explicit selector | `momentumForm explicit` preserves the default | checked | 1e-12 | - |
| implicit beta zero | both named implementations agree with vanilla | checked | 1e-10 | - |
| implicit first step | zero history equals ordinary SIMPLE with both alphas multiplied by \(1-\beta\); CG and AMG | roundoff | 1e-12 | a post-solve blend is different |
| implicit cavity beta 0.25 | same steady state, CG and AMG | checked | 1e-6 | - |
| implicit half-channel beta 0.25 | both solves at outerTolerance 1e-9 | about 4.4e-7 | 1e-6 | equal loose stops do not imply equal field errors |
| implicit cavity beta 0.5 | known unstable parameters must stop without output | rejected | - | - |
| invalid momentumForm | unknown, missing, and non-SIMPLE use rejected | checked | - | - |
| invalid `momentumBeta` | negative, 1, NaN and infinity must be rejected | - | - | - |
| `cavity pSolver amg = cg` | `same`: the cavity with AmgX against the CG run (skipped if `./fvm` has no AmgX) | 3e-8 | 1e-5 | - |
| `order-simple` | the cavity on 20x20 and 40x40 meshes from `quads.geo`, error ratio (needs `gmsh`) | 2.06 | 1.6 .. 2.5 | first-order upwind: about 2 |
| `simple-diverged` | the cavity with `alphaU 0.9` diverges: must stop early with an error, no result | - | - | - |

The cavity's Ghia error is 0.039 on 20x20 and 0.019 on 40x40, a ratio of about 2 (first-order upwind).

The flat plate starts 2 downstream of the inlet. With the inlet on the leading edge (the first version of this
case), the fixed inlet velocity cannot respond to the plate: the pressure rise in front of the plate sits on
the inlet, the free stream leaves 2-6% faster than it came in, and the boundary layer was 17-52% thinner than
Blasius. With the free-stream section ahead of the plate the displacement thickness is within 11% of Blasius at
x = 3 (Re_x = 300, where Blasius, the large-Re limit, is itself only approximate), 3% at x = 6 and 1% at x = 10.
It takes about 3700 SIMPLE iterations (about 13 s): with a slip floor ahead of the plate, nothing but the
pressure holds the flow there, and SIMPLE converges that part slowly.
