# CUDA FVM solver (2D, steady)

Cell-centred finite-volume solver for steady 2D problems on unstructured Gmsh meshes (triangles and quads).
Matrix assembly and the linear solves run on the GPU. Three solvers, chosen by the `solver` keyword in the
case file:

| `solver`              | Solves                                                     | Linear solver |
|-----------------------|------------------------------------------------------------|---------------|
| `diffusion` (default) | `div(gamma grad phi) = source`                             | PCG, ILU(0) |
| `convectionDiffusion` | `div(gamma grad phi) - div(rho u phi) = source`, uniform `u`, first-order upwind | BiCGStab, Jacobi |
| `simple`              | steady incompressible flow (u, v, p): SIMPLE with Rhie-Chow, first-order upwind; wall, inlet, outlet and symmetry patches | BiCGStab, Jacobi (momentum); CG, Jacobi or AmgX AMG (pressure) |

## Architecture

    case.txt --readCase--+
                         +--> checkMesh --> solver (GPU) --> writeVTK --> result.vtk
    mesh.msh --readGmsh--+

1. `src/main.c` reads the case file and the Gmsh mesh. The mesh reader computes the cell centres and areas,
   and one face entry per cell side (outward area vector, neighbour cell or boundary patch). `checkMesh` stops
   the run on a broken mesh.
2. `main.c` calls the solver named in the case file. Each solver is one `.cu` file with a plain C entry point.
   It copies the mesh to the GPU, assembles the matrix with one thread per cell straight into CSR, and solves it
   with the shared CG / BiCGStab (cuSPARSE, cuBLAS). The scalar solvers repeat the solve for the non-orthogonal
   correction; SIMPLE loops momentum and pressure-correction solves until its residuals converge.
3. `main.c` writes the result as a legacy VTK file, or stops with an error if it contains NaN or Inf.

```
src/
  main.c                        entry point: read case and mesh, run the solver, write the result
  mesh/                         Gmsh reader, cell and face geometry, mesh checks
  io/                           case-file parser, VTK writer
  solver/common/                shared GPU code: device mesh, CSR pattern, gradient,
                                non-orthogonal correction, linear solvers (CG, BiCGStab, AmgX)
  solver/diffusion/             diffusion solver
  solver/convection_diffusion/  convection-diffusion solver
  solver/simple/                SIMPLE flow solver
tests/                          run_all.sh, shared test helpers, linear-solver unit tests
  diffusion/                    diffusion cases + run.sh + check.py
  convection_diffusion/         convection-diffusion cases + run.sh + check.py
  simple/                       SIMPLE cases + run.sh + check.py
  meshes/                       shared meshes (.geo source and .msh), make_skewed_mesh.py
third_party/AMGX/               NVIDIA AmgX, only after ./build.sh amgx (not in git)
build.sh                        build script
```

Details are in the README of each folder:
- [src/io/README.md](src/io/README.md): all case-file keywords and boundary conditions, the VTK result format
- [tests/README.md](tests/README.md): the test scripts and result checkers; the cases and what each checks are in
  [tests/diffusion/](tests/diffusion/README.md), [tests/convection_diffusion/](tests/convection_diffusion/README.md)
  and [tests/simple/](tests/simple/README.md)
- [tests/meshes/README.md](tests/meshes/README.md): the meshes, how to make them, mesh rules and checks
- [src/solver/README.md](src/solver/README.md): sign conventions (read before editing the kernels), linear
  solvers, warnings, how to add a solver
- [src/solver/simple/README.md](src/solver/simple/README.md): the SIMPLE algorithm and its discretisation

## Requirements
- An NVIDIA GPU and the CUDA toolkit (`nvcc`, cuSPARSE, cuBLAS). Developed with CUDA 13.0.
- `gcc`, and `python3` for the tests.
- `gmsh` (optional): to make meshes, and for the order-of-accuracy tests. Developed with gmsh 4.12.1.
- NVIDIA AmgX (optional): algebraic multigrid for SIMPLE's pressure solve (`pSolver amg`). `./build.sh amgx`
  downloads and builds it for you; that needs `git` and `cmake`.

## Momentum-relaxation experiment: failed

**Momentum relaxation failed as a robust, general-purpose improvement to SIMPLE.**
Some cases ran faster, but the gains were inconsistent and momentum caused
divergence where ordinary under-relaxation on `main` converged. Ordinary SIMPLE
remains the default (`momentumBeta 0`); the momentum implementation is retained
on this experimental branch for reference.

**Overall outcome after both post-solve and implicit follow-up experiments:
negative.** Momentum was less robust, did not provide consistent wall-time
improvements and demonstrated no meaningful accuracy gain. Inner-solve warnings,
missing mesh/domain-convergence evidence and a sensitive thickness diagnostic
also leave validation incomplete. Reasonable sampled skin-friction and velocity
agreement does not rescue the relaxation method. Keep ordinary under-relaxation
as the baseline; momentum is not recommended as a general-purpose replacement.

The experiment averages already-relaxed velocity-predictor and pressure updates
with a history coefficient `momentumBeta`. Pressure-projection corrections to
velocity and face flux remain full-strength. This is momentum on SIMPLE
fixed-point updates, not a loss-function gradient.

### Earlier post-solve fine-mesh Reynolds-number sweep

33,600 cells, plate length \(L=12\), kinematic viscosity \(\nu=0.001\).
Reynolds number is \(Re_L=U_\infty L/\nu\); the four inlet speeds are approximately
0.1, 4.1667, 8.3333 and 20.8333.
Every configuration uses \(\alpha_U=0.7\), \(\alpha_P=0.3\),
`outerTolerance 1e-6`, `tolerance 1e-3`, `pTolerance 0.1`,
`maxIter 1000` and a 30,000 outer-iteration cap.

One timed fresh-process run per configuration on an RTX 4060 Laptop GPU,
run sequentially with configuration order rotated between Reynolds numbers.
Wall time includes startup, mesh input, solving and final VTK output when
successful. Main is commit `b5811c6`, with only passive iteration counters added.

| \(Re_L\) | Method | Wall (s) | Outer | Inner \(u\) | Inner \(v\) | Inner pressure | Inner total | Status |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1,200 | Main, no momentum | 99.53 | 14,105 | 16,097 | 43,088 | 2,360,540 | 2,419,725 | Converged |
| 1,200 | \(\beta=0.25\) | 102.38 | 14,403 | 16,415 | 43,969 | 2,439,530 | 2,499,914 | Converged |
| 1,200 | \(\beta=0.5\) | 100.99 | 14,517 | 16,715 | 44,714 | 2,385,720 | 2,447,149 | Converged |
| 50,000 | Main, no momentum | 35.18 | 3,267 | 11,865 | 17,859 | 867,750 | 897,474 | Converged |
| 50,000 | \(\beta=0.25\) | 34.41 | 3,261 | 11,925 | 17,809 | 840,730 | 870,464 | Converged |
| 50,000 | \(\beta=0.5\) | 3.43 | 522 | 4,355 | 4,915 | 46,910 | 56,180 | **Diverged** |
| 100,000 | Main, no momentum | 29.97 | 2,489 | 9,906 | 13,426 | 752,260 | 775,592 | Converged |
| 100,000 | \(\beta=0.25\) | 28.91 | 2,500 | 10,454 | 14,042 | 714,980 | 739,476 | Converged |
| 100,000 | \(\beta=0.5\) | 4.03 | 567 | 4,950 | 5,434 | 60,580 | 70,964 | **Diverged** |
| 250,000 | Main, no momentum | 23.35 | 1,750 | 9,373 | 9,796 | 589,490 | 608,659 | Converged |
| 250,000 | \(\beta=0.25\) | 5.00 | 341 | 2,545 | 2,612 | 115,760 | 120,917 | **Diverged** |
| 250,000 | \(\beta=0.5\) | 3.97 | 513 | 4,519 | 4,825 | 63,730 | 73,074 | **Diverged** |

- Diverged times are **time to failure**, not speedups. Counts include work in
  the final, partially completed outer iteration.
- Inner counts are cumulative solver-returned Krylov iterations. CG and
  BiCGStab iterations have different costs; their sum is not time-weighted.
- Main converged in all four cases. Beta 0.25 saved only 2.2% and 3.5% wall time
  at Reynolds numbers 50,000 and 100,000, respectively, and failed at 250,000.
  Beta 0.5 failed at all three higher Reynolds numbers.
- Convergence is not validation: high-Reynolds converged solutions exceeded
  the existing 15% Blasius-error threshold (17.82–18.18% error). Converged
  momentum runs also failed the strict absolute \(10^{-6}\) field-agreement
  check against main at these stopping tolerances.

The earlier coarse-plate and doubled-inlet-velocity tests did show speedups,
but this broader sweep did not support momentum as a reliable replacement.
Full methodology, accuracy differences and raw data:
[sweep report](benchmarks/momentum-simple-2026-12-25/SWEEP.md),
[earlier experiments](benchmarks/momentum-simple-2026-12-25/REPORT.md).

### AMG pressure-solver repeat

The same 12-case sweep was repeated with `pSolver amg` (AmgX PCG/AMG),
leaving velocity BiCGStab and all relaxation factors/tolerances unchanged.
**Momentum was not faster in any converged AMG case.** Beta 0.5 again diverged
at all three higher Reynolds numbers. Beta 0.25 reached outer convergence
at Reynolds number 250,000, unlike with CG/Jacobi pressure, but took 95.39 s
versus main's 37.30 s; both emitted pressure inner-tolerance warnings.

AMG reduced main's wall time at the first three Reynolds numbers, but was
slower at 250,000. AMG PCG iteration counts include V-cycle work and must
not be treated as equal-cost CG/Jacobi iterations.
Full timing/count table and accuracy caveats:
[AMG sweep report](benchmarks/momentum-simple-2026-12-25/AMG-SWEEP.md).

### Implicit follow-up: also failed as a reliable improvement

A separate implementation moved velocity history into the momentum diagonal
and RHS, with consistent face-flux history. It retained the pressure momentum
update. The fine-mesh AMG sweep used the same alpha values, tolerances and
30,000-iteration cap; one timed run per configuration:

| \(Re_L\) | Main wall (s) | Implicit \(\beta=0.25\) wall (s) | Implicit outcome |
|---:|---:|---:|---|
| 1,200 | 86.39 | 71.25 | Converged; 17.5% less time |
| 50,000 | 30.65 | 69.95 | Outer convergence, 34 pressure-solve warnings; 2.28 times main's time |
| 100,000 | 27.62 | 15.87 | **Diverged** at iteration 203 |
| 250,000 | 36.58 | 18.76 | **Diverged** at iteration 195 |

Diverged times are time to failure, not speedups. Main reached outer convergence
in all four cases; at 250,000 it also had 4 pressure inner-tolerance warnings.
These are single-run observations, not repeated timing medians.
The complete table includes outer iterations, separate velocity/pressure inner
counts, warnings and raw data:
[implicit sweep report](benchmarks/implicit-momentum-sweep/README.md).

The [NASA/Blasius literature comparison](benchmarks/implicit-momentum-sweep/ACCURACY.md)
found sampled skin-friction error below 0.73% and streamwise-profile differences
below 0.64% of inlet speed for available higher-Reynolds converged solutions.
Momentum did not materially improve those metrics. The earlier approximately
18% displacement-thickness discrepancy is dominated by a negative outer-flow
contribution in the full-height integral; it is not an 18% profile error.
That sensitivity still needs investigation, not a retroactive accuracy pass.
No comprehensive solver validation or transition prediction is claimed.

This branch retains the earlier post-solve solver code. The implicit follow-up
is documented separately, including its source patch; the implementation has
not been silently substituted into this branch.

## Build and run
    ./build.sh                              # compiles everything under src/ into ./fvm
    ./fvm tests/diffusion/poisson/case.txt  # writes tests/diffusion/poisson/result.vtk

Open `result.vtk` in ParaView. `ARCH=-arch=sm_89 ./build.sh` builds for another GPU (default: the one in this
machine); `./build.sh clean` removes `build/` and `fvm`.

### With AmgX (optional)
    ./build.sh amgx                         # once: AmgX into third_party/AMGX (about 8 minutes, 1 GB), then ./fvm

This clones NVIDIA AmgX into `third_party/AMGX` (ignored by git), checks out the commit the solver was tested with
(`AMGX_COMMIT` in `build.sh`: its `main` branch, since the v2.5.0 release predates its CUDA 13 fixes), builds it
for this machine's GPU without MPI, and installs it in `third_party/AMGX/install`. From then on a plain
`./build.sh` (and the test scripts) links AmgX automatically. `NO_AMGX=1 ./build.sh` builds without it,
`AMGX_DIR=/path/to/install ./build.sh` uses an AmgX installed elsewhere, and deleting `third_party/AMGX` removes
it (`./build.sh clean` keeps it, since it takes minutes to rebuild).

A case is a folder with a `case.txt`, for example:

    solver diffusion
    mesh   ../../meshes/quads.msh   # relative to this file
    gamma  1.0
    source 0.0
    patch left   fixedValue 100     # one line per boundary patch of the mesh
    patch right  fixedValue 0
    patch top    zeroGradient
    patch bottom zeroGradient

The run prints the mesh size and quality, the linear-solver iterations and residuals, and the file it wrote.
A line starting with `warning:` means something did not converge; see
[src/solver/README.md](src/solver/README.md#what-a-run-prints).

## Test
    tests/run_all.sh                # builds, runs everything; exit status 0 = all passed
    tests/run_all.sh --long         # also the flat plate against Blasius (about 13 s more)
    tests/simple/run.sh             # one group: diffusion, convection_diffusion or simple
    tests/run_all.sh --no-build     # any script: use the existing ./fvm

It checks:
- every case in `tests/diffusion/` and `tests/convection_diffusion/`, and the SIMPLE cavity, channels and (with
  `--long`) flat plate, against an exact solution or reference data (Ghia et al. 1982 for the cavity, Poiseuille
  flow for the channels, Blasius for the flat plate); a case that prints a `warning:` fails
- that SIMPLE's converged answer does not depend on `alphaU`, or on the pressure solver (with AmgX)
- the order of accuracy, by solving on a 20x20 and a 40x40 mesh (needs gmsh, skipped otherwise)
- the linear solvers, on small systems
- that problems are reported: too few non-orthogonal corrections must warn, and an invalid case file or an
  inverted mesh must stop the run

The test runs overwrite `result.vtk` in the case folders.


