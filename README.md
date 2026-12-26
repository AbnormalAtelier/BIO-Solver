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
2. `main.c` calls the solver named in the case file. Scalar solvers each have one `.cu` implementation;
   SIMPLE has a C dispatcher and separately named explicit/implicit momentum implementations.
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
    simple.c                    C dispatcher, selected by momentumForm
    simple_explicit.cu           explicit/post-solve velocity momentum
    simple_implicit.cu           implicit velocity-history matrix/RHS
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

## Explicit and implicit SIMPLE implementations

Both experimental implementations are retained with names that identify the
velocity-momentum treatment:

- [`simple_explicit.cu`](src/solver/simple/simple_explicit.cu): solve the velocity
  predictor, then explicitly blend its update with momentum history.
- [`simple_implicit.cu`](src/solver/simple/simple_implicit.cu): put velocity
  history into the momentum diagonal and RHS, with matching face-flux history.
- [`simple.c`](src/solver/simple/simple.c): small dispatcher; it does not contain
  a third numerical implementation.

Select the version in a SIMPLE case:

```text
momentumForm explicit    # default, preserves the earlier branch behavior
momentumBeta 0.25
```

or:

```text
momentumForm implicit
momentumBeta 0.25
```

Both support `pSolver cg` and `pSolver amg`. With `momentumBeta 0`, either form
reduces to ordinary SIMPLE. Here "explicit" describes the momentum-history
update, **not** explicit time integration: both versions still solve implicit
linear momentum equations.

## Implicit momentum-relaxation experiment

**Overall result: momentum relaxation did not demonstrate a reliable improvement
over vanilla SIMPLE.** Isolated speedups were outweighed by instability,
iteration-cap stops, slower converged runs and no demonstrated accuracy gain.
Ordinary under-relaxation remains the baseline.

All recorded experiment configurations, individual timed repeats, saved vanilla
references, inner counts, warm-ups and accuracy summaries are consolidated below
in [All experimental results](#all-experimental-results). Solver equations,
failed configurations and validation limitations are retained, not replaced by
only the successful or fastest runs.

The implicit file explores momentum **inside the velocity matrix equations**, rather
than blending the velocity after solving. With `momentumBeta` beta and
\(\gamma=\alpha_U(1-\beta)\), it uses
\[
a_P^{\mathrm{relaxed}}=\frac{a_P}{\gamma},\qquad
b^{\mathrm{relaxed}}=b+(1-\gamma)a_P^{\mathrm{relaxed}}u_{\mathrm{old}}
 +\beta a_P^{\mathrm{relaxed}}W_{\mathrm{old}}.
\]
Here \(W_{\mathrm{old}}\) is the previous velocity predictor increment.
`aPout` and face-flux history use the same implicit coefficients.
Pressure retains its explicit momentum update; pressure-correction velocity
and flux projections remain full-strength. Beta zero preserves ordinary SIMPLE.

The fine-mesh AMG sweep found 17.5% less wall time at Reynolds number 1,200,
but 2.28 times main's time with inner-solve warnings at 50,000, and divergence
at 100,000 and 250,000. It is not a robust improvement at these settings.
See the [implicit sweep table and accuracy caveats](benchmarks/implicit-momentum-sweep/README.md).
The [beta-0.9 follow-up](benchmarks/implicit-momentum-sweep/LOW-ALPHA.md) set
both alphaU and alphaP to 0.1 or 0.05 while retaining the saved vanilla results.
All eight new configurations diverged; lowering alpha delayed failure but
did not stabilize the method.
Repeating those low-alpha settings at
[beta 0.5](benchmarks/implicit-momentum-sweep/LOW-ALPHA-BETA-0.5.md)
avoided observed divergence, but all eight runs reached the 30,000-iteration
cap without convergence and had already taken longer than vanilla SIMPLE.
With [alphaU 0.25, alphaP 0.1 and beta 0.5](benchmarks/implicit-momentum-sweep/ALPHAU-0.25-ALPHAP-0.1-BETA-0.5.md),
the three higher-Reynolds cases reached outer convergence but were 5.37–6.27
times slower than the saved vanilla baseline; Re 1,200 remained cap-limited.
The [follow-up NASA/Blasius comparison](benchmarks/implicit-momentum-sweep/ACCURACY.md)
finds good sampled wall-friction/velocity-profile agreement at higher Reynolds
numbers and identifies outer-flow sensitivity in the original thickness metric;
it does not remove solver instability or inner-solve warnings.
Initial cavity checks at \(\alpha_U=0.7,\alpha_P=0.3\): beta 0.25 converged
in 171 outer iterations (ordinary SIMPLE: 186) with matching fields, while
beta 0.5 diverged at iteration 754. Fewer outer iterations are not a wall-time
speedup claim.
See the [implicit formulation](src/solver/simple/README.md#implicit-momentum-relaxation).
The RMSProp work was preserved separately before starting this branch.

## Earlier post-solve momentum experiment: failed

**Momentum relaxation failed as a robust, general-purpose improvement to SIMPLE.**
Some cases ran faster, but the gains were inconsistent and momentum caused
divergence where ordinary under-relaxation on `main` converged. Ordinary SIMPLE
remains the default (`momentumBeta 0`); the momentum implementation is retained
alongside the implicit file on branch `momentum-relaxation` for reference.
Experiments 1–8 below describe the earlier post-solve implementation,
**not the implicit implementation above**.

The experiment averages already-relaxed velocity-predictor and pressure updates
with a history coefficient `momentumBeta`. Pressure-projection corrections to
velocity and face flux remain full-strength. This is momentum on SIMPLE
fixed-point updates, not a loss-function gradient.

### Fine-mesh Reynolds-number sweep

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

The complete per-run table, in the requested column order, is experiment 7 in
[All experimental results](#all-experimental-results).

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

## All experimental results

### Reading the archive

- Tables start with **Re, method, convergence status, wall clock, outer, total
  inner**, followed by separate velocity and pressure inner counts.
- **— means not recorded**, not zero. Inner counters were added after the
  initial coarse/fine comparisons; later counts are not substituted into older
  measurements.
- A diverged time is **time to failure**. An iteration-cap time is **time spent
  before an unconverged stop**, not a completed-solution speedup. Inner-warning
  rows reached the outer criterion but missed some inner tolerances.
- Wall time includes process startup, mesh input, all solves and final native
  output when successful. AMG timing also includes hierarchy setup/resetup.
  Velocity uses BiCGStab/Jacobi throughout. Pressure is CG/Jacobi or AmgX
  PCG/AMG as stated; their iteration costs are not interchangeable.
- Main refers to `b5811c6`, instrumented only with passive counters where needed.
  Saved vanilla rows are explicitly labelled and were not rerun; all three
  later sweeps verified the original baseline CSV checksum unchanged.
- Plate length \(L=12\), viscosity \(\nu=0.001\), density 1. The fine mesh has
  33,600 cells; the coarse mesh has 8,400.
  \(Re_L=U_\infty L/\nu\), so the four swept inlet speeds are approximately
  \(0.1,\ 4.1666667,\ 8.3333333,\ 20.8333333\). The doubled-velocity experiment
  uses \(U_\infty=0.2,\ Re_L=2400\).
- Unless stated otherwise, `outerTolerance 1e-6`, `tolerance 1e-3`,
  `pTolerance 0.1`, `maxIter 1000`. Coarse timed comparisons used a 20,000
  outer cap; fine comparisons and sweeps used 30,000.
- Post-solve and implicit momentum are **different implementations**. Implicit
  velocity uses \(\gamma=\alpha_U(1-\beta)\) in the diagonal/RHS and matching
  face history, while pressure retains its EMA. It additionally requires small
  field changes to stop. A comparison that also changes alpha does not isolate
  beta's effect.
- Archived implicit case files predate the `momentumForm` selector and are
  preserved verbatim. When rerunning them with the two-file build, add
  `momentumForm implicit`. The current implicit sweep scripts add it automatically.
- The first six groups are three-repeat measurements. Later sweeps use one
  fresh-process timed run per configuration; historical reused baselines are
  not newly paired timings. Hardware: RTX 4060 Laptop GPU.
- Complete iteration traces and printed station checks remain in the linked
  raw-result directories. This section consolidates measured run records and
  validation data, not thousands of duplicate per-iteration progress lines.
  Unrelated older benchmark work is not folded into this experiment.

Experiments 1–8 use the earlier post-solve implementation; experiments 9–12
use implicit velocity momentum.

### 1. Coarse plate: initial three-repeat comparison

8,400 cells; CG/Jacobi pressure; alphaU 0.7, alphaP 0.3; 20,000 cap.

Raw data: [benchmarks/momentum-simple-2026-12-25/timings.csv](benchmarks/momentum-simple-2026-12-25/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Current beta 0 (run 1) | Converged | 12.26 | 3,657 | — | — | — | — |
| 1,200 | Current beta 0.5 (run 1) | Converged | 10.03 | 3,715 | — | — | — | — |
| 1,200 | Current beta 0.9 (run 1) | Diverged | 1.06 | 189 | — | — | — | — |
| 1,200 | Current beta 0.5 (run 2) | Converged | 10.03 | 3,715 | — | — | — | — |
| 1,200 | Current beta 0.9 (run 2) | Diverged | 1.05 | 189 | — | — | — | — |
| 1,200 | Current beta 0 (run 2) | Converged | 12.42 | 3,657 | — | — | — | — |
| 1,200 | Current beta 0.9 (run 3) | Diverged | 1.06 | 189 | — | — | — | — |
| 1,200 | Current beta 0 (run 3) | Converged | 12.43 | 3,657 | — | — | — | — |
| 1,200 | Current beta 0.5 (run 3) | Converged | 10.02 | 3,715 | — | — | — | — |

### 2. Coarse plate: direct main-branch comparison

8,400 cells; CG/Jacobi; alphaU 0.7, alphaP 0.3; 20,000 cap.

Raw data: [benchmarks/momentum-simple-2026-12-25/main-comparison/timings.csv](benchmarks/momentum-simple-2026-12-25/main-comparison/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Main (run 1) | Converged | 12.40 | 3,657 | — | — | — | — |
| 1,200 | Current beta 0 (run 1) | Converged | 12.47 | 3,657 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.5 (run 1) | Converged | 10.06 | 3,715 | — | — | — | — |
| 1,200 | Current beta 0 (run 2) | Converged | 12.47 | 3,657 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.5 (run 2) | Converged | 10.06 | 3,715 | — | — | — | — |
| 1,200 | Main (run 2) | Converged | 12.49 | 3,657 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.5 (run 3) | Converged | 10.05 | 3,715 | — | — | — | — |
| 1,200 | Main (run 3) | Converged | 12.46 | 3,657 | — | — | — | — |
| 1,200 | Current beta 0 (run 3) | Converged | 12.45 | 3,657 | — | — | — | — |

### 3. Fine plate: post-solve beta 0.5

33,600 cells; CG/Jacobi; alphaU 0.7, alphaP 0.3; 30,000 cap.

Raw data: [benchmarks/momentum-simple-2026-12-25/fine-comparison/timings.csv](benchmarks/momentum-simple-2026-12-25/fine-comparison/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Main (run 1) | Converged | 99.24 | 14,105 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.5 (run 1) | Converged | 100.64 | 14,517 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.5 (run 2) | Converged | 100.73 | 14,517 | — | — | — | — |
| 1,200 | Main (run 2) | Converged | 99.28 | 14,105 | — | — | — | — |
| 1,200 | Main (run 3) | Converged | 99.24 | 14,105 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.5 (run 3) | Converged | 100.57 | 14,517 | — | — | — | — |

### 4. Fine plate: post-solve beta 0.7

Same fine-grid CG/Jacobi settings; beta 0.7 is time to divergence.

Raw data: [benchmarks/momentum-simple-2026-12-25/fine-comparison-beta-0.7/timings.csv](benchmarks/momentum-simple-2026-12-25/fine-comparison-beta-0.7/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Main (run 1) | Converged | 99.26 | 14,105 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.7 (run 1) | Diverged | 2.26 | 329 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.7 (run 2) | Diverged | 2.27 | 329 | — | — | — | — |
| 1,200 | Main (run 2) | Converged | 99.32 | 14,105 | — | — | — | — |
| 1,200 | Main (run 3) | Converged | 99.31 | 14,105 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.7 (run 3) | Diverged | 2.27 | 329 | — | — | — | — |

### 5. Fine plate: post-solve beta 0.25

Same fine-grid CG/Jacobi settings.

Raw data: [benchmarks/momentum-simple-2026-12-25/fine-comparison-beta-0.25/timings.csv](benchmarks/momentum-simple-2026-12-25/fine-comparison-beta-0.25/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Main (run 1) | Converged | 98.91 | 14,105 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.25 (run 1) | Converged | 101.98 | 14,403 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.25 (run 2) | Converged | 101.96 | 14,403 | — | — | — | — |
| 1,200 | Main (run 2) | Converged | 98.90 | 14,105 | — | — | — | — |
| 1,200 | Main (run 3) | Converged | 98.88 | 14,105 | — | — | — | — |
| 1,200 | Post-solve momentum beta 0.25 (run 3) | Converged | 102.07 | 14,403 | — | — | — | — |

### 6. Fine plate: doubled inlet velocity

\(U_\infty=0.2\) instead of 0.1, \(\nu=0.001\); CG/Jacobi; alphaU 0.7,
alphaP 0.3; beta 0.5; 30,000 cap.

Raw data: [benchmarks/momentum-simple-2026-12-25/fine-comparison-u-0.2/timings.csv](benchmarks/momentum-simple-2026-12-25/fine-comparison-u-0.2/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 2,400 | Main (run 1) | Converged | 77.39 | 9,897 | — | — | — | — |
| 2,400 | Post-solve momentum beta 0.5 (run 1) | Converged | 50.58 | 10,125 | — | — | — | — |
| 2,400 | Post-solve momentum beta 0.5 (run 2) | Converged | 50.53 | 10,125 | — | — | — | — |
| 2,400 | Main (run 2) | Converged | 77.40 | 9,897 | — | — | — | — |
| 2,400 | Main (run 3) | Converged | 77.37 | 9,897 | — | — | — | — |
| 2,400 | Post-solve momentum beta 0.5 (run 3) | Converged | 50.61 | 10,125 | — | — | — | — |

### 7. Post-solve momentum: CG/Jacobi Reynolds sweep

Fine mesh; alphaU 0.7, alphaP 0.3; one timed run per configuration; 30,000 cap.

Raw data: [CG/Jacobi sweep CSV](benchmarks/momentum-simple-2026-12-25/reynolds-sweep/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Main | Converged | 99.53 | 14,105 | 2,419,725 | 16,097 | 43,088 | 2,360,540 |
| 1,200 | Post-solve beta 0.25 | Converged | 102.38 | 14,403 | 2,499,914 | 16,415 | 43,969 | 2,439,530 |
| 1,200 | Post-solve beta 0.5 | Converged | 100.99 | 14,517 | 2,447,149 | 16,715 | 44,714 | 2,385,720 |
| 50,000 | Post-solve beta 0.25 | Converged | 34.41 | 3,261 | 870,464 | 11,925 | 17,809 | 840,730 |
| 50,000 | Post-solve beta 0.5 | Diverged | 3.43 | 522 | 56,180 | 4,355 | 4,915 | 46,910 |
| 50,000 | Main | Converged | 35.18 | 3,267 | 897,474 | 11,865 | 17,859 | 867,750 |
| 100,000 | Post-solve beta 0.5 | Diverged | 4.03 | 567 | 70,964 | 4,950 | 5,434 | 60,580 |
| 100,000 | Main | Converged | 29.97 | 2,489 | 775,592 | 9,906 | 13,426 | 752,260 |
| 100,000 | Post-solve beta 0.25 | Converged | 28.91 | 2,500 | 739,476 | 10,454 | 14,042 | 714,980 |
| 250,000 | Main | Converged | 23.35 | 1,750 | 608,659 | 9,373 | 9,796 | 589,490 |
| 250,000 | Post-solve beta 0.25 | Diverged | 5.00 | 341 | 120,917 | 2,545 | 2,612 | 115,760 |
| 250,000 | Post-solve beta 0.5 | Diverged | 3.97 | 513 | 73,074 | 4,519 | 4,825 | 63,730 |

### 8. Post-solve momentum: AMG Reynolds sweep

Same fine mesh and alpha/tolerance settings; pressure PCG/AMG replaces CG/Jacobi.

Raw data: [AMG sweep CSV](benchmarks/momentum-simple-2026-12-25/reynolds-sweep-amg/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Main | Converged | 86.13 | 14,097 | 171,677 | 16,067 | 42,981 | 112,629 |
| 1,200 | Post-solve beta 0.25 | Converged | 87.41 | 14,397 | 177,265 | 16,412 | 43,860 | 116,993 |
| 1,200 | Post-solve beta 0.5 | Converged | 86.82 | 14,520 | 177,129 | 16,755 | 44,380 | 115,994 |
| 50,000 | Post-solve beta 0.25 | Converged | 31.13 | 3,262 | 75,615 | 11,907 | 18,185 | 45,523 |
| 50,000 | Post-solve beta 0.5 | Diverged | 11.86 | 524 | 28,748 | 4,631 | 4,510 | 19,607 |
| 50,000 | Main | Converged | 28.36 | 3,266 | 69,678 | 11,679 | 17,987 | 40,012 |
| 100,000 | Post-solve beta 0.5 | Diverged | 40.41 | 572 | 88,776 | 5,148 | 5,007 | 78,621 |
| 100,000 | Main | Converged | 27.82 | 2,492 | 66,270 | 9,827 | 13,809 | 42,634 |
| 100,000 | Post-solve beta 0.25 | Converged | 28.70 | 2,492 | 68,271 | 9,976 | 13,907 | 44,388 |
| 250,000 | Main | Converged; inner warnings | 37.30 | 1,719 | 83,915 | 8,416 | 9,632 | 65,867 |
| 250,000 | Post-solve beta 0.25 | Converged; inner warnings | 95.39 | 1,775 | 205,918 | 9,992 | 10,647 | 185,279 |
| 250,000 | Post-solve beta 0.5 | Diverged | 46.78 | 421 | 99,416 | 3,770 | 3,660 | 91,986 |

### 9. Implicit momentum: beta 0.25, original alpha settings

AMG; alphaU 0.7, alphaP 0.3; 30,000 cap. Main rows here are the baseline reused
in the following sweeps.

Raw data: [implicit AMG sweep CSV](benchmarks/implicit-momentum-sweep/results-amg/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Main | Converged | 86.39 | 14,097 | 175,186 | 16,098 | 42,958 | 116,130 |
| 1,200 | Implicit beta 0.25 | Converged | 71.25 | 14,553 | 133,890 | 15,194 | 32,762 | 85,934 |
| 50,000 | Implicit beta 0.25 | Converged; inner warnings | 69.95 | 3,394 | 145,676 | 7,931 | 10,994 | 126,751 |
| 50,000 | Main | Converged | 30.65 | 3,267 | 74,155 | 11,753 | 17,931 | 44,471 |
| 100,000 | Main | Converged | 27.62 | 2,494 | 65,829 | 9,835 | 13,782 | 42,212 |
| 100,000 | Implicit beta 0.25 | Diverged | 15.87 | 203 | 32,556 | 966 | 974 | 30,616 |
| 250,000 | Implicit beta 0.25 | Diverged | 18.76 | 195 | 38,065 | 925 | 952 | 36,188 |
| 250,000 | Main | Converged; inner warnings | 36.58 | 1,714 | 82,191 | 8,245 | 9,727 | 64,219 |

### 10. Implicit momentum: beta 0.9, both alpha 0.1 or 0.05

AMG; only momentum rows are new. Saved vanilla alphaU 0.7 / alphaP 0.3 rows are unchanged.

Raw data: [beta 0.9 low-alpha CSV](benchmarks/implicit-momentum-sweep/results-amg-beta-0.9-low-alpha/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged | 86.39 | 14,097 | 175,186 | 16,098 | 42,958 | 116,130 |
| 1,200 | Implicit beta 0.9; alphaU 0.1 / alphaP 0.1 | Diverged | 16.41 | 222 | 32,095 | 228 | 223 | 31,644 |
| 1,200 | Implicit beta 0.9; alphaU 0.05 / alphaP 0.05 | Diverged | 7.77 | 378 | 14,140 | 384 | 389 | 13,367 |
| 50,000 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged | 30.65 | 3,267 | 74,155 | 11,753 | 17,931 | 44,471 |
| 50,000 | Implicit beta 0.9; alphaU 0.05 / alphaP 0.05 | Diverged | 12.57 | 279 | 24,144 | 295 | 291 | 23,558 |
| 50,000 | Implicit beta 0.9; alphaU 0.1 / alphaP 0.1 | Diverged | 11.75 | 149 | 22,716 | 164 | 164 | 22,388 |
| 100,000 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged | 27.62 | 2,494 | 65,829 | 9,835 | 13,782 | 42,212 |
| 100,000 | Implicit beta 0.9; alphaU 0.1 / alphaP 0.1 | Diverged | 6.64 | 131 | 12,402 | 132 | 132 | 12,138 |
| 100,000 | Implicit beta 0.9; alphaU 0.05 / alphaP 0.05 | Diverged | 3.30 | 277 | 5,337 | 280 | 277 | 4,780 |
| 250,000 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged; inner warnings | 36.58 | 1,714 | 82,191 | 8,245 | 9,727 | 64,219 |
| 250,000 | Implicit beta 0.9; alphaU 0.05 / alphaP 0.05 | Diverged | 5.99 | 218 | 10,888 | 221 | 217 | 10,450 |
| 250,000 | Implicit beta 0.9; alphaU 0.1 / alphaP 0.1 | Diverged | 5.86 | 137 | 10,845 | 140 | 139 | 10,566 |

### 11. Implicit momentum: beta 0.5, both alpha 0.1 or 0.05

AMG; all eight new momentum rows reached the 30,000 cap, without observed divergence.

Raw data: [beta 0.5 low-alpha CSV](benchmarks/implicit-momentum-sweep/results-amg-beta-0.5-low-alpha/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged | 86.39 | 14,097 | 175,186 | 16,098 | 42,958 | 116,130 |
| 1,200 | Implicit beta 0.5; alphaU 0.1 / alphaP 0.1 | Iteration cap | 144.68 | 30,000 | 236,184 | 30,000 | 29,999 | 176,185 |
| 1,200 | Implicit beta 0.5; alphaU 0.05 / alphaP 0.05 | Iteration cap | 102.99 | 30,000 | 152,787 | 30,000 | 29,999 | 92,788 |
| 50,000 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged | 30.65 | 3,267 | 74,155 | 11,753 | 17,931 | 44,471 |
| 50,000 | Implicit beta 0.5; alphaU 0.05 / alphaP 0.05 | Iteration cap | 204.84 | 30,000 | 355,909 | 30,000 | 29,999 | 295,910 |
| 50,000 | Implicit beta 0.5; alphaU 0.1 / alphaP 0.1 | Iteration cap | 231.21 | 30,000 | 407,219 | 30,000 | 29,999 | 347,220 |
| 100,000 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged | 27.62 | 2,494 | 65,829 | 9,835 | 13,782 | 42,212 |
| 100,000 | Implicit beta 0.5; alphaU 0.1 / alphaP 0.1 | Iteration cap | 255.30 | 30,000 | 458,047 | 30,000 | 29,999 | 398,048 |
| 100,000 | Implicit beta 0.5; alphaU 0.05 / alphaP 0.05 | Iteration cap | 223.94 | 30,000 | 391,430 | 30,000 | 29,999 | 331,431 |
| 250,000 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged; inner warnings | 36.58 | 1,714 | 82,191 | 8,245 | 9,727 | 64,219 |
| 250,000 | Implicit beta 0.5; alphaU 0.05 / alphaP 0.05 | Iteration cap | 312.12 | 30,000 | 567,545 | 30,000 | 29,999 | 507,546 |
| 250,000 | Implicit beta 0.5; alphaU 0.1 / alphaP 0.1 | Iteration cap | 321.11 | 30,000 | 584,191 | 30,000 | 29,999 | 524,192 |

### 12. Implicit momentum: alphaU 0.25, alphaP 0.1, beta 0.5

AMG; four new momentum runs and the same four saved vanilla baselines.

Raw data: [mixed-alpha CSV](benchmarks/implicit-momentum-sweep/results-amg-beta-0.5-alphaU-0.25-alphaP-0.1/timings.csv).

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged | 86.39 | 14,097 | 175,186 | 16,098 | 42,958 | 116,130 |
| 1,200 | Implicit beta 0.5; alphaU 0.25 / alphaP 0.1 | Iteration cap | 187.19 | 30,000 | 321,503 | 30,009 | 30,023 | 261,471 |
| 50,000 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged | 30.65 | 3,267 | 74,155 | 11,753 | 17,931 | 44,471 |
| 50,000 | Implicit beta 0.5; alphaU 0.25 / alphaP 0.1 | Converged | 192.23 | 22,528 | 348,299 | 22,551 | 22,691 | 303,057 |
| 100,000 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged | 27.62 | 2,494 | 65,829 | 9,835 | 13,782 | 42,212 |
| 100,000 | Implicit beta 0.5; alphaU 0.25 / alphaP 0.1 | Converged | 168.82 | 17,255 | 315,908 | 17,643 | 17,881 | 280,384 |
| 250,000 | Vanilla (saved; alphaU 0.7 / alphaP 0.3) | Converged; inner warnings | 36.58 | 1,714 | 82,191 | 8,245 | 9,727 | 64,219 |
| 250,000 | Implicit beta 0.5; alphaU 0.25 / alphaP 0.1 | Converged; inner warnings | 196.44 | 12,678 | 380,944 | 15,485 | 16,928 | 348,531 |

**Timing archive audit:** 106 CSV rows: 94 freshly measured rows and 12
explicitly reused vanilla-reference rows. The three preliminary runs below
are separate. No new measurements were made while assembling this README.

### 13. Preliminary one-pass probe

These first-pass wall times were recorded in the execution transcript before
the three-repeat script replaced that first CSV. Coarse plate, Re 1,200,
CG/Jacobi, alphaU 0.7 / alphaP 0.3. Inner counts were not recorded.

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Current beta 0; preliminary | Converged | 12.26 | 3,657 | — | — | — | — |
| 1,200 | Post-solve beta 0.5; preliminary | Converged | 10.03 | 3,715 | — | — | — | — |
| 1,200 | Post-solve beta 0.9; preliminary | Diverged | 1.04 | 189 | — | — | — | — |

### 14. Unmeasured warm-up runs

These runs have no recorded wall time and are not timed benchmark samples.
Counts come from preserved warm-up logs, not from other runs. Experiments 1–6
use their plate configurations; the later startup checks use the small
Re 100 cavity, not a full fine-plate warm-up.

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1,200 | Coarse beta 0 warm-up (experiment 1) | Converged | not timed | 3,657 | — | — | — | — |
| 1,200 | Experiment 2: main warm-up | Converged | not timed | 3,657 | — | — | — | — |
| 1,200 | Experiment 2: momentum warm-up | Converged | not timed | 3,715 | — | — | — | — |
| 1,200 | Experiment 2: current-zero warm-up | Converged | not timed | 3,657 | — | — | — | — |
| 1,200 | Experiment 3: main warm-up | Converged | not timed | 14,105 | — | — | — | — |
| 1,200 | Experiment 3: momentum warm-up | Converged | not timed | 14,517 | — | — | — | — |
| 1,200 | Experiment 4: main warm-up | Converged | not timed | 14,105 | — | — | — | — |
| 1,200 | Experiment 4: momentum warm-up | Diverged | not timed | 329 | — | — | — | — |
| 1,200 | Experiment 5: main warm-up | Converged | not timed | 14,105 | — | — | — | — |
| 1,200 | Experiment 5: momentum warm-up | Converged | not timed | 14,403 | — | — | — | — |
| 2,400 | Experiment 6: main warm-up | Converged | not timed | 9,897 | — | — | — | — |
| 2,400 | Experiment 6: momentum warm-up | Converged | not timed | 10,125 | — | — | — | — |
| 100 | Implicit sweep: main cavity startup, AMG | Converged | not timed | 187 | 2,085 | 771 | 940 | 374 |
| 100 | Implicit sweep: beta 0.25 cavity startup, AMG | Converged | not timed | 171 | 1,386 | 515 | 514 | 357 |
| 100 | Experiment 10: beta 0.25 cavity startup, AMG | Converged | not timed | 171 | 1,386 | 515 | 514 | 357 |
| 100 | Experiment 11: beta 0.25 cavity startup, AMG | Converged | not timed | 171 | 1,386 | 515 | 514 | 357 |
| 100 | Experiment 12: beta 0.25 cavity startup, AMG | Converged | not timed | 171 | 1,386 | 515 | 514 | 357 |

### 15. Every preserved per-run accuracy-check summary

Experiment numbers refer to the tables above. Thickness discrepancy is the
legacy full-height metric, in percent, tested against 15%. Field differences
are absolute, with pressure mean removed, and tested against \(10^{-6}\).
Reported PASS/FAIL labels are retained: a failed field comparison is not solver
divergence. Reused baseline rows are not new checks. Diverged and cap-limited
runs have no accepted accuracy result. Velocity/pressure errors retain the
checker's printed rounding; the combined field metric was printed more precisely.

| Re | Experiment / method / run | Thickness discrepancy (%) | Thickness check | Max field difference | Max velocity difference | Max pressure difference | Field check |
|---:|---|---:|---|---:|---:|---:|---|
| 1200 | 1: Current beta 0 (run 1) | 10.6 | PASS | — | — | — | — |
| 1200 | 1: Current beta 0.5 (run 1) | 10.6 | PASS | 7.727e-07 | 7.7e-07 | 7.8e-08 | PASS |
| 1200 | 1: Current beta 0.5 (run 2) | 10.6 | PASS | 7.727e-07 | 7.7e-07 | 7.8e-08 | PASS |
| 1200 | 1: Current beta 0 (run 2) | 10.6 | PASS | — | — | — | — |
| 1200 | 1: Current beta 0 (run 3) | 10.6 | PASS | — | — | — | — |
| 1200 | 1: Current beta 0.5 (run 3) | 10.6 | PASS | 7.727e-07 | 7.7e-07 | 7.8e-08 | PASS |
| 1200 | 2: Main (run 1) | 10.6 | PASS | — | — | — | — |
| 1200 | 2: Current beta 0 (run 1) | 10.6 | PASS | 2.261e-12 | 2.3e-12 | 1.2e-12 | PASS |
| 1200 | 2: Post-solve momentum beta 0.5 (run 1) | 10.6 | PASS | 7.727e-07 | 7.7e-07 | 7.8e-08 | PASS |
| 1200 | 2: Current beta 0 (run 2) | 10.6 | PASS | 2.261e-12 | 2.3e-12 | 1.2e-12 | PASS |
| 1200 | 2: Post-solve momentum beta 0.5 (run 2) | 10.6 | PASS | 7.727e-07 | 7.7e-07 | 7.8e-08 | PASS |
| 1200 | 2: Main (run 2) | 10.6 | PASS | — | — | — | — |
| 1200 | 2: Post-solve momentum beta 0.5 (run 3) | 10.6 | PASS | 7.727e-07 | 7.7e-07 | 7.8e-08 | PASS |
| 1200 | 2: Main (run 3) | 10.6 | PASS | — | — | — | — |
| 1200 | 2: Current beta 0 (run 3) | 10.6 | PASS | 2.261e-12 | 2.3e-12 | 1.2e-12 | PASS |
| 1200 | 3: Main (run 1) | 12.37 | PASS | — | — | — | — |
| 1200 | 3: Post-solve momentum beta 0.5 (run 1) | 12.37 | PASS | 4.902e-06 | 4.9e-06 | 6.8e-07 | FAIL |
| 1200 | 3: Post-solve momentum beta 0.5 (run 2) | 12.37 | PASS | 4.902e-06 | 4.9e-06 | 6.8e-07 | FAIL |
| 1200 | 3: Main (run 2) | 12.37 | PASS | — | — | — | — |
| 1200 | 3: Main (run 3) | 12.37 | PASS | — | — | — | — |
| 1200 | 3: Post-solve momentum beta 0.5 (run 3) | 12.37 | PASS | 4.902e-06 | 4.9e-06 | 6.8e-07 | FAIL |
| 1200 | 4: Main (run 1) | 12.37 | PASS | — | — | — | — |
| 1200 | 4: Main (run 2) | 12.37 | PASS | — | — | — | — |
| 1200 | 4: Main (run 3) | 12.37 | PASS | — | — | — | — |
| 1200 | 5: Main (run 1) | 12.37 | PASS | — | — | — | — |
| 1200 | 5: Post-solve momentum beta 0.25 (run 1) | 12.37 | PASS | 3.679e-06 | 3.7e-06 | 5.1e-07 | FAIL |
| 1200 | 5: Post-solve momentum beta 0.25 (run 2) | 12.37 | PASS | 3.679e-06 | 3.7e-06 | 5.1e-07 | FAIL |
| 1200 | 5: Main (run 2) | 12.37 | PASS | — | — | — | — |
| 1200 | 5: Main (run 3) | 12.37 | PASS | — | — | — | — |
| 1200 | 5: Post-solve momentum beta 0.25 (run 3) | 12.37 | PASS | 3.679e-06 | 3.7e-06 | 5.1e-07 | FAIL |
| 2400 | 6: Main (run 1) | 14.18 | PASS | — | — | — | — |
| 2400 | 6: Post-solve momentum beta 0.5 (run 1) | 14.18 | PASS | 3.09e-06 | 3.1e-06 | 6.3e-07 | FAIL |
| 2400 | 6: Post-solve momentum beta 0.5 (run 2) | 14.18 | PASS | 3.09e-06 | 3.1e-06 | 6.3e-07 | FAIL |
| 2400 | 6: Main (run 2) | 14.18 | PASS | — | — | — | — |
| 2400 | 6: Main (run 3) | 14.18 | PASS | — | — | — | — |
| 2400 | 6: Post-solve momentum beta 0.5 (run 3) | 14.18 | PASS | 3.09e-06 | 3.1e-06 | 6.3e-07 | FAIL |
| 1200 | 7: Main | 12.37 | PASS | — | — | — | — |
| 1200 | 7: Post-solve beta 0.25 | 12.37 | PASS | 3.679e-06 | 3.7e-06 | 5.1e-07 | FAIL |
| 1200 | 7: Post-solve beta 0.5 | 12.37 | PASS | 4.902e-06 | 4.9e-06 | 6.8e-07 | FAIL |
| 50000 | 7: Post-solve beta 0.25 | 17.82 | FAIL | 3.98e-06 | 4e-06 | 2.1e-07 | FAIL |
| 50000 | 7: Main | 17.82 | FAIL | — | — | — | — |
| 100000 | 7: Main | 18.06 | FAIL | — | — | — | — |
| 100000 | 7: Post-solve beta 0.25 | 18.06 | FAIL | 2.078e-05 | 2.1e-05 | 1.6e-06 | FAIL |
| 250000 | 7: Main | 18.18 | FAIL | — | — | — | — |
| 1200 | 8: Main | 12.37 | PASS | — | — | — | — |
| 1200 | 8: Post-solve beta 0.25 | 12.37 | PASS | 3.725e-06 | 3.7e-06 | 5.2e-07 | FAIL |
| 1200 | 8: Post-solve beta 0.5 | 12.37 | PASS | 5.043e-06 | 5e-06 | 7e-07 | FAIL |
| 50000 | 8: Post-solve beta 0.25 | 17.82 | FAIL | 1.507e-06 | 1.5e-06 | 8.4e-08 | FAIL |
| 50000 | 8: Main | 17.82 | FAIL | — | — | — | — |
| 100000 | 8: Main | 18.06 | FAIL | — | — | — | — |
| 100000 | 8: Post-solve beta 0.25 | 18.06 | FAIL | 9.487e-06 | 9.5e-06 | 8.2e-07 | FAIL |
| 250000 | 8: Main | 18.18 | FAIL | — | — | — | — |
| 250000 | 8: Post-solve beta 0.25 | 18.18 | FAIL | 3.007e-05 | 3e-05 | 1.8e-05 | FAIL |
| 1200 | 9: Main | 12.37 | PASS | — | — | — | — |
| 1200 | 9: Implicit beta 0.25 | 12.37 | PASS | 5.365e-06 | 5.4e-06 | 7.5e-07 | FAIL |
| 50000 | 9: Implicit beta 0.25 | 17.82 | FAIL | 2.021e-05 | 2e-05 | 6.3e-07 | FAIL |
| 50000 | 9: Main | 17.82 | FAIL | — | — | — | — |
| 100000 | 9: Main | 18.06 | FAIL | — | — | — | — |
| 250000 | 9: Main | 18.18 | FAIL | — | — | — | — |
| 50000 | 12: Implicit beta 0.5; alphaU 0.25 / alphaP 0.1 | 17.82 | FAIL | 4.082e-05 | 4.1e-05 | 2e-06 | FAIL |
| 100000 | 12: Implicit beta 0.5; alphaU 0.25 / alphaP 0.1 | 18.06 | FAIL | 7.197e-05 | 7.2e-05 | 6.2e-06 | FAIL |
| 250000 | 12: Implicit beta 0.5; alphaU 0.25 / alphaP 0.1 | 18.18 | FAIL | 0.0001967 | 0.0002 | 6.5e-05 | FAIL |

### 16. NASA/Blasius station data: wall friction and streamwise profiles

Reference: [NASA NPARC laminar flat plate](https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.html),
its [published similarity table](https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.blasius),
and White, *Viscous Fluid Flow* (1974), cited by NASA. These are comparisons to
the laminar similarity solution, not experimental transition data.

\[
\eta_N=y\sqrt{\frac{U_\infty}{2\nu x}},\qquad
\frac{u}{U_\infty}=f'(\eta_N),\qquad
C_f=\frac{0.664}{\sqrt{Re_x}},\qquad
\delta^*_{\mathrm{Blasius}}=1.7208\sqrt{\frac{\nu x}{U_\infty}}.
\]

The checker interpolates in x to exactly \(x=3,6,10\), samples the 31 published
profile points with \(0\leq\eta_N\leq4\), and uses a first-cell wall-gradient
estimate. Profile errors are absolute streamwise differences divided by
\(U_\infty\), not by local u near the no-slip wall. Integration of the published
table independently recovered displacement coefficient 1.72078489, checking
the similarity-coordinate scaling. Raw data:
[station CSV](benchmarks/implicit-momentum-sweep/literature/stations.csv),
[summary CSV](benchmarks/implicit-momentum-sweep/literature/summary.csv).

These station data apply to experiment 9, not the later alpha sweeps.
The implicit Re 100,000 and 250,000 cases diverged and have no accuracy result.
Pressure-inner warnings at Re 50,000 (implicit) and 250,000 (main) remain applicable.

| Re | Method | x | Cf | Cf reference | Cf error (%) | Max profile error / Uinf (%) | RMS profile error / Uinf (%) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1200 | Main | 3 | 0.0398229842771 | 0.0383360578742 | 3.87866277 | 4.1935651 | 3.18810211 |
| 1200 | Main | 6 | 0.0273174065855 | 0.0271076864868 | 0.773655468 | 2.75870154 | 1.99383472 |
| 1200 | Main | 10 | 0.0212863870691 | 0.0209975236635 | 1.37570225 | 2.19170856 | 1.60030957 |
| 1200 | Implicit beta 0.25 | 3 | 0.0398244686381 | 0.0383360578742 | 3.88253474 | 4.19425781 | 3.18858779 |
| 1200 | Implicit beta 0.25 | 6 | 0.0273181902177 | 0.0271076864868 | 0.776546279 | 2.7588684 | 1.99409188 |
| 1200 | Implicit beta 0.25 | 10 | 0.0212868055212 | 0.0209975236635 | 1.37769511 | 2.19183241 | 1.60046428 |
| 50000 | Main | 3 | 0.00597869160173 | 0.00593899654824 | 0.668379804 | 0.637644281 | 0.349648959 |
| 50000 | Main | 6 | 0.00421908544346 | 0.0041995047327 | 0.466262381 | 0.509471306 | 0.244059314 |
| 50000 | Main | 10 | 0.00327629750706 | 0.00325292237842 | 0.718588578 | 0.458166712 | 0.257418279 |
| 50000 | Implicit beta 0.25 | 3 | 0.00597869505739 | 0.00593899654824 | 0.66843799 | 0.637646434 | 0.349657135 |
| 50000 | Implicit beta 0.25 | 6 | 0.00421910690424 | 0.0041995047327 | 0.466773412 | 0.509477871 | 0.244111015 |
| 50000 | Implicit beta 0.25 | 10 | 0.00327636585091 | 0.00325292237842 | 0.720689576 | 0.458175839 | 0.257626972 |
| 100000 | Main | 3 | 0.00422323854256 | 0.0041995047327 | 0.565157355 | 0.395251435 | 0.196104185 |
| 100000 | Main | 6 | 0.00298304568398 | 0.00296949827412 | 0.456218816 | 0.31305434 | 0.153647156 |
| 100000 | Main | 10 | 0.00231533603461 | 0.00230016347245 | 0.659629733 | 0.284869672 | 0.173251166 |
| 250000 | Main | 3 | 0.00266851429194 | 0.002656 | 0.47117063 | 0.443339334 | 0.20355469 |
| 250000 | Main | 6 | 0.0018863490792 | 0.00187807561083 | 0.440529035 | 0.392992669 | 0.177425269 |
| 250000 | Main | 10 | 0.00146333852436 | 0.00145475111273 | 0.590301086 | 0.336519725 | 0.165199571 |

### 17. NASA/Blasius station data: thickness and outer-flow integral

The full-height metric is
\(\int_0^2(1-u/u_{\mathrm{top}})\,dy\). The inner integral stops at
\(\eta_N=4\) with the same normalization. The outer tail is full minus inner.
The exploratory local-edge integral instead uses velocity at that cutoff;
it is **not** a substitute validation criterion. Small outer-flow velocity
excesses create a negative tail across a large height, dominating the roughly
18% full-height discrepancy at high Re. This is not an 18% profile error,
but neither does truncating the integral retroactively pass the original check.

| Re | Method | x | Full-height thickness | Blasius thickness | Error (%) | Integral to NASA eta 4 | Outer tail | Local-edge cutoff integral |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1200 | Main | 3 | 0.260976993715 | 0.298051302966 | 12.4389019 | 0.273298806114 | -0.0123218123997 | 0.289440888 |
| 1200 | Main | 6 | 0.405526242882 | 0.421508194938 | 3.79161123 | 0.407791570943 | -0.00226532806069 | 0.414969460028 |
| 1200 | Main | 10 | 0.536040499854 | 0.544164739762 | 1.49297434 | 0.536004050412 | 3.64494420217e-05 | 0.535156742238 |
| 1200 | Implicit beta 0.25 | 3 | 0.260972701831 | 0.298051302966 | 12.4403419 | 0.273294019708 | -0.0123213178772 | 0.289435743352 |
| 1200 | Implicit beta 0.25 | 6 | 0.405521793296 | 0.421508194938 | 3.79266686 | 0.407787031849 | -0.00226523855364 | 0.414964732674 |
| 1200 | Implicit beta 0.25 | 10 | 0.536036622441 | 0.544164739762 | 1.49368688 | 0.536000174243 | 3.64481982953e-05 | 0.535152892933 |
| 50000 | Main | 3 | 0.0379135513086 | 0.0461739093082 | 17.8896657 | 0.0456752845557 | -0.00776173324714 | 0.0460762818833 |
| 50000 | Main | 6 | 0.0587441233747 | 0.0652997687714 | 10.0393087 | 0.0648416889941 | -0.00609756561939 | 0.0652014905936 |
| 50000 | Main | 10 | 0.0785639615324 | 0.0843016389876 | 6.806128 | 0.0837075951258 | -0.00514363359341 | 0.0840541651142 |
| 50000 | Implicit beta 0.25 | 3 | 0.0379135245797 | 0.0461739093082 | 17.8897236 | 0.0456752726641 | -0.00776174808437 | 0.0460762722614 |
| 50000 | Implicit beta 0.25 | 6 | 0.0587439820761 | 0.0652997687714 | 10.0395251 | 0.0648415786464 | -0.00609759657031 | 0.0652013901944 |
| 50000 | Implicit beta 0.25 | 10 | 0.0785634431242 | 0.0843016389876 | 6.80674294 | 0.0837070773856 | -0.00514363426149 | 0.084053666117 |
| 100000 | Main | 3 | 0.0267317064815 | 0.0326498843857 | 18.1261833 | 0.0324979123245 | -0.00576620584295 | 0.0326105605754 |
| 100000 | Main | 6 | 0.0413943905414 | 0.0461739093082 | 10.3511243 | 0.0460403967359 | -0.00464600619447 | 0.0461081777387 |
| 100000 | Main | 10 | 0.0553606462745 | 0.0596102605933 | 7.12899806 | 0.0594020161763 | -0.00404136990176 | 0.0594448745463 |
| 250000 | Main | 3 | 0.0168820645187 | 0.0206496 | 18.2450773 | 0.0206891603869 | -0.00380709586816 | 0.0206578921211 |
| 250000 | Main | 6 | 0.0261207421771 | 0.0292029443776 | 10.5544227 | 0.0292508753232 | -0.00313013314613 | 0.0291783553277 |
| 250000 | Main | 10 | 0.0349253820576 | 0.0377008390782 | 7.36179111 | 0.0377194571428 | -0.00279407508519 | 0.0376185259334 |

### 18. NASA/Blasius station data: edge-velocity diagnostics

Ratios use the inlet velocity \(U_\infty\); the cutoff is NASA \(\eta_N=4\).

| Re | Method | x | Utop / Uinf | U at NASA eta 4 / Uinf |
|---:|---|---:|---:|---:|
| 1200 | Main | 3 | 1.00928624 | 1.03288567 |
| 1200 | Main | 6 | 1.01452367 | 1.02202583 |
| 1200 | Main | 10 | 1.01669958 | 1.01601245 |
| 1200 | Implicit beta 0.25 | 3 | 1.00928565 | 1.03288436 |
| 1200 | Implicit beta 0.25 | 6 | 1.01452284 | 1.02202477 |
| 1200 | Implicit beta 0.25 | 10 | 1.01669864 | 1.01601153 |
| 50000 | Main | 3 | 1.00035185 | 1.00414644 |
| 50000 | Main | 6 | 1.00045629 | 1.00286471 |
| 50000 | Main | 10 | 1.00055566 | 1.00235167 |
| 50000 | Implicit beta 0.25 | 3 | 1.00035185 | 1.00414646 |
| 50000 | Implicit beta 0.25 | 6 | 1.00045629 | 1.00286478 |
| 50000 | Implicit beta 0.25 | 10 | 1.00055566 | 1.00235176 |
| 100000 | Main | 3 | 1.0002146 | 1.00172251 |
| 100000 | Main | 6 | 1.000259 | 1.00090054 |
| 100000 | Main | 10 | 1.00030465 | 1.0006187 |
| 250000 | Main | 3 | 1.00011825 | 0.999456046 |
| 250000 | Main | 6 | 1.00013053 | 0.999045114 |
| 250000 | Main | 10 | 1.00014578 | 0.998976299 |

The available converged high-Re solutions have sampled wall-friction errors
below 0.73% and streamwise-profile errors below 0.64% of inlet speed. At Re 1,200
these maxima are approximately 3.9% and 4.2%. This does not establish full
solver accuracy: no mesh/domain-convergence or transition study was performed,
and inner-warning rows remain qualified. Details:
[literature report](benchmarks/implicit-momentum-sweep/ACCURACY.md).

### 19. Three-repeat timing summaries

These are derived summaries of experiments 1–6, **not additional runs**.
Inner counts were not instrumented. Wall-clock columns here are medians.

| Re | Method | Convergence status | Wall clock median (s) | Outer | Total inner | Inner u | Inner v | Pressure inner | Min–max (s) |
|---:|---|---|---:|---:|---:|---:|---:|---:|---|
| 1,200 | 1: Current beta 0 | Converged | 12.42 | 3,657 | — | — | — | — | 12.26–12.43 |
| 1,200 | 1: Post-solve beta 0.5 | Converged | 10.03 | 3,715 | — | — | — | — | 10.02–10.03 |
| 1,200 | 1: Post-solve beta 0.9 | Diverged | 1.06 | 189 | — | — | — | — | 1.05–1.06 |
| 1,200 | 2: Main | Converged | 12.46 | 3,657 | — | — | — | — | 12.40–12.49 |
| 1,200 | 2: Current beta 0 | Converged | 12.47 | 3,657 | — | — | — | — | 12.45–12.47 |
| 1,200 | 2: Post-solve beta 0.5 | Converged | 10.06 | 3,715 | — | — | — | — | 10.05–10.06 |
| 1,200 | 3: Main | Converged | 99.24 | 14,105 | — | — | — | — | 99.24–99.28 |
| 1,200 | 3: Post-solve beta 0.5 | Converged | 100.64 | 14,517 | — | — | — | — | 100.57–100.73 |
| 1,200 | 4: Main | Converged | 99.31 | 14,105 | — | — | — | — | 99.26–99.32 |
| 1,200 | 4: Post-solve beta 0.7 | Diverged | 2.27 | 329 | — | — | — | — | 2.26–2.27 |
| 1,200 | 5: Main | Converged | 98.90 | 14,105 | — | — | — | — | 98.88–98.91 |
| 1,200 | 5: Post-solve beta 0.25 | Converged | 101.98 | 14,403 | — | — | — | — | 101.96–102.07 |
| 2,400 | 6: Main | Converged | 77.39 | 9,897 | — | — | — | — | 77.37–77.40 |
| 2,400 | 6: Post-solve beta 0.5 | Converged | 50.58 | 10,125 | — | — | — | — | 50.53–50.61 |

The isolated median wall-time reductions were 19.2% versus current beta zero
in experiment 1, 19.3% versus pristine main in experiment 2, and 34.6% at doubled
inlet velocity in experiment 6. On the original fine case, beta 0.5 instead
took 1.4% more time and beta 0.25 took 3.1% more time than their paired main runs.
These observations did not carry over consistently to the sweeps.

### 20. Inner-warning counts and cap residuals

The following are the distinct reported missed-pressure-tolerance summaries;
saved-reference repetitions are not new warning events.

| Experiment | Re | Method | Pressure solves missing tolerance | Pressure solves attempted |
|---|---:|---|---:|---:|
| 8 | 250,000 | Main, AMG | 4 | 1,719 |
| 8 | 250,000 | Post-solve beta 0.25, AMG | 100 | 1,775 |
| 9 | 50,000 | Implicit beta 0.25, AMG | 34 | 3,394 |
| 9 | 250,000 | Main, AMG; later reused | 4 | 1,714 |
| 12 | 250,000 | Implicit beta 0.5, alphaU 0.25 / alphaP 0.1 | 1 | 12,678 |

In experiment 8, stderr warnings were initially missed because they were
interleaved inside stdout progress lines. Detection was corrected and the CSV
statuses updated from the preserved logs. No numerical results were changed.
Divergence exits do not print the normal final inner-warning aggregate;
its absence must not be interpreted as proof that every preceding solve met tolerance.

The required maximum scaled residual is \(10^{-6}\). All cap-limited runs
below still failed the residual test, not merely the implicit method's extra
small-update criterion. The listed maximum is the u-momentum residual.

| Re | Experiment / parameters | Outer at cap | Final max residual | Target |
|---:|---|---:|---:|---:|
| 1,200 | 11: beta 0.5, both alpha 0.1 | 30,000 | 1.994e-3 | 1e-6 |
| 1,200 | 11: beta 0.5, both alpha 0.05 | 30,000 | 3.204e-3 | 1e-6 |
| 50,000 | 11: beta 0.5, both alpha 0.1 | 30,000 | 6.235e-4 | 1e-6 |
| 50,000 | 11: beta 0.5, both alpha 0.05 | 30,000 | 6.346e-3 | 1e-6 |
| 100,000 | 11: beta 0.5, both alpha 0.1 | 30,000 | 1.746e-4 | 1e-6 |
| 100,000 | 11: beta 0.5, both alpha 0.05 | 30,000 | 3.868e-3 | 1e-6 |
| 250,000 | 11: beta 0.5, both alpha 0.1 | 30,000 | 7.708e-6 | 1e-6 |
| 250,000 | 11: beta 0.5, both alpha 0.05 | 30,000 | 1.870e-3 | 1e-6 |
| 1,200 | 12: beta 0.5, alphaU 0.25 / alphaP 0.1 | 30,000 | 1.186e-3 | 1e-6 |

For the experiment-12 cap stop, the other final residuals were v \(1.170\times10^{-4}\)
and mass \(1.074\times10^{-7}\). None of these cap times was extrapolated to
a convergence time. Finite cap-limited fields are not accepted converged outputs.

### 21. Unmeasured implementation probes and regressions

These were diagnostic/test runs, not timed fine-plate benchmark measurements.
The original cavity comparison uses CG/Jacobi, alphaU 0.7 / alphaP 0.3.
The rotated half-channel comparison uses `outerTolerance 1e-9` in both methods.
The half-channel Re is based on the equivalent full-height channel.

| Re | Method | Convergence status | Wall clock (s) | Outer | Total inner | Inner u | Inner v | Pressure inner |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 100 | Current beta 0 cavity smoke, CG | Converged | not timed | 186 | 7,768 | 763 | 935 | 6,070 |
| 100 | Main cavity smoke, CG | Converged | not timed | 186 | 7,768 | 763 | 935 | 6,070 |
| 100 | Implicit beta 0.25 cavity, CG | Converged | not timed | 171 | 7,450 | 515 | 515 | 6,420 |
| 100 | Implicit beta 0.5 cavity, CG | Diverged | not timed | 754 | 29,000 | 1,826 | 1,824 | 25,350 |
| 1 | Ordinary rotated half-channel, tight stop | Converged | not timed | 466 | 30,587 | 1,872 | 1,875 | 26,840 |
| 1 | Implicit beta 0.25 rotated half-channel, tight stop | Converged | not timed | 461 | 33,594 | 1,386 | 1,388 | 30,820 |

The implicit matrix first-step check compares zero-history momentum with
ordinary SIMPLE at both alpha values multiplied by \(1-\beta\); it distinguishes
the implicit equation from a post-solve velocity blend.

| Check | Recorded metric / result | Threshold / interpretation |
|---|---|---|
| Implicit first step, CG, beta 0.25 | max field difference 1.388e-17 | PASS, 1e-12 |
| Implicit first step, CG, beta 0.5 | 0 | PASS, 1e-12 |
| Implicit first step, AMG, beta 0.25 | 1.110e-16 | PASS, 1e-12 |
| Implicit first step, AMG, beta 0.5 | 0 | PASS, 1e-12 |
| Cavity implicit beta 0.25 vs ordinary, CG | max field difference 7.564e-9; velocity 7.6e-9; pressure 5.2e-9 | PASS, 1e-6 |
| Cavity implicit beta 0.25 vs ordinary, AMG | max field difference 6.616e-9; pressure 5.1e-9 | PASS, 1e-6 |
| Triangular channel implicit beta 0.25 | max field difference 2.998e-5; velocity 4.8e-6 | PASS, 1e-4 |
| Rotated half-channel implicit beta 0.25, original stop 1e-6 | max field difference 4.381e-4; velocity 1.6e-5 | Initial comparison FAIL, 1e-4 |
| Same half-channel, both stops tightened to 1e-9 | max field difference 4.433e-7; velocity 1.8e-8 | PASS, stricter absolute 1e-6 check |
| Ordinary half-channel at original stop vs its tight reference | max field difference 1.271e-3; velocity 5.0e-5 | Diagnostic probe exceeded 1e-3 |
| Cavity alphaU 0.5 vs 0.7 | max field difference 1.162e-8 | PASS, 1e-6 |
| Cavity beta 0 explicitly specified vs default | 0 | PASS, 1e-12 |
| Earlier post-solve cavity beta 0.5 vs default | max field difference 1.357e-7 | PASS, 1e-6; different implementation |
| Cavity AMG vs CG | max field difference 3.063e-8 | PASS, 1e-5 |
| Cavity vs Ghia, Re 100 | max centreline error 0.03830; component errors about 0.037 / 0.038 | PASS, 0.05 |
| Cavity extrema | min u -0.176; max/min v 0.156 / -0.215 | Ghia reference about -0.211 and 0.175 / -0.245 |
| Full channel vs Poiseuille | combined error 0.01634; u error 0.0163; v error 0.0116; pressure slope -12.0559 | PASS, 0.02; exact slope -12 |
| Rotated half-channel vs Poiseuille | combined error 0.003825; u error 0.00382; v error 0.00206; pressure slope -12.0186 | PASS, 0.01 |
| Cavity 20x20 to 40x40 order check | errors 0.03830 to 0.01863; ratio 2.06 | PASS, ratio 1.6–2.5 |
| C99 implicit-momentum algebra | coupled equations, history source and matching face history | PASS; roundoff threshold 1e-12 |
| Known cavity beta 0.5 instability | diverged at outer 754 | Guard rejected as expected; not a stable configuration |
| Cavity alphaU 0.9 instability | solver rejected and wrote no result | Divergence guard test PASS |
| Invalid momentumBeta | -0.1, 1, nan, inf rejected | Input validation PASS |

The half-channel's initial failed comparison was investigated, not silently
reclassified: tighter solves reduced the discrepancy. The final expanded SIMPLE
suite passed, including the explicitly expected beta-0.5 divergence. It does
not establish that every beta is stable. Repeated suite executions are not
additional independent timing measurements.

### 22. RMSProp implementation checks, not performance data

An explicit per-cell RMSProp form was implemented and tested before returning
to the implicit-momentum experiment. It averaged squared candidate corrections
with beta 0.9 and epsilon 1e-8, with separate velocity/pressure rates. It was
then preserved in a named stash on `rmsprop-relaxation`; it is not the implicit
velocity implementation currently under test. **No RMSProp performance sweep
was run**, so no wall/outer/inner benchmark figures are claimed for it.

| RMSProp check | Recorded result |
|---|---|
| C99 squared-history recurrence, zero initialization, sign, epsilon, independent histories | PASS, numerical threshold 1e-12 |
| GPU pressure-only first step, rate 0.001, CG and AMG | PASS: formula matches; full velocity correction unchanged |
| GPU velocity-predictor first step, rate 0.001, CG and AMG | PASS: finite output and changed result |
| Both rates zero vs ordinary cavity | exact field difference 0; PASS at 1e-12 |
| Velocity/pressure rate validation | -1, nan, inf rejected for each rate |
| RMSProp beta validation | -0.1, 1, nan, inf rejected |
| Epsilon validation | 0, -1, nan, inf rejected |
| Mixing momentumBeta 0.5 with either positive RMSProp rate | rejected for both velocity-only and pressure-only settings |
| RMSProp settings without solver simple | rejected |
| SIMPLE regression suite including RMSProp checks | passed, including long plate, channel/cavity and order checks |

### 23. Verification of the two named solver files

After separating the implementations, both were built into the same executable.
The long SIMPLE regression suite passed. These are new **untimed implementation
checks**, not replacement benchmark measurements; the historical tables above
remain unchanged. Raw output:
[dual-form validation log](benchmarks/implicit-momentum-sweep/dual-form-validation.log).

| Check | Result | Threshold |
|---|---:|---:|
| Explicit selector vs default, max field difference | 0 | 1e-12 |
| Implicit beta zero vs vanilla, max field difference | 1.294e-11 | 1e-10 |
| Implicit beta 0.25 vs vanilla, CG | 7.565e-9 | 1e-6 |
| Implicit beta 0.25 vs vanilla, AMG | 6.617e-9 | 1e-6 |
| Tight rotated half-channel, implicit vs ordinary | 3.722e-7 | 1e-6 |
| Zero-history first step, CG beta 0.25 / 0.5 | 1.388e-17 / 0 | 1e-12 |
| Zero-history first step, AMG beta 0.25 / 0.5 | 1.110e-16 / 0 | 1e-12 |
| Unknown / missing momentumForm or use outside SIMPLE | rejected as expected | validation |
| Known implicit cavity beta 0.5 instability | rejected without result | divergence guard |

The small numerical differences between this verification and older probes
reflect separate compiled runs, not altered historical records. No new speedup
claim is made from this file organization.

The complete `tests/run_all.sh --no-build --long` suite also passed: diffusion,
convection-diffusion, both SIMPLE forms, linear-solver unit tests, invalid inputs
and inverted-mesh rejection. Its full output, including reported numerical
errors and linear iteration/residual counts, is preserved in the
[full regression log](benchmarks/implicit-momentum-sweep/dual-form-full-tests.log).

### Archive interpretation

The stored data support a negative result for momentum as a reliable SIMPLE
improvement **at the tested settings**, not a proof that every possible tuning
or formulation must fail. Good sampled wall-friction and profile agreement does
not rescue slower or divergent relaxation configurations, establish complete
solver validation, or validate an unconverged output.

Case files, raw iteration traces, comparison logs, implementation snapshots and
reproduction scripts remain in the linked benchmark directories. Literature
source data and the C99 postprocessor are retained with the implicit sweep.
Unrelated local work and earlier, unrelated benchmark directories are unchanged.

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


