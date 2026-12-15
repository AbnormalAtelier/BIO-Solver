# Solvers

Each solver is a folder with a `.cu` file and a `.h` that declares one plain C function, called from
`src/main.c` (CUDA must be compiled by nvcc, so the solver files are `.cu`):

| Folder                  | Function            | Assembly kernels                  | Linear solver |
|-------------------------|---------------------|-----------------------------------|---------------|
| `diffusion/`            | `solveDiffusionGPU` | `assembleK`                       | PCG, ILU(0) |
| `convection_diffusion/` | `solveConvDiffGPU`  | `assembleK` (first-order upwind)  | BiCGStab, Jacobi |
| `simple/`               | `solveSimpleGPU`    | `assembleMomentum`, `gradVelocity`, `computeFlux`, `assemblePressureCorrection`, `correct` | BiCGStab, Jacobi (momentum); CG, Jacobi or AmgX AMG (pressure, `pSolver`); see [simple/README.md](simple/README.md) |

`common/` is shared by all of them:

    fvm_common.{cuh,cu}   device copy of the mesh (Dev), CSR pattern (Csr), least-squares cell gradient,
                          deferred non-orthogonal correction, launch and convergence checks
    linear.{h,cu}         cuSPARSE (SpMV, triangular solves) + cuBLAS (dot, axpy), host ILU(0) factor:
                          conjugate gradient (SPD) with ILU(0) or Jacobi, and BiCGStab with Jacobi or ILU(0)
                          (general matrices)
    amg.{h,cu}            NVIDIA AmgX: CG with an aggregation-AMG V-cycle, for SIMPLE's 'pSolver amg';
                          compiled in when build.sh finds AmgX (./build.sh amgx; stubs that stop with an
                          error otherwise)

AmgX is only used by SIMPLE's pressure solve; see [simple/README.md](simple/README.md#convergence).

The scalar solvers follow the same steps: copy the mesh to the GPU (`devCreate`), build the CSR pattern
(`csrCreate`), assemble the matrix with one thread per cell straight into CSR (no atomics), then
`solveWithNonOrthCorrection`: solve, update the right-hand side with the non-orthogonal correction, solve again.

## Adding a solver
A new solver is a new folder under `src/solver/` with its `.cu` and `.h`, plus a value in `enum SolverType`
(`src/io/case.h`), the `solver` parser (`case.c`) and the `switch` in `main.c`.

`build.sh` compiles every `.c` and `.cu` under `src/` automatically, so new files need no build changes.
Solver files include the shared headers by bare name (`#include "fvm_common.cuh"`, `#include "linear.h"`);
`build.sh` passes `-Isrc/solver/common` so they are found.

## Conventions (read before editing the kernels)
- `Sx, Sy` of a face entry is the **outward** face area vector seen from the cell that owns the entry
  (its length is the face area; unit depth). An interior face appears twice, once per cell, with opposite `S`.
- Mass flux through a face: `F = rho (u . S)`. **`F > 0` means flow leaves the cell**, `F < 0` means it enters.
  (A 1D textbook `F_w = rho u A` is the opposite sign on the west face.)
- Each cell's row is `aP * phi_P - sum(aNb * phi_nb) = rhs`, with `aP > 0` and the off-diagonals stored as `-aNb`.
  Diffusion gives `aNb = gamma |S|^2 / (S . d)`, and the source enters as `rhs = -source * vol`.
- First-order upwind per face (convection-diffusion solver): outflow adds `F` to `aP`; inflow adds `-F` to `aNb`.
  SIMPLE uses a different `aP`, see [simple/README.md](simple/README.md).
  Boundary faces: fixedValue inflow puts `-F * phi_b` on the rhs, outflow adds `F` to `aP`;
  fixedGradient uses the extrapolated face value `phi_P + g * dn` (so `aP += F`, `rhs -= F * g * dn`).
- The non-orthogonal part of the diffusion flux is deferred to the rhs (`nonOrthCorrectors` passes; SIMPLE adds
  it once per outer iteration instead).
- Boundary values in the device mesh (`Dev`): `bcType[patch]`, and `bcValU[patch]`, the fixed value or the
  outward-normal gradient. The scalar solvers keep phi in `bcValU` (`bcValV` is null); SIMPLE keeps u in
  `bcValU` and v in `bcValV`. A third type, `BC_SYMMETRY`, only appears in SIMPLE's velocity view: `gradK`
  never sees it (pressure is zeroGradient there), and `rhsK` adds no boundary correction for it, as for an
  outlet.

## What a run prints
Each pass of a scalar solver prints the linear solver's iteration count, the **true** relative residual
`|b - A x| / |b|` (recomputed from scratch, not the value updated inside the iteration), and from pass 1 on the
relative change of `phi` caused by that non-orthogonal correction pass.

`solver simple` first prints the BCs of every patch (and a note when no patch fixes the pressure, so it is
pinned in one cell), then one line at iteration 1 and every 50 iterations: the three scaled residuals (u, v,
mass) and the relative change of u, v, p. It ends with `SIMPLE converged in N iterations`, or with
`warning: SIMPLE stopped after N iterations (outerIter)`.

Problems are reported instead of being hidden:
- `warning: <solver> pass k stopped ...` (scalar solvers): the linear solve did not reach `tolerance` (for example
  `maxIter` was hit).
- `warning: SIMPLE inner solves stopped before reaching 'tolerance' ...`: printed once, at the end, with how many
  momentum and pressure solves hit `maxIter`.
- `error: SIMPLE diverged at iteration N ...`: a scaled residual went above 1e6, or is not finite. The run stops
  with a non-zero exit status and no result file is written. Lower `alphaU` and `alphaP`.
- `warning: non-orthogonal correction not converged ...`: `phi` still changed by more than 1e-3 (or by more than
  `nonOrthTolerance`, if set) in the last pass. Increase `nonOrthCorrectors`. Distorted meshes need many passes:
  the `skewed` case uses 20.
- `error: the linear system is not finite ...` / `error: the solution is not finite ...`: NaN or Inf appeared.
  The run stops with a non-zero exit status and no result file is written.

## Linear solvers (`common/linear.cu`)
BiCGStab restarts from the true residual when it breaks down, and keeps the best iterate, so a restart
never returns something worse than it started with.
Both solvers stop a round after 1000 iterations without a new best residual, so a system that cannot be
solved does not run to `maxIter`.

The preconditioner is an ILU(0) factor computed on the host (the triangular solves run on the GPU); for the
symmetric diffusion matrix it is the same as incomplete Cholesky. The convection-diffusion solver uses Jacobi:
ILU(0) is available for BiCGStab (call `linearFactorize` first) and needs about 3x fewer iterations, but each
iteration is slower on the GPU, so it took longer overall in tests (0.78 s vs 2.97 s on a 320x320 mesh).
SIMPLE's pressure solve uses CG with Jacobi (`linearSolveCGJacobi`) for the same reason: the ILU(0) triangular
solves were 80% of its run time.

CG keeps its scalars (r.z, p.Ap) on the GPU: the dot products write into device memory (cuBLAS device pointer
mode) and the update kernels read them, so an iteration never makes the host wait for the GPU. The host reads
the residual only every 10 iterations (`CG_CHECK`), so a solve can run up to 9 iterations past its tolerance.
This halved the SIMPLE flat-plate run time (75 s to 33 s).
With Jacobi, those 10 iterations and the residual dot product are recorded once as a CUDA graph (about 60
kernels) and replayed with one launch, which cut it further to 27 s: on small meshes the host could not launch
kernels as fast as the GPU ran them. The graph stores its pointers, so it is recorded again if CG is called
with a different `x`. cuSPARSE and cuBLAS run on the solver's own stream (`s->stream`) so they can be recorded.

BiCGStab keeps its scalars on the GPU too, but the host still checks after every iteration (SIMPLE's momentum
solves need only 3-5): one copy of (|r|^2, status, |s|^2) instead of eight separate waits. The breakdown checks
(rho, omega or r0.v about 0, t.t = 0) and the half-step convergence test run in the update kernels and set the
status; once it is set the remaining updates of that iteration do nothing, and the host restarts the round as
before. This cut the SIMPLE flat plate from 15 s to 12.5 s.
