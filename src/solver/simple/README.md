# SIMPLE flow solver

Steady incompressible flow (u, v, p), `solver simple`. Collocated (u, v, p all at cell centres), first-order
upwind for convection. The case-file keywords and patch kinds are in [src/io/README.md](../../io/README.md#case-file-keywords);
the sign conventions shared with the other solvers are in [../README.md](../README.md).

The Re = 100 lid-driven cavity (`tests/simple/cavity`) converges in 186 iterations and is checked against
Ghia et al. (1982) by the tests.

## Named implementations

- `simple_explicit.cu`: post-solve velocity-update blending.
- `simple_implicit.cu`: velocity-history source inside the momentum matrix.
- `simple.c`: public `solveSimpleGPU` dispatcher.

`momentumForm explicit` is the default. Use `momentumForm implicit` to select
the implicit file. Both accept `momentumBeta`, `alphaU`, `alphaP`, and either
CG/Jacobi or AmgX pressure solves. Both return ordinary SIMPLE at beta zero.
These names distinguish momentum-history placement, not time integration.

## Outer iteration
1. pressure gradient `dpdx, dpdy` from `p` (`launchGrad` with the pressure BCs)
2. `assembleMomentum`: the u and v matrices (same off-diagonals) and right-hand sides; `gradVelocity` and `launchRhs` add the
   non-orthogonal part of the viscous flux to the right-hand sides; solve u and v (BiCGStab, Jacobi)
3. `computeFlux`: face mass fluxes `F*` with Rhie-Chow interpolation and the Majumdar relaxation term
4. `assemblePressureCorrection`, then CG for `p'` (Jacobi, or AmgX AMG with `pSolver amg`), starting from 0,
   to `pTolerance`
5. `launchGrad` of `p'`, then `correct`: fluxes with the full `p'`, `u -= (vol / aP) * grad p'`, `p += alphaP * p'`
6. repeat until the scaled residuals are below `outerTolerance`

u, v and p' use three `LinearSolver`s on the same sparsity pattern (`valU`, `valV`, `valP`). The u and v matrices
have the same off-diagonals, and their diagonals differ only next to a symmetry plane. All three use Jacobi
preconditioning. The pressure solve used to be CG with ILU(0): it needs half the iterations (42 against 82 per
outer iteration on the flat plate), but its two triangular solves per iteration run almost serially on a
structured mesh (about 300 us each on 8400 cells) and were 80% of the run time. With Jacobi the flat plate took
1m15s instead of 2m45s, with the same iterations and the same answer. With the later changes (GPU-side CG
scalars and CUDA graphs, `pTolerance 0.1`, GPU-side BiCGStab scalars; see [../README.md](../README.md#linear-solvers-commonlinearcu)
and below) it takes about 12.5 s.
`F` starts at 0 (there is no `aP` for Rhie-Chow before the first momentum assembly).

## Explicit momentum relaxation

This section describes `momentumForm explicit` in `simple_explicit.cu`.

`momentumBeta` (default 0, range \(0 \leq \beta < 1\)) adds an exponential moving
average of updates, with zero initial history. For a relaxed SIMPLE candidate
\(T_*\), the stored step is
\[
s^{k+1}=\beta s^k+(1-\beta)(T_*-T^k),\qquad T^{k+1}=T^k+s^{k+1}.
\]
This stores \(\alpha V\): the existing `alphaU` / `alphaP` relaxation is already
in the candidate, and is not applied twice. Velocity uses the implicitly relaxed
momentum-solve candidate, before Rhie-Chow and pressure projection. Pressure uses
\(T_*-T^k=\alpha_P p'\). The velocity and face-flux pressure corrections remain
full-strength to enforce continuity; no history is applied to those corrections.
This is momentum on SIMPLE updates, not on a loss-function gradient. `momentumBeta 0`
skips history allocation and the predictor kernel, preserving the original path.
Large beta is not guaranteed to accelerate or stabilize SIMPLE; benchmark it for
the chosen case rather than assuming gradient-descent convergence properties.

## Implicit momentum relaxation

`momentumForm implicit` selects `simple_implicit.cu`. With unrelaxed diagonal
\(A_P\), previous predictor increment \(W^k\), and
\(\gamma=\alpha_U(1-\beta)\), its velocity equation is
\[
\frac{A_P}{\gamma}u_P^*+\sum_N A_{PN}u_N^*
=b_P+(1-\gamma)\frac{A_P}{\gamma}u_P^k
 +\beta\frac{A_P}{\gamma}W_P^k.
\]
The solved neighbour values are implicit; no post-solve velocity blending is
performed. The v equation is analogous, including its symmetry diagonal.
`aPout` uses the same gamma. After the flux calculation consumes old history,
the new predictor increment \(W^{k+1}=u^*-u^k\) is recorded.

Face fluxes use Majumdar's coefficient \(1-\gamma\) and the matching extra term
\[
\beta\left(Q_f^k-\rho\,\overline{\mathbf W^k}\cdot\mathbf S_f\right),
\]
where \(Q_f^k\) is the previous predicted-flux increment, before pressure
projection. All histories start at zero. Pressure retains the same explicit
momentum EMA as in the explicit file; pressure-correction velocity and flux
projections remain full-strength.

This experimental formulation is not guaranteed stable. The saved sweeps in
the root README document both its failures and the cases that converged slowly.

## Convergence
Three scaled residuals, each a sum of `|row residual|` over the cells divided by its largest value
in the first 5 iterations: u and v momentum (`b - A u` before the solve, `linearResidual`; at a steady state
`u = u_old`, so relaxation drops out) and mass (the continuity error of `F*`, the pressure-correction rhs,
`linearSumAbs`). The loop stops when all three are below `outerTolerance`, and stops with an error (diverged, no
result written) as soon as one of them is above 1e6 or not finite. The relative change of u, v, p per
iteration is printed too. It is diagnostic for the explicit file; the implicit
file additionally requires small relative u/v/p changes with beta enabled,
because its inertial source can temporarily cancel a defect before a fixed point.

The final `SIMPLE work` line reports outer iterations and cumulative inner
iteration counts for u, v and pressure, plus their sum. Counts are the Krylov
solvers' returned iteration counts (CG includes batched steps); a BiCGStab
iteration and a CG iteration do not have equal cost. The same summary is printed
on SIMPLE divergence and includes work in the last, partially completed outer
iteration. No additional device synchronization is needed to collect the counts.

The inner `tolerance` is relative to each solve's starting residual (like OpenFOAM's `relTol`). Measured against
`|b|`, a solve stops doing work once the outer residual is below `tolerance * |b|`, and SIMPLE stalls there
(the momentum residual froze at about 1e-2 on the cavity).

The pressure-correction solve has its own, looser tolerance, `pTolerance` (default 0.1, OpenFOAM's usual `relTol`
for p): the next outer iteration replaces most of p' anyway. On the flat plate it changed neither the number of
outer iterations (3656 at 1e-3, 3657 at 0.1) nor the result, and cut the time from 27 s to 15 s; the fine plate
went from 3 min 9 s to 33 s for 5000 iterations. Looser still (0.3, 0.5) saves a little more but starts to add
outer iterations (3671, 3684).

`pSolver amg` solves the pressure correction with NVIDIA AmgX (CG preconditioned by one aggregation-AMG V-cycle,
like OpenFOAM's GAMG) instead of Jacobi CG. AMG needs far fewer CG iterations (about 4-9 per solve against
50-180), but each one is a V-cycle over 10+ levels of small kernels, and building the hierarchy costs more than
a whole Jacobi-CG solve. So the hierarchy is rebuilt only every 10 solves, keeping the aggregates
(`AMG_REBUILD` in `amg.cu`). Pressure-solve time per outer iteration (flat-plate meshes, `pTolerance 0.1`):

| Cells | Jacobi CG | AMG, rebuilt every solve | AMG, rebuilt every 10 |
|-------|-----------|--------------------------|-----------------------|
| 8.4k  | 1.1 ms    | 3.8 ms                   | 1.55 ms               |
| 134k  | 11.2 ms   | 14.6 ms                  | 9.0 ms                |
| 538k  | 52.7 ms   | 42.6 ms                  | 34.1 ms               |

Same answer and same number of outer iterations either way. AMG starts to pay off above about 100k cells; on
the flat plates (8.4k and 34k) the whole run takes the same time with either, so `cg` stays the default.

Cavity at Re = 100 against Ghia et al. (1982) (Ghia: min u on x = 0.5 is -0.211, max / min v on y = 0.5 are
0.175 / -0.245): 20x20 gives -0.176 and 0.156 / -0.215, 40x40 gives -0.193 and 0.167 / -0.231. The vortex is
right and approaches Ghia at first order, as expected of upwind convection.

## Discretisation
**Momentum** (`assembleMomentum`), per face, with `F` the stored flux of the previous iteration:

    interior:        aNb = D + max(-F, 0),  D = mu |S|^2 / (S . d)
    wall / inlet:    aP += D_b + max(-F, 0),  rhs += (D_b + max(-F, 0)) * u_b    (u_b, v_b from bcValU, bcValV)
    outlet:          rhs += mu |S| g - F g dn                                     (g = du/dn, dv/dn from the case file)
    symmetry:        aP_u += 2 D_s nx^2,  rhsU -= 2 D_s nx ny v_P;  aP_v += 2 D_s ny^2,  rhsV -= 2 D_s nx ny u_P
                     (D_s = mu |S| / (2 dn), n the outward unit normal; aPout gets D_s, see below)
    aP = sum of the aNb and boundary terms above
    rhsU = -dp/dx * vol + boundary terms,  rhsV = -dp/dy * vol + boundary terms
    non-orthogonal:  rhsU += mu * sum over faces of T . grad u   (T = S - E, see below; same for v)
    relaxation:      aP /= alphaU;  rhsU += (1 - alphaU) * aP * u_old  (same for v)

`D` only covers the part of the viscous flux along `d`, the line between the two cell centres. On a
non-orthogonal face `S = E + T` with `E = (|S|^2 / (S . d)) d`, and the rest, `mu T . grad u`, is added to the
right-hand side from the current velocity gradient (`gradVelocity`, least squares as `gradK`, with the velocity
BCs) by `launchRhs`, the same kernel the scalar solvers use for their correction passes. SIMPLE adds it once
per outer iteration, and it converges with the outer loop; `nonOrthCorrectors` and `nonOrthTolerance` are
therefore errors with `solver simple`. On a mesh of rectangles `T = 0` and nothing changes.

A symmetry face is treated as an interior face to the mirror image of the cell: centre `2 dn` away, velocity
`u_M = u_P - 2 (u_P . n) n`, coefficient `D_s`. Its flux `D_s (u_M - u_P) = -2 D_s (u_P . n) n` lets no velocity
through the plane and puts no shear on it. The `u_P` part of the u component goes on u's diagonal, and the `v_P`
part on the rhs with the previous iteration's v (and the other way round for v); for a plane along x or y the
rhs part is zero and the face is fully implicit. This is why u and v have their own matrix values.
`aPout`, the one `aP` per cell used for `d = vol / aP` (Rhie-Chow, pressure correction), gets `D_s`: what the
full domain has on that cell's diagonal. A half domain with a symmetry plane then gives exactly the full domain's
answer (checked: 60x10 half channel against 60x20 full channel, to 2e-8).

Convection only adds inflow faces to `aP` (`aP = sum aNb`), not outflow faces as in the convection-diffusion
solver. The two forms differ by `u_P * sum(F)`, the cell's continuity error, which is zero for a uniform velocity
but not during SIMPLE iterations; this form keeps the matrix diagonally dominant while it is not.
Relaxation only changes the diagonal and the rhs, so the off-diagonals are written inside the face loop (into
both matrices). `aP` (relaxed) is also written to `aPout`, for `d = vol / aP`.

**Face flux** (`computeFlux`), interior face between P and N:

    F = rho * ( uf . S  -  df * k * ( (p_N - p_P)  -  avg(grad p) . d ) )  +  (1 - alphaU) * (F_old - rho * uf_old . S)
    uf = (u_P + u_N) / 2,  df = (vol_P / aP_P + vol_N / aP_N) / 2,  avg(grad p) = (grad p_P + grad p_N) / 2,
    k = |S|^2 / (S . d)

The `df` term is the Rhie-Chow correction: the compact pressure difference across the face minus the averaged
cell gradient, both along `d` (the `E` part of `S`). It vanishes for a linear pressure on any mesh, and removes
the checkerboard pattern a plain average allows. (Dotting the averaged gradient with `S` instead leaves
`-grad p . T`, a spurious flux on non-orthogonal faces.) It gives exactly opposite values on the two sides of a
face.

The last term is Majumdar's correction. `df` contains the relaxed `aP` (divided by `alphaU`), so without it the
strength of the Rhie-Chow term, and with it the converged answer, depends on `alphaU` (1.3% of the lid speed
between 0.5 and 0.7 on the cavity). With it, at convergence (`F = F_old`, `u = u_old`)
`F = rho (uf . S - rc / alphaU)`, with `rc` the Rhie-Chow term, and `rc / alphaU` uses the unrelaxed `aP`:
`alphaU` 0.5 and 0.7 give the same field to 1e-11. `F_old` is the corrected flux of the last iteration (0 at the start, like `u_old`).

Boundary faces: wall and inlet `F = rho (u_b . S)` (0 on walls, including a moving lid); symmetry `F = 0`; outlet
uses the face velocity extrapolated from the cell, `u_P + (du/dn) dn`.

**Pressure correction** (`assemblePressureCorrection`): `aP' p'_P - sum(aN' p'_N) = -sum(F)` with
`aN' = rho df |S|^2 / (S . d)`, the same factor as the Rhie-Chow term. Wall and inlet faces add nothing
(`dp'/dn = 0`), and so do symmetry faces; an outlet adds `rho (vol_P / aP_P) |S|^2 / (S . d_b)` to `aP'` (`p' = 0` there). Symmetric, so
CG. Without an outlet the matrix is singular and cell 0 is pinned (`aP' *= 1e3`).

**Correction** (`correct`): `F += coef (p'_P - p'_N)` with the same `coef` as the matrix (outlet: `p'_N = 0`),
then per cell `u -= (vol / aP) dp'/dx`, `v -= (vol / aP) dp'/dy`, `p += alphaP p'`.

## Device data
The solver uses three device views of the mesh that share the geometry arrays and differ only in the BC
pointers: `dU` (velocity: `bcValU` = u, `bcValV` = v; `bcType` is `BC_FIXED_VALUE` on walls and inlets,
`BC_FIXED_GRADIENT` on outlets, `BC_SYMMETRY` on symmetry patches), `dP` (pressure: zeroGradient except on
outlets) and `dC` (pressure correction: same types as `dP`, value 0). `devDestroy` is called once, on `dU`; the extra BC arrays are freed by hand.
