# Turbulence scaffold

This folder defines a CUDA interface for laminar transport and a future fully
turbulent SA-noft2 model. **SA transport solving is not implemented.**
The existing build script picks these files up automatically; they are not yet
called by SIMPLE and do not change existing cases.

| File | Responsibility |
|------|----------------|
| `turbulence.cuh` | Public configuration, status, lifecycle and effective-viscosity interface |
| `turbulence.cu` | State ownership, laminar zero eddy viscosity, model dispatch |
| `turbulence_internal.cuh` | Private state and model entry points |
| `spalart_allmaras.cu` | SA setup, coefficient kernel, CSR assembly and pending update orchestration |
| `wall_distance.{c,h}` | Host point-to-wall-segment distances for every cell |

`turbulenceCreate(mesh, bc, config, out)` receives a checked host mesh and resolved flow
boundary conditions. `saCreate` computes and uploads wall distances once. It considers
only `PATCH_WALL` faces, with endpoint-clamped projections, not infinite wall lines.
Its initial brute-force setup costs O(cells * wall faces). No mesh-format change is needed.
`saCreate` also allocates current/old modified viscosity, coefficient and gradient
arrays, RHS, a dedicated CSR pattern and matrix values, and shared linear-solver
workspace. It initializes current and old `nuTilda` uniformly from
`config.initialNuTilda` and computes `muT = rho * nuTilda * fv1`.
Set `initialNuTilda` explicitly; the pending flat-plate case uses 6e-7 m^2/s.
Coefficient/gradient arrays start at zero and must be evaluated before assembly.
`saDestroy` releases all SA allocations.

Successful `turbulenceCreate` now means setup succeeded, NOT that transport is implemented.
`saCorrect` still returns `TURB_NOT_IMPLEMENTED`; callers must check it and must
not present the initialized field as a converged turbulent solution.
The laminar path allocates a zero `muT` device array. `muT` is dynamic viscosity;
the SA transported field `nuTilda` is kinematic viscosity. All state is owned by
this module; flow and mesh pointers are borrowed.

Run isolated CPU/GPU unit tests with `bash tests/turbulence/run_unit.sh`. These check
wall distance, assembly coefficients, source signs, upwind boundaries, gradient
boundaries, relaxation and a manufactured linear field on orthogonal/sheared cells.
They do not replace a converged turbulent-flow validation.

`assembleSA` uses the existing corrected outward mass flux, with conservative
first-order upwind. Diffusion uses lagged, distance-weighted modified viscosity
at interior faces, prescribed/extrapolated values at boundaries, and deferred
non-orthogonal flux correction from the old SA gradients. Production and the
gradient-squared source are explicit; wall destruction is Picard-linearized as
a nonnegative diagonal sink. Equation under-relaxation is applied last.
`rho` multiplies diffusion and sources to match the mass-flux convention.

The assembly accepts scalar `BC_FIXED_VALUE` and `BC_FIXED_GRADIENT` views.
A slip face must have zero SA gradient, not `BC_SYMMETRY` (which is a velocity
condition). The future `inletOutlet` condition must be resolved using flux direction
before assembly AND before computing SA gradients. Raw velocity BCs are not valid.
Invalid scalar inputs poison the row diagonal and RHS with NaN; the future caller
must reject non-finite systems rather than write results.

## Future integration

- `src/io/case.{c,h}`: model selection, SA boundary data, initialization and controls.
- `src/solver/simple/simple.cu`, `solveSimpleGPU`: create state, update SA after
  correcting velocity/flux, check turbulence convergence, and destroy state.
- `src/solver/simple/simple.cu`, `assembleMomentum`: variable effective stress
  with consistent face viscosity and symmetric velocity-gradient terms.
- SA-specific boundary geometry/gradient weights must not reuse velocity BCs blindly.
- Validate against an independently specified SA variant and a turbulent flat plate.
  Start with wall-resolved meshes targeting a dimensionless wall distance near one.

This is scaffolding only, not a runnable turbulent-flow option.
