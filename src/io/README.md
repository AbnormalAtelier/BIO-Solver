# Input and output

    case.{h,c}   reads case.txt, matches its boundary conditions to the mesh patches
    vtk.{h,c}    writes the result as a legacy VTK file

## Result file (`vtk.c`)
`writeVTK` (scalar solvers) and `writeVTKFlow` (`solver simple`) write a legacy VTK unstructured grid in ASCII.
ParaView and VisIt open it directly. For the 20x20 cavity it looks like this:

    # vtk DataFile Version 3.0
    fvm result
    ASCII
    DATASET UNSTRUCTURED_GRID
    POINTS 441 double          one line per mesh node: x y 0
    CELLS 400 2000             one line per cell: node count, then node indices (from 0, counter-clockwise)
    CELL_TYPES 400             one line per cell: 5 = triangle, 9 = quad
    CELL_DATA 400
    SCALARS p double 1         scalar solvers: SCALARS phi double 1
    LOOKUP_TABLE default
                               one value per cell
    VECTORS U double           scalar solvers: VECTORS grad_phi double
                               one line per cell: x y 0

The second number after `CELLS` is the total number of integers in that block (node counts plus node indices).

| Solver                                | Scalar | Vector |
|---------------------------------------|--------|--------|
| `diffusion`, `convectionDiffusion`    | `phi`  | `grad_phi`: the least-squares cell gradient of `phi` |
| `simple`                              | `p`    | `U`: velocity (u, v) |

- Every field is **cell data**: one value per cell, the cell-centre value of the finite-volume solution. In
  ParaView each cell shows a flat colour. Apply the `Cell Data to Point Data` filter for smooth contours, and use
  `Glyph` on `U` to show velocity arrows.
- Numbers are written with `%.16g`, so they keep full double precision.
- `main.c` writes no file if any value is NaN or Inf: it stops with `error: the solution is not finite` and
  a non-zero exit status.
- ASCII files are large: the 33,600-cell `flat_plate_fine` result is 4.4 MB.
- The test checkers (`tests/checklib.py`) find the fields by position: the first `LOOKUP_TABLE` block is `phi`
  (or `p`), and the first `VECTORS` block is `U`. If you add a field before these, update `checklib.py` too.

## Case file (`case.c`)
The keywords are listed below, under [Case-file keywords](#case-file-keywords); the cases in `tests/` are
working examples of each solver.

`readCase` sets every default first, then reads the file line by line. It exits with
`error: <file>:<line>: <reason>` on a bad line, and with `error: <file>: <reason>` on a value that would fail
later or quietly give a wrong answer (see "Checks" below). Paths in `mesh` and `output` are
relative to the folder of the case file.

`resolveBCs` (scalar solvers) and `resolveFlowBCs` (`solver simple`) match the case-file `patch` lines to the
mesh patches by name. A mesh patch without a `patch` line, or a `patch` line naming no mesh patch, is an error.

`resolveFlowBCs` turns each flow patch (`wall`, `inlet`, `outlet`) into one (type, value) pair per field, in the
same `BC_FIXED_VALUE` / `BC_FIXED_GRADIENT` form the scalar kernels use. Its `hasOutlet` flag is 0 when no patch
fixes the pressure (a closed cavity): the solver must then pin the pressure in one cell.

## Case-file keywords
A `#` starts a comment anywhere on a line. An unknown keyword is an error.

    solver diffusion | convectionDiffusion | simple   # optional, default diffusion
    mesh   plate.msh        # required; relative to the case file, or an absolute path
    output result.vtk       # default: result.vtk next to the case file
    gamma 1.0               # default 1
    source 0.0              # default 0
    tolerance 1e-12         # linear solves: relative residual (default 1e-10)
    maxIter 10000           # linear solves: maximum iterations (default 10000)
    nonOrthCorrectors 3     # correction passes for non-orthogonal meshes (maximum, if a tolerance is set; default 2)
    nonOrthTolerance 1e-8   # optional: stop correcting once phi changes less than this (relative)
    patch <physical-curve-name> fixedValue <v> | fixedGradient <g> | zeroGradient
    rho 1.0                 # convectionDiffusion and simple (default 1)
    velocity <u> <v>        # convectionDiffusion only: uniform velocity; an error with any other solver

Every mesh patch needs exactly one `patch` line, and at least one patch must be `fixedValue`.
`fixedGradient <g>` is the gradient along the **outward** normal.

The source term has the same sign convention in both scalar solvers: `source` is the right-hand side of
`div(gamma grad phi) - div(rho u phi) = source`, so a positive `source` lowers `phi`.

### Flow cases (`solver simple`)
    solver simple
    mesh   ../../meshes/quads.msh
    rho 1.0
    mu  0.01                # dynamic viscosity, required
    alphaU 0.7              # under-relaxation of velocity (default 0.7)
    alphaP 0.3              # under-relaxation of pressure (default 0.3)
    momentumBeta 0          # update history, 0 <= beta < 1 (default 0: ordinary SIMPLE)
    momentumForm explicit  # explicit post-solve (default) | implicit velocity matrix/RHS
    outerIter 2000          # maximum number of SIMPLE iterations (default 1000)
    outerTolerance 1e-6     # stop once the scaled residuals are below this (default 1e-6)
    tolerance 1e-3          # inner solves: reduce their starting residual by this factor
    pTolerance 0.1          # the pressure-correction solve: the same, looser (default 0.1)
    pSolver cg              # pressure solver: cg (Jacobi CG, default) or amg (AmgX: ./build.sh amgx first)
    patch <name> wall [u v] | inlet <u> <v> | outlet <p> [dudn dvdn] | symmetry

Each patch kind sets the BC of both fields:

| Kind             | Velocity                         | Pressure      |
|------------------|----------------------------------|---------------|
| `wall`           | fixed, `0 0` (no slip)           | zeroGradient  |
| `wall <u> <v>`   | fixed (moving wall)              | zeroGradient  |
| `inlet <u> <v>`  | fixed                            | zeroGradient  |
| `outlet <p>`     | zeroGradient                     | fixed         |
| `outlet <p> <dudn> <dvdn>` | fixed gradient along the outward normal | fixed |
| `symmetry`       | no velocity through the face, no shear on it (slip); any orientation | zeroGradient |

Without an outlet the pressure level is free, and the solver pins it in one cell. Flow patches and scalar
patches (`fixedValue` ...) cannot be mixed, and `mu`, `alphaU`, `alphaP`, `outerIter`, `outerTolerance`, `pTolerance`, `pSolver` are
and `momentumBeta` / `momentumForm` are errors without `solver simple`.
`momentumForm` must be `explicit` or `implicit`; beta zero gives ordinary SIMPLE
with either file. `nonOrthCorrectors` and `nonOrthTolerance` are errors with SIMPLE: it adds the
non-orthogonal correction once per outer iteration, so there are no passes to set.

### Checks
The case file is checked before anything runs: `gamma`, `rho`, `tolerance` must be positive, `maxIter` at least
1, every number finite, and no patch may be given twice. With `solver simple`, `mu` and `outerTolerance` must
also be positive, `alphaU` and `alphaP` above 0 and at most 1, `pTolerance` above 0 and below 1, and
`outerIter` at least 1.
