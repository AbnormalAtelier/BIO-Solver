# Tests and cases

Every case lives here, grouped by solver, and each group has its own test script:

    tests/run_all.sh                      # everything (builds ./fvm first); exit status 0 = all passed
    tests/run_all.sh --long               # also the flat plate against Blasius (about 13 s more)
    tests/diffusion/run.sh                # one group only
    tests/convection_diffusion/run.sh
    tests/simple/run.sh [--long]

Every script takes `--no-build` to use the existing `./fvm` instead of running `./build.sh` (which links AmgX if
`./build.sh amgx` was run). Each prints one PASS / FAIL / SKIP line per check, ends with `all ... passed` or
`SOME ... FAILED`, and exits non-zero on any failure. The case runs write `result.vtk` into the case folders,
replacing what was there; all other checks run in temporary folders.

    run_all.sh              runs the three groups, then the checks below that belong to no group
    lib.sh                  helpers shared by the scripts (run a case, expect an error or a warning, order test)
    checklib.py             shared part of the result checkers: reads result.vtk, prints PASS / FAIL
    test_linear.cu          unit tests of the linear solvers
    meshes/                 shared Gmsh meshes (.geo source and .msh) and make_skewed_mesh.py: see meshes/README.md
    diffusion/              cases, run.sh, check.py and README.md for solver diffusion
    convection_diffusion/   ... for solver convectionDiffusion
    simple/                 ... for solver simple (two of its cases, cavity40 and flat_plate_fine, are not tested)

What each group checks, with its cases and expected results, is in its README:
[diffusion/](diffusion/README.md), [convection_diffusion/](convection_diffusion/README.md),
[simple/](simple/README.md). A case fails if the solver exits with an error or prints a `warning:` (for example
a linear solve that hit `maxIter`). The order-of-accuracy checks solve a case on two meshes made from
`meshes/quads.geo` (20x20 and 40x40) and need `gmsh`; they are skipped without it. The case-file keywords are
in [src/io/README.md](../src/io/README.md#case-file-keywords).

To add a case: make a folder with a `case.txt` in its group, then a `run_case <group>/<name> <check model>
<tolerance>` line in that group's `run.sh`.

## Checks in run_all.sh only
**Linear solvers** (`== linear solvers`). `test_linear.cu` solves small systems with CG (ILU(0) and Jacobi),
BiCGStab with Jacobi and with ILU(0), a system that makes BiCGStab break down at its first step, and a matrix whose
values are refilled and factorized again on the same solver (what a SIMPLE iteration does). Each test compares
the residual the solver reports with one computed on the host, so a solver that reports a small residual while
the answer is wrong fails.

**Invalid input** (`== invalid input`). Case files that must be rejected without writing a result: unknown
solver, no `fixedValue` patch, `gamma 0`, flow and scalar patches mixed up, an outlet with one gradient value,
`symmetry` with a value, `nonOrthCorrectors` with `solver simple`, `pTolerance 1`, `pTolerance` without
`solver simple`, `pSolver` other than `cg` / `amg`. And `mesh-inverted`: a mesh distorted so far that cells
invert must stop the run.

## Result checkers (`<group>/check.py`)
    python3 tests/simple/check.py <model> result.vtk [--tol T] [options]

Each group's `check.py` compares a `result.vtk` with an exact solution or reference data, prints one PASS / FAIL
line and exits 0 (pass), 1 (fail) or 2 (bad usage). Run one without arguments to list its models and options:

| Checker                         | Models |
|---------------------------------|--------|
| `diffusion/check.py`            | `linear`, `poisson` |
| `convection_diffusion/check.py` | `convection`, `convection_gradient`, `convection_source` |
| `simple/check.py`               | `cavity`, `channel`, `blasius`, `same` |

`checklib.py` holds what they share: the `result.vtk` readers, the command line and the PASS / FAIL line. A model
is a function that returns the error, the text printed after it, and optionally `False` to fail on a property
whatever the error (the convection models require a bounded, monotone profile that does not vary in y). To add
one, write the function in the group's `check.py` and add it to the dictionary passed to `run()`.
