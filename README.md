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


