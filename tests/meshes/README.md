# Meshes

Shared Gmsh meshes. Cases (in `tests/<group>/<case>/`) use them through a path relative to their `case.txt`, for example
`mesh ../../meshes/triangles.msh`.

| Mesh              | Domain      | Cells                                                       | Used by |
|-------------------|-------------|-------------------------------------------------------------|---------|
| `quads`           | unit square | 20x20 structured quads                                      | `inflow_gradient`, `high_pe`, `source`, `cavity`; the order tests refine it (`N = 21` and `41`) |
| `quads40`         | unit square | 40x40 structured quads                                      | `basic`, `cavity40` |
| `quads80`         | unit square | 80x80 structured quads                                      | `poisson` |
| `triangles`       | unit square | 944 unstructured triangles (`lc = 0.05`)                    | `gradient`, `diagonal_triangles` |
| `channel`         | 3 x 1       | 2788 unstructured triangles (`lc = 0.05`)                   | `channel` |
| `channel_half`    | 3 x 0.5, turned by 30 degrees | 1444 unstructured triangles (`lc = 0.05`) | `channel_half` |
| `flat_plate`      | 14 x 2: plate 0..12, free stream -2..0 | (40 + 100) x 60 quads in two blocks, graded towards the wall and the leading edge | `flat_plate` |
| `flat_plate_fine` | 14 x 2: plate 0..12, free stream -2..0 | (80 + 200) x 120 quads in two blocks, graded towards the wall and the leading edge | `flat_plate_fine` |

All of them have the patches `left`, `right`, `top`, `bottom`; the flat plates also `upstream`, the floor ahead
of the plate (`bottom` is the plate itself). Only `tests/diffusion/skewed` keeps its own
`plate.msh` (see below).

## Making and regenerating meshes
Each `.geo` (Gmsh script) is the source of the `.msh` with the same name. Both are committed, so the cases and
the tests run without gmsh. After changing a `.geo`, regenerate its `.msh` from the repository root:

    gmsh -2 -format msh2 tests/meshes/quads.geo -o tests/meshes/quads.msh

With gmsh 4.12.1 this reproduces every `.msh` here byte for byte. The `skewed` case's mesh is `quads.msh` with
its interior nodes moved:

    python3 tests/meshes/make_skewed_mesh.py tests/meshes/quads.msh tests/diffusion/skewed/plate.msh 0.06

## Rules for new meshes
- The reader takes Gmsh **format 2.2 ASCII** (`-format msh2`). Any other format (4.x, binary) is first converted
  by calling `gmsh` (a note is printed), so `gmsh` must then be on `PATH`.
- Every boundary curve must be in a `Physical Curve("name")`, and the surface in a `Physical Surface`.
  Gmsh does not write un-grouped entities once any physical group exists, and a boundary face without a
  physical curve is an error.
- The physical curve names are the patch names that the case file gives boundary conditions to.
- Triangles and quads are supported.

## Checks when a mesh is read
Before solving, the mesh is checked and one line is printed, for example
`mesh quality: non-orthogonality max 25.3 deg, mean 1.6 deg`. The run stops if a cell has no area, if a face
normal points away from its neighbour (inverted or badly distorted cells), or if a cell's neighbours are
collinear. Above 70 degrees it warns that the non-orthogonal correction will need many passes.
