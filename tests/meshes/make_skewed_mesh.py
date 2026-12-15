"""Distort the interior nodes of a Gmsh 2.2 ASCII mesh of the unit square so the cells become
non-orthogonal and skewed. Boundary nodes do not move, so the domain and the patches are unchanged.
Usage: make_skewed_mesh.py in.msh out.msh [amplitude]      (default amplitude 0.06)
  x += A sin(pi x) sin(2 pi y),   y += A sin(2 pi x) sin(pi y)"""
import math, sys
src, dst = sys.argv[1], sys.argv[2]
A = float(sys.argv[3]) if len(sys.argv) > 3 else 0.06
lines = open(src).read().split("\n")
i = lines.index("$Nodes"); n = int(lines[i + 1])
for k in range(i + 2, i + 2 + n):
    idx, x, y, z = lines[k].split()
    x, y = float(x), float(y)
    nx = x + A * math.sin(math.pi * x) * math.sin(2 * math.pi * y)
    ny = y + A * math.sin(2 * math.pi * x) * math.sin(math.pi * y)
    lines[k] = f"{idx} {nx:.16g} {ny:.16g} {z}"
open(dst, "w").write("\n".join(lines))
