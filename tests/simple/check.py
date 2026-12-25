"""Check a SIMPLE result.vtk (cell data p and U) against reference data.
Usage: python3 tests/simple/check.py <model> result.vtk [--tol T] [options]
  cavity    lid-driven cavity, Re = 100: u on the vertical and v on the horizontal centreline against Ghia, Ghia &
            Shin (1982); metric: max |difference| at the Ghia points. The centrelines are the average of the two
            cell columns / rows nearest 0.5 (structured quads).
  channel   fully developed laminar channel flow, height 1, mean velocity 1, mu = 1, the channel turned by --angle
            degrees: u = 6 y (1 - y), v = 0, dp/dx = -12 for 1.5 <= x <= 2.5 (x along the channel, y across it,
            from the wall). A half channel (0 <= y <= 0.5, symmetry at y = 0.5) has the same solution.
            metric: the largest of max |u - exact|, max |v| and |dp/dx + 12| / 12 (dp/dx from a least-squares
            plane through p)
  blasius   flat plate, U = 0.1, nu = 0.001, leading edge at x = 0, structured quads: displacement thickness at
            x = 3, 6, 10 against Blasius, 1.7208 x / sqrt(Re_x); metric: max relative difference (wall shear is
             printed as well). Override reference parameters with --u0 (default 0.1) and --nu (default 0.001).
  same      a flow result against another one on the same mesh (--ref other.vtk); metric: the largest of
            max |U - U_ref| (both components) and max |p - p_ref| (each without its mean)
Exit status 0 = pass, 1 = fail."""
import math, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from checklib import load, load_cells, load_u, run

# Ghia, Ghia & Shin (1982), Re = 100: u(y) on x = 0.5 and v(x) on y = 0.5
GHIA_U = [(0.0547, -0.03717), (0.0625, -0.04192), (0.0703, -0.04775), (0.1016, -0.06434), (0.1719, -0.10150),
          (0.2813, -0.15662), (0.4531, -0.21090), (0.5000, -0.20581), (0.6172, -0.13641), (0.7344, 0.00332),
          (0.8516, 0.23151), (0.9531, 0.68717), (0.9609, 0.73722), (0.9688, 0.78871), (0.9766, 0.84123)]
GHIA_V = [(0.0625, 0.09233), (0.0703, 0.10091), (0.0781, 0.10890), (0.0938, 0.12317), (0.1563, 0.16077),
          (0.2266, 0.17507), (0.2344, 0.17527), (0.5000, 0.05454), (0.8047, -0.24533), (0.8594, -0.22445),
          (0.9063, -0.16914), (0.9453, -0.10313), (0.9531, -0.08864), (0.9609, -0.07391), (0.9688, -0.05906)]


def centreline(cen, val, along):   # profile of val on the centreline: along = 0 -> x = 0.5 (vs y), 1 -> y = 0.5 (vs x)
    across = 1 - along
    lines = sorted({round(c[along], 6) for c in cen}, key=lambda t: abs(t - 0.5))[:2]
    prof = {}
    for c, v in zip(cen, val):
        if round(c[along], 6) in lines: prof.setdefault(round(c[across], 6), []).append(v)
    return [(t, sum(v) / len(v)) for t, v in sorted(prof.items())]


def interp(prof, t):
    for (t0, v0), (t1, v1) in zip(prof, prof[1:]):
        if t0 <= t <= t1: return v0 + (v1 - v0) * (t - t0) / (t1 - t0)
    raise ValueError(f"{t} outside the profile")


def lsq_plane(pts, val):   # least-squares fit val = a + b x + c y; returns (a, b, c)
    A = [[0.0] * 4 for _ in range(3)]
    for (x, y), v in zip(pts, val):
        row = (1.0, x, y)
        for i in range(3):
            for j in range(3): A[i][j] += row[i] * row[j]
            A[i][3] += row[i] * v
    for i in range(3):   # Gauss-Jordan with partial pivoting
        p = max(range(i, 3), key=lambda r: abs(A[r][i])); A[i], A[p] = A[p], A[i]
        for r in range(3):
            if r != i: f = A[r][i] / A[i][i]; A[r] = [a - f * b for a, b in zip(A[r], A[i])]
    return tuple(A[i][3] / A[i][i] for i in range(3))


def cavity(path, cen, phi, opt):
    U = load_u(path)
    # walls: u = 0 at y = 0 and u = 1 (lid) at y = 1; v = 0 at x = 0 and x = 1
    pu = [(0.0, 0.0)] + centreline(cen, [w[0] for w in U], 0) + [(1.0, 1.0)]
    pv = [(0.0, 0.0)] + centreline(cen, [w[1] for w in U], 1) + [(1.0, 0.0)]
    eu = max(abs(interp(pu, y) - g) for y, g in GHIA_U)
    ev = max(abs(interp(pv, x) - g) for x, g in GHIA_V)
    umin = min(v for _, v in pu); vmax = max(v for _, v in pv); vmin = min(v for _, v in pv)
    return max(eu, ev), (f"  u {eu:.3f} v {ev:.3f}; min u {umin:.3f} (Ghia -0.211), v {vmax:.3f} / {vmin:.3f} "
                         f"(0.175 / -0.245)")


def channel(path, cen, phi, opt):
    U = load_u(path)
    t = math.radians(opt.get("--angle", 0.0)); c, s = math.cos(t), math.sin(t)
    cen = [(x * c + y * s, -x * s + y * c) for x, y in cen]   # into the channel's frame
    U = [(u * c + v * s, -u * s + v * c) for u, v in U]
    sel = [k for k, (x, _) in enumerate(cen) if 1.5 <= x <= 2.5]
    eu = max(abs(U[k][0] - 6 * cen[k][1] * (1 - cen[k][1])) for k in sel)
    ev = max(abs(U[k][1]) for k in sel)
    dpdx = lsq_plane([cen[k] for k in sel], [phi[k] for k in sel])[1]
    return max(eu, ev, abs(dpdx + 12) / 12), f"  u {eu:.2e} v {ev:.2e} dp/dx {dpdx:.4f} (-12)"


def blasius(path, cen, phi, opt):
    U, polys = load_u(path), load_cells(path)
    U0, nu, errs, extra = opt.get("--u0", 0.1), opt.get("--nu", 0.001), [], ""
    if not (math.isfinite(U0) and U0 > 0 and math.isfinite(nu) and nu > 0):
        raise SystemExit("--u0 and --nu must be positive finite numbers")
    for x0 in (3.0, 6.0, 10.0):
        col = sorted((min(y for _, y in q), max(y for _, y in q), u[0]) for q, u in zip(polys, U)
                     if min(x for x, _ in q) <= x0 < max(x for x, _ in q))
        ue = col[-1][2]   # edge velocity: the top cell
        dstar = sum((y1 - y0) * (1 - u / ue) for y0, y1, u in col)
        rex = U0 * x0 / nu; exact = 1.7208 * x0 / math.sqrt(rex)
        cf = nu * col[0][2] / (0.5 * (col[0][0] + col[0][1])) / (0.5 * U0 ** 2)
        errs.append(abs(dstar - exact) / exact)
        extra += (f"\n    x = {x0:4.1f}: delta* {dstar:.4f} (Blasius {exact:.4f})  Cf {cf:.5f} "
                  f"(Blasius {0.664 / math.sqrt(rex):.5f})")
    return max(errs), extra


def same(path, cen, phi, opt):
    if "--ref" not in opt: raise SystemExit("same needs --ref other.vtk")
    cr, pr = load(opt["--ref"]); U, Ur = load_u(path), load_u(opt["--ref"])
    if len(cr) != len(cen): return math.inf, f"  {len(cen)} cells, the reference has {len(cr)}", False
    eu = max(max(abs(a[0] - b[0]), abs(a[1] - b[1])) for a, b in zip(U, Ur))
    m, mr = sum(phi) / len(phi), sum(pr) / len(pr)
    ep = max(abs((p - m) - (q - mr)) for p, q in zip(phi, pr))
    return max(eu, ep), f"  U {eu:.1e} p {ep:.1e}"


run({"cavity": cavity, "channel": channel, "blasius": blasius, "same": same}, __doc__)
