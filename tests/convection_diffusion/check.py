"""Check a convection-diffusion result.vtk against its exact solution (unit square, flow along x, cell data phi).
Usage: python3 tests/convection_diffusion/check.py <model> result.vtk [--tol T] [options]
  convection          phi = 100 - 100 (e^(Pe x) - 1)/(e^Pe - 1)   [--pe, default 5]
  convection_gradient phi(0) = phi0, dphi/dx(1) = g, Pe = rho u / gamma (may be negative):
                      phi = phi0 + (g/Pe) e^(-Pe) (e^(Pe x) - 1)   [--phi0 --g --pe]
  convection_source   phi = 0 at x = 0 and x = 1, source s:
                      phi = -(s/(rho u)) (x - (e^(Pe x) - 1)/(e^Pe - 1))   [--pe, --su = s/(rho u)]
Metric: max |phi - exact|. convection and convection_gradient also require phi within the exact solution's
bounds, a monotone profile and no variation in y (first-order upwind: the error shrinks about 1/N);
--unstructured 1 keeps only the bounds check (triangle meshes). convection_source requires no variation in y.
Exit status 0 = pass, 1 = fail."""
import math, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from checklib import run


def columns(cen, phi):   # phi grouped by cell column (same x)
    cols = {}
    for (x, _), p in zip(cen, phi): cols.setdefault(round(x, 4), []).append(p)
    return cols


def convection_source(path, cen, phi, opt):
    pe, su = opt.get("--pe", 5.0), opt.get("--su", 1.0)
    exact = lambda x: -su * (x - (math.exp(pe * x) - 1) / (math.exp(pe) - 1))
    err = max(abs(p - exact(x)) for (x, _), p in zip(cen, phi))
    spread = max(max(v) - min(v) for v in columns(cen, phi).values())
    return err, f"  y-spread={spread:.1e}", spread <= 1e-6 * abs(su)


def monotone_case(exact, cen, phi, opt):
    err = max(abs(p - exact(x)) for (x, _), p in zip(cen, phi))
    lo, hi = sorted((exact(0.0), exact(1.0)))   # the exact solutions here are monotone in x
    span = hi - lo
    bounded = lo - 1e-6 * span <= min(phi) and max(phi) <= hi + 1e-6 * span
    if opt.get("--unstructured", 0):
        return err, f"  bounded={bounded}", bounded
    cols = columns(cen, phi)
    prof = [sum(cols[x]) / len(cols[x]) for x in sorted(cols)]
    spread = max(max(v) - min(v) for v in cols.values())
    rising = exact(1.0) > exact(0.0)
    mono = all((b >= a - 1e-6 * span) if rising else (b <= a + 1e-6 * span) for a, b in zip(prof, prof[1:]))
    return err, f"  monotone={mono} bounded={bounded} y-spread={spread:.1e}", mono and bounded and spread < 1e-6 * span


def convection(path, cen, phi, opt):
    pe = opt.get("--pe", 5.0)
    return monotone_case(lambda x: 100 - 100 * (math.exp(pe * x) - 1) / (math.exp(pe) - 1), cen, phi, opt)


def convection_gradient(path, cen, phi, opt):
    pe, phi0, g = opt.get("--pe", 5.0), opt.get("--phi0", 0.0), opt.get("--g", 1.0)
    return monotone_case(lambda x: phi0 + (g / pe) * math.exp(-pe) * (math.exp(pe * x) - 1), cen, phi, opt)


run({"convection": convection, "convection_gradient": convection_gradient, "convection_source": convection_source},
    __doc__)
