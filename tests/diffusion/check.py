"""Check a diffusion result.vtk against its exact solution (unit square, cell data phi).
Usage: python3 tests/diffusion/check.py <model> result.vtk [--tol T] [options]
  linear    phi = a + b x  (default a = 100, b = -100) [--a --b]    metric: max |phi - exact|
  poisson   div(grad phi) = -1, phi = 0 on all sides                 metric: |phi(0.5, 0.5) - 0.0736713|
            (phi at the centre: inverse-distance weighted value of the 6 cells closest to it)
Exit status 0 = pass, 1 = fail."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from checklib import run


def linear(path, cen, phi, opt):
    a0, b0 = opt.get("--a", 100.0), opt.get("--b", -100.0)
    return max(abs(p - (a0 + b0 * x)) for (x, _), p in zip(cen, phi)), ""


def poisson(path, cen, phi, opt):
    d = sorted(((x - .5) ** 2 + (y - .5) ** 2, p) for (x, y), p in zip(cen, phi))[:6]
    w = [1 / (r + 1e-30) for r, _ in d]
    return abs(sum(wi * p for wi, (_, p) in zip(w, d)) / sum(w) - 0.0736713), ""


run({"linear": linear, "poisson": poisson}, __doc__)
