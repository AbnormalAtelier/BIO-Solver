"""Shared part of the result checkers (tests/<group>/check.py): reading result.vtk, the command line, and the
PASS / FAIL line. Each group's check.py defines its models and calls run().

A model is a function (path, cen, phi, opt) -> (err, extra) or (err, extra, ok): cen are the cell centroids,
phi the first scalar field (phi, or p for flow), opt the --options as numbers (--ref as a path). It passes if
err <= --tol (default 1e-3) and ok (default True: a model sets it to False when a property such as monotonicity
fails, whatever the error). extra is printed after the error. Raise SystemExit("message") for bad usage."""
import sys


def centroid(v):   # area centroid of a polygon (the point where the FVM cell value lives)
    a = cx = cy = 0.0
    for (x0, y0), (x1, y1) in zip(v, v[1:] + v[:1]):
        w = x0 * y1 - x1 * y0
        a += w; cx += (x0 + x1) * w; cy += (y0 + y1) * w
    return cx / (3 * a), cy / (3 * a)


def load(path):   # cell centroids and the first scalar field (the first LOOKUP_TABLE block: phi or p)
    f = open(path).read().split("\n")
    i = next(k for k, l in enumerate(f) if l.startswith("POINTS")); n = int(f[i].split()[1])
    pts = [tuple(map(float, f[i + 1 + k].split()[:2])) for k in range(n)]
    i = next(k for k, l in enumerate(f) if l.startswith("CELLS")); nc = int(f[i].split()[1])
    cells = [list(map(int, f[i + 1 + k].split()))[1:] for k in range(nc)]
    i = next(k for k, l in enumerate(f) if l.startswith("LOOKUP_TABLE"))
    phi = [float(f[i + 1 + k]) for k in range(nc)]
    cen = [centroid([pts[j] for j in c]) for c in cells]
    return cen, phi


def load_cells(path):   # node coordinates of every cell (polygon)
    f = open(path).read().split("\n")
    i = next(k for k, l in enumerate(f) if l.startswith("POINTS")); n = int(f[i].split()[1])
    pts = [tuple(map(float, f[i + 1 + k].split()[:2])) for k in range(n)]
    i = next(k for k, l in enumerate(f) if l.startswith("CELLS")); nc = int(f[i].split()[1])
    return [[pts[j] for j in map(int, f[i + 1 + k].split()[1:])] for k in range(nc)]


def load_u(path):   # cell vectors (the first VECTORS block: U, or grad_phi) as (x, y)
    f = open(path).read().split("\n")
    i = next(k for k, l in enumerate(f) if l.startswith("CELLS")); nc = int(f[i].split()[1])
    i = next(k for k, l in enumerate(f) if l.startswith("VECTORS"))
    return [tuple(map(float, f[i + 1 + k].split()[:2])) for k in range(nc)]


def run(models, doc):
    """Command line: check.py <model> result.vtk [--tol T] [--option value ...]. Exit status 0 = pass, 1 = fail,
    2 = bad usage."""
    a = sys.argv[1:]
    if len(a) < 2:
        print(doc); sys.exit(2)
    model, path = a[0], a[1]
    if model not in models:
        print(f"unknown model {model}; this checker has: {', '.join(models)}"); sys.exit(2)
    opt = {a[i]: (a[i + 1] if a[i] == "--ref" else float(a[i + 1])) for i in range(2, len(a) - 1, 2)}
    tol = opt.get("--tol", 1e-3)
    cen, phi = load(path)
    try:
        r = models[model](path, cen, phi, opt)
    except SystemExit as e:
        if isinstance(e.code, str):
            print(e.code); sys.exit(2)
        raise
    err, extra, ok = (r + (True,))[:3]
    passed = ok and err <= tol
    print(f"{'PASS' if passed else 'FAIL'} {model}: error {err:.3e} (tol {tol:g}){extra}")
    sys.exit(0 if passed else 1)
