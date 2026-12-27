#!/usr/bin/env python3
"""GRD1, numerical twin of the neighbour condition (altered statement M3) and of the other altered statements: the lattice minimiser itself, with the solver's own operators and Newton loop
(drv1_a10_var.py), on grids that are refined in different ways. Dimensionless: X = 2, Z = 1, a0 = 1, 8 pi G = 1, density and wall values smooth.
Families: even (all cells equal), stretched (growth 1 + q, q -> 0), and repeating patterns 1:3 and 1:1:3 (cells shrink, neighbours never become equal).
If the lattice goes to the law on a family, the least energy goes to one number for all of them and the potential's mean-square error goes to 0.
Wall values: "flat" (0) or "sloping". A layer one cell thick at the outer wall makes every family first order, so each row is carried to the limit with order 1.
"cell": the exact small problem behind it, far from axis and walls: a straight-line potential with gradient a0 (cos t, sin t) on a repeating pattern of cells; the lattice may add any ripple that repeats with
the pattern. If no ripple lowers the energy the pattern keeps the law's energy density; if one does, the lattice goes to another law.    python3 grd1_twin.py flat|sloping|cell"""
import math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import RectBivariateSpline
HERE = os.path.dirname(os.path.abspath(__file__)); D10 = os.path.join(HERE, "..", "..", "closure_2026_12_10")
sys.path[:0] = [os.path.join(D10, "HLZ1_helmholtz_curl_term"), os.path.join(D10, "DRV1_derivation_spine")]
import hlz1_core as C, drv1_a10_var as V  # noqa: E402
X, Z, A0, G8 = 2.0, 1.0, 1.0, 1 / (8 * math.pi)


def grid(Rf, zf):
    g = C.Grid.__new__(C.Grid)
    g.Rf, g.zf = np.asarray(Rf, float), np.asarray(zf, float)
    g.Rc, g.zc = (g.Rf[1:] + g.Rf[:-1]) / 2, (g.zf[1:] + g.zf[:-1]) / 2
    g.dR, g.dz = np.diff(g.Rf), np.diff(g.zf); g.nR, g.nz = len(g.Rc), len(g.zc)
    g.geom, g.bcR, g.bcz, g.bc0 = "cyl", "dir", "dir", "sym"
    g.ARf = 2 * math.pi * g.Rf[:, None] * g.dz[None, :]
    g.Azf = (math.pi * (g.Rf[1:] ** 2 - g.Rf[:-1] ** 2))[:, None] * np.ones(g.nz + 1)[None, :]
    g.V = (math.pi * (g.Rf[1:] ** 2 - g.Rf[:-1] ** 2))[:, None] * g.dz[None, :]
    g.N = g.nR * g.nz; g.idx = np.arange(g.N).reshape(g.nR, g.nz)
    return g


def faces(L, n, kind):
    if kind == "even": d = np.ones(n)
    elif kind == "stretched": d = np.concatenate([np.ones(n // 3), (1 + 2.4 / n) ** np.arange(1, n - n // 3 + 1)])
    else: p = [float(x) for x in kind.split(":")]; d = np.array([p[k % len(p)] for k in range(n)])
    f = np.concatenate([[0], np.cumsum(d)]); f = f / f[-1] * L; f[-1] = L
    return f


CASE = sys.argv[1] if len(sys.argv) > 1 else "flat"
rho = lambda R, z: 12 * np.exp(-(R / 0.7) ** 2 - (z / 0.3) ** 2)
bnd = (lambda R, z: 0.0 * R * z) if CASE == "flat" else (lambda R, z: 0.8 * R * R - 0.5 * z * z + 0.6 * z * R * R)
start = lambda R, z: bnd(R, z) - (1 - (R / X) ** 2) * (1 - (z / Z) ** 2)          # not 0: the solver's second derivative is 0 where the field is 0


def solve(n, kind, w=None):
    g = grid(faces(X, n, kind), faces(Z, n, kind)); M = g.cell_mass(rho)
    ph, it, ratio = V.solve_aqual_var(g, M, bnd, A0, start(g.Rc[:, None], g.zc[None, :]), G=G8)
    op = V.operators(g, g.bvals(bnd)); E = V.energy(op, ph.ravel(), M.ravel(), A0, G8) / (2 * math.pi)
    err = None if w is None else math.sqrt(float(np.sum(g.V * (ph - w(g.Rc, g.zc)) ** 2)) / (2 * math.pi))
    return g, ph, E, err, ratio


def main():
    e = {}
    for n in (48, 96, 192):
        g, ph, e[n] = solve(n, "even")[:3]
    q = (e[48] - e[96]) / (e[96] - e[192]); E = 2 * e[192] - e[96]; w = RectBivariateSpline(g.Rc, g.zc, ph, kx=3, ky=3)
    op = V.operators(g, g.bvals(bnd)); x = V.pieces(op, ph.ravel(), A0, G8)[2]
    print(f"walls {CASE}. Reference: even grids 48, 96, 192: least energy {e[48]:.8f} {e[96]:.8f} {e[192]:.8f}, extrapolated {E:.8f} (order {math.log2(q):.2f}); field / a0 up to {x.max():.2f}, median {np.median(x):.2f}")
    print("family      cells per side: relative error of the least energy | mean-square error of the potential")
    for kind in ("even", "stretched", "1:3", "1:1:3"):
        r = [solve(n, kind, w) for n in (12, 24, 48, 96)]
        a = [(x[2] - E) / abs(E) for x in r]
        print(f"{kind:10s}", " ".join(f"{x:+.2e}" for x in a), f"| goes to {2 * a[3] - a[2]:+.1e}", "|", " ".join(f"{x[3]:.2e}" for x in r), "| worst stop ratio", f"{max(x[4] for x in r):.2f}", flush=True)


def cell():
    from scipy.optimize import minimize
    print("lattice energy density / the law's, lowest over all ripples that repeat with the pattern; gradient a0 (cos t, sin t), t = 0, 30, 45, 60, 90 degrees; last: gradient 0.1 a0 and 10 a0 at 45 degrees")
    for kind in ("1", "1:3", "1:1:3", "1:1.05", "1:1.05:1.1025"):
        d = np.array([float(x) for x in kind.split(":")]); n = len(d); gap = (d + np.roll(d, -1)) / 2; wl = d / 2 / gap; two = gap + np.roll(gap, 1)
        slope = lambda p: (np.roll(p, -1, 0) - p) / gap[:, None]; mid = lambda p: (np.roll(p, -1, 0) - np.roll(p, 1, 0)) / two[:, None]
        face = lambda x: (1 - wl)[:, None] * x + wl[:, None] * np.roll(x, -1, 0)
        def dens(p, a, b):
            p = p.reshape(n, n); f = lambda s, t: V.fB(np.hypot(s, t))
            return float(np.sum(gap[:, None] * d[None, :] * f(a + slope(p), b + face(mid(p.T).T))) + np.sum(d[:, None] * gap[None, :] * f(a + face(mid(p).T).T, b + slope(p.T).T))) / (2 * d.sum() ** 2)
        out = []
        for t, s in ((0, 1), (30, 1), (45, 1), (60, 1), (90, 1), (45, .1), (45, 10)):
            a, b = s * math.cos(math.radians(t)), s * math.sin(math.radians(t)); true = float(V.fB(s))
            m = min(minimize(dens, x0, args=(a, b), method="BFGS", options=dict(gtol=1e-11, maxiter=2000)).fun for x0 in (np.zeros(n * n), 0.1 * s * np.random.default_rng(1).normal(size=n * n)))
            out.append(f"{m / true:.6f}")
        print(f"{kind:14s}", " ".join(out), flush=True)


if __name__ == "__main__":
    cell() if CASE == "cell" else main()
