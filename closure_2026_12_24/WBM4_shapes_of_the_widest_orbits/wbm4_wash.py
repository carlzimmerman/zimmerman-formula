#!/usr/bin/env python3
"""WBM4, part 4c: what do the Galaxy's tide and a pull that is not round do to a set of orbits with alpha = 1.3 to begin with? 1.5 solar masses, sizes 8, 15, 30 kAU.
Logarithmic leapfrog (exact ellipses without the extra pull), 24 steps an orbit. Tide: 4 pi G rho z, rho = 0.1 solar masses per cubic parsec.
Not round: potential -(GM/r) [1 + w (A + B cos^2 theta)] with theta from a fixed outside field g_e; nu(y) = 1 / (1 - exp(-sqrt y)), A = nu (1 + L/2) - 1, B = -nu L / 2, L = d ln nu / d ln y at y_e, w = y_e / (y_e + y(r)).
Read: mean cos 2 psi over random views in the last fifth of the time, turned into alpha by Newton's ellipses without noise.
  python3 -B wbm4_wash.py [control]   -> wbm4_wash.json      Information only; kappa = 1/2 FITTED."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
np.seterr(all="ignore")                                                  # orbits that hit the centre are left out and counted
from wbm4_engine import kepler_pool, wbp, H
HERE = os.path.dirname(os.path.abspath(__file__)); GM = 4 * np.pi ** 2 * 1.5; AUPC = 206264.806     # au, yr
RHO = 4 * np.pi ** 2 * 4 * np.pi * .1 / AUPC ** 3                                             # 1 / yr^2


def start(a, al, n, rng):
    e = rng.random(n) ** (1 / (1 + al)); m = rng.uniform(0, 2 * np.pi, n); E = m + e * np.sin(m)
    for _ in range(80):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E) + 1e-12)
    q = rng.standard_normal((n, 3)); q /= np.linalg.norm(q, axis=1)[:, None]; p = np.cross(q, rng.standard_normal((n, 3))); p /= np.linalg.norm(p, axis=1)[:, None]; b = np.sqrt(1 - e * e); w = np.sqrt(GM / a ** 3); d = 1 - e * np.cos(E)
    return a * ((np.cos(E) - e)[:, None] * q + (b * np.sin(E))[:, None] * p), a * w * ((-np.sin(E) / d)[:, None] * q + (b * np.cos(E) / d)[:, None] * p)


def extra(x, kind, AB):
    if kind == "tide":
        o = np.zeros_like(x); o[:, 2] = -RHO * x[:, 2]; return o
    r2 = (x * x).sum(1); r = np.sqrt(r2); A, B, S2 = AB; z = x[:, 2]; k = GM / r ** 3; w = r2 / (r2 + S2); dw = 2 * r * S2 / (r2 + S2) ** 2
    o = (-w * k * (A + 3 * B * z * z / r2) + GM / r2 * (A + B * z * z / r2) * dw)[:, None] * x; o[:, 2] += w * 2 * B * GM * z / r ** 3; return o


def run(a, al, kind, years, n=12000, seed=1, AB=None, steps=24):
    rng = np.random.default_rng(seed); x, v = start(a, al, n, rng); t = np.zeros(n); h = 2 * np.pi * np.sqrt(GM * a) / steps; Q, E2 = [], []; k = 0; first = None       # d tau: dt = h / (GM/r)
    b = GM / np.linalg.norm(x, axis=1) - .5 * (v * v).sum(1); N = int(years / (2 * np.pi * np.sqrt(a ** 3 / GM)) * steps * 1.05)
    dt = h / (.5 * (v * v).sum(1) + b) / 2; x = x + dt[:, None] * v; t += dt; every = max(N // 400, 1)
    for k in range(N):
        r = np.linalg.norm(x, axis=1); d = h * r / GM; f = extra(x, kind, AB) if kind else 0 * x; dv = d[:, None] * (-GM / r[:, None] ** 3 * x + f); vm = v + dv / 2; b = b - d * (vm * f).sum(1); v = v + dv; dt = h / (.5 * (v * v).sum(1) + b); x = x + dt[:, None] * v; t += dt
        if k % every == 0:
            y = x - dt[:, None] / 2 * v; w = np.linalg.norm(y, axis=1)        # weight by time: dt
            q = 0; W = dt
            for _ in range(4):
                u = rng.standard_normal((n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; p = y - (y * u).sum(1)[:, None] * u; s = v - (v * u).sum(1)[:, None] * u; q = q + (2 * (p * s).sum(1) ** 2 / ((p * p).sum(1) * (s * s).sum(1)) - 1) / 4
            L = np.cross(y, v); e2 = np.clip(1 - (L * L).sum(1) / GM / np.abs(1 / np.maximum(2 / w - (v * v).sum(1) / GM, 1e-9)), 0, 1); ok = np.isfinite(q) & np.isfinite(W) & np.isfinite(e2) & (W > 0); q, W, e2 = q[ok], W[ok], e2[ok]; g = np.flatnonzero(ok) % 20; Q.append([(q * W)[g == j].sum() / W[g == j].sum() for j in range(20)]); lost = n - len(q); E2.append(float(np.mean(e2)))
    m = len(Q) // 5; Q = np.array(Q); a_, b_ = Q[-m:].mean(0), Q[:max(m // 10, 4)].mean(0); return float(a_.mean()), float(b_.mean()), float(np.mean(E2[-m:])), float((a_ - b_).std(ddof=1) / 20 ** .5), int(lost)


def main():
    al = np.arange(0, 3.01, .25); qa = []
    for x in al:                                                         # mean cos 2 psi of ellipses at all moments, any size (no selection by projected separation)
        rng = np.random.default_rng(3); p, s = start(1.0, x, 400000, rng); qa.append(float((2 * (p[:, 0] * s[:, 0] + p[:, 1] * s[:, 1]) ** 2 / ((p[:, 0] ** 2 + p[:, 1] ** 2) * (s[:, 0] ** 2 + s[:, 1] ** 2)) - 1).mean()))
    A = lambda q: round(float(np.interp(q, qa, al)), 2); J = {}; print("no extra pull:", {a: (lambda r: (A(r[1]), A(r[0])))(run(a, 1.3, None, 2e8)) for a in (8000.,)})
    for a in (8000., 15000., 30000.):
        r = run(a, 1.3, "tide", 5e9); J["tide %d" % a] = dict(start=A(r[1]), end=A(r[0]), e2=round(r[2], 3), change=round(A(r[0]) - A(r[1]), 2), err=round(r[3] * 11, 2), lost=r[4]); print("tide, 5 Gyr, a = %5d au: alpha read %.2f at first, %.2f at the end (error of the change %.2f; lost %d)" % (a, A(r[1]), A(r[0]), r[3] * 11, r[4]), flush=True)
        for f in ("canonical", "alt"):
            a0 = H.FOOT[f]; ye = wbp.y_extN(a0); nu = lambda y: 1 / (1 - np.exp(-np.sqrt(y))); L = (np.log(nu(ye * 1.01)) - np.log(nu(ye / 1.01))) / (2 * np.log(1.01)); y = 1.32712440018e20 * 1.5 / (a * 1.495978707e11) ** 2 / a0; AB = (nu(ye) * (1 + L / 2) - 1, -nu(ye) * L / 2, y * a * a / ye); r = run(a, 1.3, "field", 1e9, AB=AB); J["field %s %d" % (f, a)] = dict(start=A(r[1]), end=A(r[0]), A=round(AB[0], 3), B=round(AB[1], 3), err=round(r[3] * 11, 2), lost=r[4]); print("   not round, %-9s A %.3f B %.3f: %.2f at first, %.2f after 1 Gyr (error of the change %.2f; lost %d)" % (f, *AB[:2], A(r[1]), A(r[0]), r[3] * 11, r[4]), flush=True)
    json.dump(J, open(os.path.join(HERE, "wbm4_wash.json"), "w"), indent=1)


def control():
    """does the integrator alone change the shapes in 5 Gyr? also a third of the tide's time"""
    al = np.arange(0, 3.01, .25); qa = []
    for x in al:
        rng = np.random.default_rng(3); p, s = start(1.0, x, 400000, rng); qa.append(float((2 * (p[:, 0] * s[:, 0] + p[:, 1] * s[:, 1]) ** 2 / ((p[:, 0] ** 2 + p[:, 1] ** 2) * (s[:, 0] ** 2 + s[:, 1] ** 2)) - 1).mean()))
    for nm, kind, a, yr in (("no extra pull, 5 Gyr", None, 8000., 5e9), ("tide, 2 Gyr", "tide", 8000., 2e9)):
        r = run(a, 1.3, kind, yr); print("control: %s, a = %d au: %.2f at first, %.2f at the end (error of the change %.2f)" % (nm, a, np.interp(r[1], qa, al), np.interp(r[0], qa, al), r[3] * 11), flush=True)


if __name__ == "__main__":
    control() if len(sys.argv) > 1 else main()
