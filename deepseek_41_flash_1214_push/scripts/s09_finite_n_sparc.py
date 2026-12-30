#!/usr/bin/env python3
"""s09_finite_n_sparc.py -- fit the finite-N two-channel kernel (Door D1/D5) to SPARC.

The many-channel (N -> infinity) limit of astra_63 day19/THERMAL.md is the calm-charge law
    g_bar = g_total^2 / (a0 + g_total).
At finite N the same readout gives a two-scale kernel s_N(g); we evaluate it by Monte Carlo
on a grid, invert it, and read the same 153 SPARC discs (CLO1 cut) as s01.

If SPARC prefers N=infinity, the finite-N door closes for the law; if some small N does
better (even slightly), the two 'footings' become a possible N=2 vs N=>64 question.

Nothing is written.  Run from anywhere.  Takes ~10-30 s.
"""
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
ACC = 3.0856776e13
A0 = {"canonical": 9.3603e-11 * ACC, "alt": 1.1312e-10 * ACC}
rng = np.random.default_rng(1214)


def kernel_mc(N, g, M=20000):
    """s(g) in units b=1; returns mean of (sqrt(PA^2+g^2 PZ^2)-PA)/mean(PZ)."""
    u = rng.normal(size=(M, 3 * N))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    A = np.sqrt(N) * u[:, :3]
    v = rng.normal(size=(M, 3 * N))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    Z = np.sqrt(N) * v[:, :3]
    PA = np.hypot(A[:, 1], A[:, 2])
    PZ = np.hypot(Z[:, 1], Z[:, 2])
    return float(np.mean(np.sqrt(PA * PA + g * g * PZ * PZ) - PA) / np.mean(PZ))


def simple_s(g):
    return g * g / (g + 1.0)


def load_sparc():
    tab = os.path.join(ROOT, "real_research", "data", "SPARC_Lelli2016c.mrt")
    dat = os.path.join(ROOT, "real_research", "data", "sparc_data")
    with open(tab) as fh:
        master = fh.read().splitlines()
    q = {}
    for l in master:
        t = l.split()
        if len(t) >= 18 and os.path.exists(os.path.join(dat, t[0] + "_rotmod.dat")):
            q[t[0]] = (float(t[5]), int(t[17]))
    blocks = []
    for k, (inc, qf) in q.items():
        if inc < 30 or qf > 2:
            continue
        d = np.loadtxt(os.path.join(dat, k + "_rotmod.dat"), comments="#", ndmin=2)
        R, V, e, g, s, b = d[:, :6].T
        a = (abs(g) * g + 0.5 * abs(s) * s + 0.7 * abs(b) * b) / R
        m = (V > 0) & (e / np.maximum(V, 1e-9) < 0.1) & (a > 0)
        blocks.append(np.c_[a[m], V[m], e[m], R[m]])
    return len(blocks), np.vstack(blocks)


def main():
    ngal, X = load_sparc()
    a, V, e, R = X.T
    print("s09_finite_n_sparc: finite-N kernel vs SPARC (%d galaxies, %d points)" % (ngal, len(X)))
    print()
    # grid in g_total/a0 from 1e-3 to 1e3 (log); s_N is monotone -> invert by interpolation
    ggrid = np.geomspace(1e-3, 1e3, 40)
    kernels = {"inf": simple_s(ggrid)}
    for N in (1, 2, 4, 8, 16):
        kernels["N=%d" % N] = np.array([kernel_mc(N, g, M=20000) for g in ggrid])
    print("   grid: g/a0 = %s ... %s ; kernel value near g=1 (interpolated):" % ("%.3g" % ggrid[0], "%.3g" % ggrid[-1]))
    for k, v in kernels.items():
        sv = np.maximum.accumulate(v)
        s1 = float(np.interp(1.0, ggrid, sv))
        print("   %6s : s(1) = %.5f  (simple = 0.50000)" % (k, s1))
    print()
    print("   %9s %9s %12s %10s %14s" % ("footing", "kernel", "mean dex", "rms dex", "chi2"))
    gobs = V * V / (R * 1.0)  # will divide by A0 below
    for foot in ("canonical", "alt"):
        gbar = a / A0[foot]  # in units a0
        go = gobs / A0[foot]
        for k, sv in kernels.items():
            sv = np.maximum.accumulate(sv)
            gtot = np.interp(gbar, sv, ggrid)
            r = np.log10(go / gtot)  # residual of predicted total pull
            Vp = np.sqrt(gtot * A0[foot] * R)
            chi2 = float(np.sum(((V - Vp) / e) ** 2))
            print("   %9s %9s %+12.4f %10.4f %14.1f" % (foot, k, r.mean(), r.std(), chi2))
    print()
    print("Reading: the mean dex is log10(g_obs / g_pred); like s01's residual. The MC noise on")
    print("each s_N is small (~0.01 at g=1); compare differences against that. With a0 fixed to")
    print("the record's values, a kernel that fits better has a mean closer to 0 and lower chi2.")
    print("If N=inf is the best, D1's finite-N door closes on the law and only the N-as-footing")
    print("curiosity remains. If a finite N beats inf, run a proper fit with a0 free.")


if __name__ == "__main__":
    main()
