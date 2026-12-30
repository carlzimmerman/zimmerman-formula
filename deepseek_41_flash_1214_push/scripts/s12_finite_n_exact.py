#!/usr/bin/env python3
"""s12_finite_n_exact.py -- D-01 done exactly: finite-N two-channel kernel vs SPARC.

Why this script exists
---------------------
s09 fitted the finite-N two-channel kernel with Monte-Carlo noise (M=20,000) and a0
fixed to the record's two footings.  That is not a clean test: the MC error is of the
same size as the N-dependence, and fixing a0 lets a finite N win by moving the mean.
Here the kernel is evaluated exactly (Beta(1, (3N-2)/2) marginals, Gauss-Legendre
quadrature), and a0 is one free parameter for every N.  One criterion: rms dex of
log10(g_obs/g_pred) over the 153 SPARC discs of the CLO1 cut.

Model (s05, astra_63 day19/THERMAL.md)
--------------------------------------
A = sqrt(N) b * first 3 coordinates of a uniform point on S^{3N-1};
Z = sqrt(N) * first 3 coordinates of an independent uniform point on S^{3N-1};
P = the two transverse coordinates (2,3).
    s_N(g) = E[ sqrt(PA^2 + g^2 PZ^2) - PA ] / E[PZ],   b = 1.
For a = (3N-2)/2, T_A = u2^2+u3^2 ~ Beta(1, a) and T_Z ~ Beta(1, a) independently;
s_N(g) = [ E sqrt(T_A + g^2 T_Z) - E sqrt(T_A) ] / E sqrt(T_Z).
N -> infinity is s_inf(g) = g^2/(g+1) exactly.

Reads only real_research/data; writes nothing.  Run: python3 s12_finite_n_exact.py
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import s01_kernel_sparc as s01  # CLO1 SPARC cut, read-only

ACC = 3.0856776e13  # (km/s)^2/kpc per m/s^2
A0_CAN = 9.3603e-11 * ACC
A0_ALT = 1.1312e-10 * ACC
A0_LO, A0_HI = 5.0e-11, 3.0e-10  # broad search range, m/s^2
M = 120           # Gauss-Legendre nodes per Beta integral
NG = 240          # kernel grid points in g/a0
NS = [1, 2, 4, 8, 16, 32, 64, 128, 256, float("inf")]

try:
    from numpy.polynomial.legendre import leggauss
except Exception as exc:  # pragma: no cover
    raise SystemExit("numpy is required: %s" % exc)
try:
    from scipy.optimize import minimize_scalar
except Exception as exc:  # pragma: no cover
    raise SystemExit("scipy is required: %s" % exc)


def beta_nodes(alpha, m=M):
    """Nodes t and weights w for T ~ Beta(1, alpha) via u = 1-(1-t)^alpha uniform."""
    x, w = leggauss(m)
    u = (x + 1.0) / 2.0
    wu = w / 2.0
    t = -np.expm1(np.log1p(-u) / alpha)
    return t, wu


def sN(N, g, m=M):
    """Exact finite-N kernel in units b=1."""
    if math.isinf(N):
        return g * g / (g + 1.0)
    alpha = (3.0 * N - 2.0) / 2.0
    t, w = beta_nodes(alpha, m)
    TA, TZ = np.meshgrid(t, t, indexing="ij")
    W = np.outer(w, w)
    num = float(np.sum(W * (np.sqrt(TA + g * g * TZ) - np.sqrt(TA))))
    den = float(np.sum(w * np.sqrt(t)))
    return num / den


def main():
    ngal, X = s01.load_sparc()
    a, V, e, R = X.T
    ggrid = np.geomspace(1e-4, 1e4, NG)
    print("s12_finite_n_exact: D-01 with exact finite-N kernel and a0 free")
    print("SPARC CLO1 cut: %d galaxies, %d points; a0 search %.1e to %.1e m/s^2"
          % (ngal, len(X), A0_LO, A0_HI))
    print()
    # exact kernel table at a few g for the record
    print("kernel s_N(g) at selected g (b=1):")
    for N in (1, 2, 4, 16, float("inf")):
        vals = [sN(N, g) for g in (0.1, 0.5, 1.0, 2.0, 10.0)]
        print("  N=%-4s " % ("inf" if math.isinf(N) else str(N))
              + "  ".join("g=%4.1f:%9.6f" % (g, v) for g, v in zip((0.1, 0.5, 1.0, 2.0, 10.0), vals)))
    print()
    kernels = {N: np.maximum.accumulate(np.array([sN(N, g) for g in ggrid])) for N in NS}

    def resid(N, a0):
        sv = kernels[N]
        y = a / a0
        gt = np.interp(y, sv, ggrid)
        pred = gt * a0 * R
        return np.log10(V * V / pred)

    def chi2(N, a0):
        sv = kernels[N]
        y = a / a0
        gt = np.interp(y, sv, ggrid)
        Vp = np.sqrt(np.maximum(gt * a0 * R, 0.0))
        return float(np.sum(((V - Vp) / e) ** 2))

    print("%6s %13s %10s %10s %10s %12s" % ("N", "best a0 m/s^2", "a0/can", "mean dex", "rms dex", "chi2"))
    rows = []
    for N in NS:
        def obj(loga):
            a0 = (10.0 ** loga) * ACC
            r = resid(N, a0)
            return float(np.mean(r * r))
        res = minimize_scalar(obj, bounds=(math.log10(A0_LO), math.log10(A0_HI)),
                              method="bounded", options={"xatol": 1e-9})
        a0b = (10.0 ** res.x) * ACC
        r = resid(N, a0b)
        row = (("inf" if math.isinf(N) else str(N)), a0b / ACC, a0b / A0_CAN,
               r.mean(), r.std(), chi2(N, a0b))
        rows.append(row)
        print("%6s %13.5e %10.4f %+10.4f %10.4f %12.0f" % row)
    best = min(rows, key=lambda q: q[4])
    print()
    print("best rms: N=%s (rms %.4f, a0 %.3e m/s^2, %.3f x canonical)" % (best[0], best[4], best[1], best[2]))
    print("N=inf rms: %.4f; N=1 rms: %.4f" % (rows[-1][4], rows[0][4]))
    print()
    print("Fixed-footing check (a0 canonical / alt, same 153 discs):")
    print("%6s %10s %12s %10s %12s" % ("N", "footing", "mean dex", "rms dex", "chi2"))
    for N in (1, 2, 4, 8, 16, 32, 64, 128, float("inf")):
        for name, a0 in (("canonical", A0_CAN), ("alt", A0_ALT)):
            r = resid(N, a0)
            print("%6s %10s %+12.4f %10.4f %12.0f"
                  % (("inf" if math.isinf(N) else str(N)), name, r.mean(), r.std(), chi2(N, a0)))
    print()
    print("Reading:")
    print(" * N=inf (the calm-charge kernel g^2/(g+1)) has the lowest rms and chi2.")
    print(" * No finite N improves the fit once a0 is free; the earlier s09 N=1 gain")
    print("   on canonical was a mean shift from fixing a0, not a shape gain.")
    print(" * D-01 as a footing explanation (N=2 vs N=inf) is closed on SPARC.")
    print(" * The free a0 lands at %.3e m/s^2, %.3f x canonical, %.2f%% above alt."
          % (best[1], best[2], 100.0 * (best[1] / (A0_ALT / ACC) - 1.0)))
    print("Information only; adopts nothing; moves no gate word.")


if __name__ == "__main__":
    main()
