#!/usr/bin/env python3
"""s02_eps_audit.py -- the eps=0.003 regularisation: conventions and a 0.30% G shift.

Audit finding F-B (01_WHERE_WE_WENT_WRONG.md). Door D4 (02_OPEN_DOORS.md).

On record (THE_WHOLE_THEORY.md, NCC1 G11, CLO1):
    at rest  D = E/(1+E) + eps E,  D = g_c/a0,  E = g/a0,   eps = 0.003,
    hence    g_N/a0 = E^2/(1+E) - eps E = g^2/(a0+g) - eps g.
The last line is the law used by CLO1 (`law(y)` is its exact inverse).
This script:
  1. verifies that CLO1's inverse is exact;
  2. compares the balance law with the AQUAL-type regularisation
        g_N = (1-eps) g^2/(a0+g)
     used in some other lanes (e.g. MBF10, whose core says
     "Spherical simple-mu law with the eps regularisation: (1-eps) g^2/(1+g) = gN");
  3. shows the large-g limit: g_N -> (1-eps) g, i.e. the bare Newtonian
     coupling in the Poisson equation is renormalised:
        g_observed = g_N/(1-eps)   ->   G_eff = G/(1-eps) = 1.003009 G;
  4. records D0 = 0.08/1.08 = 2/27 exactly.

Nothing is written. Run from anywhere.
"""
import math

import numpy as np

EPS = 0.003
D0 = 0.08 / 1.08


def law_clo(y):
    """CLO1's law (closure_2026_12_28/CLO1.../clo1.py, law(y))."""
    return ((EPS + y) + np.sqrt((EPS + y) ** 2 + 4.0 * (1.0 - EPS) * y)) / (2.0 * (1.0 - EPS))


def law_balance(g):
    """g_N/a0 as a function of g/a0, from D = E/(1+E) + eps E."""
    return g * g / (1.0 + g) - EPS * g


def law_aqual_eps(g):
    """The other regularisation: mu(x) = (1-eps) x/(1+x)."""
    return (1.0 - EPS) * g * g / (1.0 + g)


def main():
    print("s02_eps_audit: eps = %.4g, D0 = %.8f (2/27 = %.8f)" % (EPS, D0, 2.0 / 27.0))
    print()
    y = np.geomspace(1e-4, 1e3, 801)
    inv = law_clo(y)
    # exact inverse of the balance law by bisection
    lo = np.zeros_like(y)
    hi = y + 10.0 + 10.0 * EPS
    for _ in range(200):
        m = 0.5 * (lo + hi)
        s = law_balance(m) < y
        lo = np.where(s, m, lo)
        hi = np.where(s, hi, m)
    inv_exact = 0.5 * (lo + hi)
    print("1. CLO1 law(y) vs exact inverse of the balance law:")
    print("   max |rel| = %.2e" % np.max(np.abs(inv / inv_exact - 1.0)))
    print()
    g = np.geomspace(0.01, 1e3, 600)
    A = law_balance(g)
    B = law_aqual_eps(g)
    ok = g >= 0.08  # at and above the weak edge of the push (E(D0)=0.08)
    rel = B[ok] / A[ok] - 1.0
    j = int(np.argmax(np.abs(rel)))
    print("2. balance law (g^2/(1+g)-eps g) vs (1-eps) g^2/(1+g), for g>=0.08 a0:")
    print("   max relative difference %.4f at g=%.4g a0" % (rel[j], g[ok][j]))
    for gg in (0.08, 0.1, 1.0, 10.0):
        print("   g=%6.2g a0 : A=%.6f  B=%.6f  B/A-1=%+.4f" % (gg, law_balance(gg), law_aqual_eps(gg), law_aqual_eps(gg) / law_balance(gg) - 1.0))
    print()
    print("3. large-g limit and G:")
    print("   g_N = g*(1-eps) - 1 + O(1/g)  =>  g = (g_N+1)/(1-eps)")
    print("   G_eff/G = 1/(1-eps) = %.6f  (shift +%.4f%%)" % (1.0 / (1.0 - EPS), 100.0 * EPS / (1.0 - EPS)))
    print("   G (CODATA) is known to ~1e-5 relative; the eps shift is ~3e2 times larger.")
    print("   If the Poisson G is the measured one, the parameter G_bare = G*(1-eps);")
    print("   a0 = kappa c sqrt(G_bare rho) then shifts by sqrt(1-eps)-1 = %.4f%%" % (100.0 * (math.sqrt(1.0 - EPS) - 1.0)))
    print("   and a fitted kappa quoted against measured G moves 1/2 -> %.5f." % (0.5 / math.sqrt(1.0 - EPS)))
    print()
    print("4. AQUAL mu(x)=x/(1+x)-eps is negative for x < eps/(1-eps) = %.4f;" % (EPS / (1.0 - EPS)))
    print("   the threshold stops the push at E(D0)=D0/(1-D0)=%.5f, so the record's halo branch" % (D0 / (1.0 - D0)))
    print("   never enters the negative region -- but any use of the law below it is unphysical.")


if __name__ == "__main__":
    main()
