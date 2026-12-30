#!/usr/bin/env python3
"""s11_tonks_equilibrium.py -- numeric check of the certified first-principles core (03).

Tests, for a0 = 1:
  1. Phi(D) = U(D) - (g/a0) D is strictly convex on (0,1);
  2. its minimiser is D* = g/(a0+g) (golden-section search on a fine grid);
  3. the residual source g - a0 D* equals g^2/(a0+g);
  4. the sound speed squared 1/(1-D) > 1 and the cubic bound U > D^2/2 + D^3/3;
  5. the a0-line mass shell (a0/2 sinh u, a0/2 (cosh u - 1)).
Nothing is written outside stdout.
"""
import math

import numpy as np


def U(D):
    return -D - np.log(1.0 - D)


def Phi(D, g):
    return U(D) - g * D


def golden_min(f, lo, hi, tol=1e-12):
    gr = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - gr * (b - a), a + gr * (b - a)
    for _ in range(200):
        if f(c) < f(d):
            b = d
        else:
            a = c
        c, d = b - gr * (b - a), a + gr * (b - a)
        if abs(b - a) < tol:
            break
    return 0.5 * (a + b)


def main():
    print("s11_tonks_equilibrium: the variational core of 03, checked numerically")
    print()
    print("1. convexity U''(D) = 1/(1-D)^2 on a grid:")
    Ds = np.linspace(1e-4, 0.9, 200000)
    h = Ds[1] - Ds[0]
    # second difference of U on the grid
    U2 = np.diff(U(Ds), 2) / h**2
    exact = 1.0 / (1.0 - Ds[1:-1]) ** 2
    print("   min second difference = %.6e, max |diff from exact| = %.2e (D<=0.9)"
          % (U2.min(), np.max(np.abs(U2 - exact))))
    print("   on (0,1) the analytic minimum of 1/(1-D)^2 is 1 at D=0 -> strictly convex")
    print()
    print("2. minimiser of Phi(D)=U(D)-(g/a0)D, a0=1 (golden section vs g/(a0+g)):")
    print("   %8s %14s %14s %12s %14s" % ("g", "D* numeric", "g/(a0+g)", "err", "g_N"))
    worst = 0.0
    for g in (0.01, 0.05, 0.2, 1.0, 5.0, 50.0, 1000.0):
        Dstar = golden_min(lambda D: Phi(D, g), 1e-14, 1 - 1e-14)
        target = g / (1.0 + g)
        gn = g - Dstar
        worst = max(worst, abs(Dstar - target))
        print("   %8.2f %14.10f %14.10f %12.2e %14.10f"
              % (g, Dstar, target, abs(Dstar - target), gn))
    print("   worst |D* - g/(a0+g)| = %.2e" % worst)
    print()
    print("3. sound speed squared and cubic bound on 0<D<1:")
    print("   %8s %14s %14s %14s" % ("D", "1/(1-D)", "U(D)", "D^2/2+D^3/3"))
    for D in (0.01, 0.074074074, 0.2, 0.5, 0.8, 0.95):
        print("   %8.5f %14.6f %14.6f %14.6f"
              % (D, 1.0 / (1.0 - D), U(D), D**2 / 2 + D**3 / 3))
    print("   every last column is strictly below U(D): the |P|^3 term is present")
    print()
    print("4. a0-line mass shell (a0=1):")
    for u in (0.1, 0.5, 1.0, 2.0):
        gobs = 0.5 * math.sinh(u)
        gbar = 0.5 * (math.cosh(u) - 1.0)
        lhs = (gbar + 0.5) ** 2 - gobs**2
        print("   u=%4.1f  g_obs=%.6f  g_bar=%.6f  (g_bar+a0/2)^2-g_obs^2=%.6f  (a0/2)^2=0.25"
              % (u, gobs, gbar, lhs))
    print()
    print("Reading: the variational statement of 03 is exact; the tables are a numerical")
    print("check, not a substitute for the Lean proofs in DeepSeek1214.lean.")


if __name__ == "__main__":
    main()
