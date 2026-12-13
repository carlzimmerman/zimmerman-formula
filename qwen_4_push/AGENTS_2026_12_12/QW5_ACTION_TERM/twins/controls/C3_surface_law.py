#!/usr/bin/env python3
"""CONTROL C3 -- the moving-surface law, independent polynomial witness.

dQ_encl/dtau = 4 pi x_s^2 N(x_s) (Xdot_s - V(x_s)) exactly, for a witness shape DIFFERENT
from the lane script's (N = A(tau)(2 + x^2/2), V fixed by continuity). Residual must be
exactly 0. Exit 0 iff it is.

Run from the repository root:
    python3 -B .../twins/controls/C3_surface_law.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import sys

import sympy as sp

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")


def main():
    x, tau = sp.symbols("x tau", positive=True)
    A = sp.Function("A")(tau)
    Xs = sp.Function("X_s")(tau)
    N = A * (2 + x ** 2 / 2)
    u = sp.Symbol("u", positive=True)
    Ntau_u = sp.diff(N, tau).subs(x, u)
    J = sp.integrate(u ** 2 * Ntau_u, (u, 0, x))       # x^2 N V = -int_0^x u^2 N_tau du
    V = sp.simplify(-J / (x ** 2 * N))
    Qencl = sp.simplify(sp.integrate(4 * sp.pi * x ** 2 * N, (x, 0, Xs)))
    lhs = sp.simplify(sp.diff(Qencl, tau))
    rhs = sp.simplify(4 * sp.pi * Xs ** 2 * N.subs(x, Xs) * (sp.diff(Xs, tau) - V.subs(x, Xs)))
    res = sp.simplify(lhs - rhs)
    print("witness N = A(tau)(2 + x^2/2), V by continuity")
    print("Q_encl   =", sp.sstr(Qencl))
    print("dQ/dt    =", sp.sstr(lhs))
    print("4 pi R^2 N (Rdot - V) =", sp.sstr(rhs))
    print("RESIDUAL =", res)
    ok = res == 0
    print()
    print("C3 %s" % ("PASS" if ok else "FAIL"))
    print(TERM)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
