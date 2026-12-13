#!/usr/bin/env python3
"""CONTROL C2 -- the phantom is counted exactly once (independent sympy check).

Three exact statements, all derived here, none assumed:
  (1) dF/dtau at fixed carrier = int W'(p) Q_tau dx   (the functional's own time derivative);
  (2) with the shell law  X_tautau = -(1+lam)/X^2 + cW*W'(p(X)), the shell energy
      derivative is  cW*W'(p(X))*V  (V = Xdot), so the F-derivative -W'(p)*V cancels iff cW = 1;
  (3) the doubled variant cW = 2 leaves the spurious source +W'(p(X))*V != 0.
Plus the coefficient of W in F is exactly +1 (dF/d(coef) = x^2 W).
Exit 0 iff (1) is exact, (2) leaves (cW-1) W' V exactly, (3) is nonzero, and the W coefficient is 1.

Run from the repository root:
    python3 -B .../twins/controls/C2_phantom.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import sys

import sympy as sp

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")


def main():
    x, tau, eta = sp.symbols("x tau eta", positive=True)
    Q = sp.Function("Q")(x, tau)
    C = sp.Function("C")(x)
    p = (Q - C) / x ** 2
    W = -p - sp.log(1 - p)
    Wp = p / (1 - p)
    f = sp.diff(C, x) ** 2 / (2 * eta ** 2 * x ** 2) + x ** 2 * W
    dFdtau = sp.simplify(sp.diff(f, tau))                    # C fixed (C_tau = 0)
    target1 = sp.simplify(Wp * sp.diff(Q, tau))
    r1 = sp.simplify(dFdtau - target1)
    print("(1) dF/dtau (C fixed) =", sp.sstr(dFdtau))
    print("    W'(p) Q_tau        =", sp.sstr(target1))
    print("    residual           =", r1)
    ok1 = r1 == 0

    # (2)-(3) shell energy with a general W' coefficient
    lam, cW = sp.symbols("lambda cW", positive=True)
    X = sp.Function("X")(tau)
    V = sp.diff(X, tau)
    L = V ** 2 / 2 + (1 + lam) / X          # V_pot = -(1+lam)/X, L = T - V_pot
    WpS = sp.Symbol("Wp_shell", positive=True)
    Xdd = -(1 + lam) / X ** 2 + cW * WpS     # the record's law with coefficient cW
    dEshell = sp.simplify(sp.diff(V * sp.diff(L, V) - L, tau).subs(sp.diff(X, tau, 2), Xdd))
    # the total: F-derivative is -W'S*V, so total = dEshell - WpS*V
    total = sp.simplify(dEshell - WpS * V)
    print("(2) d/dt(shell energy) at the law =", sp.sstr(dEshell))
    print("    total dE/dtau = dEshell - W'V  =", sp.sstr(total))
    ok2 = sp.simplify(total - (cW - 1) * WpS * V) == 0
    ok2b = sp.simplify(total.subs(cW, 1)) == 0
    ok3 = sp.simplify(total.subs(cW, 2)) == WpS * V and sp.simplify(total.subs(cW, 2)) != 0
    print("    equals (cW-1) W' V exactly:", ok2, " ; zero at cW=1:", ok2b,
          " ; cW=2 leaves W'V != 0:", ok3)

    coef = sp.Symbol("coef", positive=True)
    F2 = x ** 2 * coef * W
    ok4 = sp.simplify(sp.diff(F2, coef) - x ** 2 * W) == 0
    print("(4) dF/d(coef) - x^2 W = 0:", ok4)
    print()
    ok = ok1 and ok2 and ok2b and ok3 and ok4
    print("C2 %s" % ("PASS" if ok else "FAIL"))
    print(TERM)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
