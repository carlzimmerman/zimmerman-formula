#!/usr/bin/env python3
"""XR item 3 -- Lagrangian term -2 J(Y), J(Y) = Lambda - 2 a^2 F(sqrt(Y)/a),
F(u) = Int_0^u [1 - mu(s)] s ds.

(a) Show 1 + dJ/dY = mu(sqrt(Y)/a):
    dJ/dY = -2 a^2 F'(u) du/dY,  u = sqrt(Y)/a,  du/dY = 1/(2 a sqrt Y) = 1/(2 a^2 u),
    F'(u) = [1 - mu(u)] u  =>  dJ/dY = -(1 - mu(u))  =>  1 + dJ/dY = mu(u).   (sympy + finite differences)
(b) C = F(inf) = Int_0^inf [1 - mu(s)] s ds   (claim 12.988), and 1 - C/(16 pi) (claim 0.742).
    Computed three ways:
      Q1  scipy quad in x with mu(x) from the vectorised Newton root;
      Q2  substitution x = t^2/(1-e^-t): C = Int_0^inf e^-t x(t) x'(t) dt  (mpmath quad, 30 digits);
      Q3  integration by parts in mu: C = Int_0^1 x(mu)^2/2 dmu  with x(mu) = ln(1-mu)^2/mu (mpmath).
"""
import json
import warnings
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import quad
from xr_kernel import mu_of_x

CLAIM_C, CLAIM_R = 12.988, 0.742
# the piecewise check (C1b) reaches round-off on the far tail; its value is compared below
warnings.filterwarnings("ignore", message="The occurrence of roundoff error")


def main():
    checks = {}
    # (a) symbolic, with an abstract mu
    Y, a, Lam, s, u = sp.symbols("Y a Lambda s u", positive=True)
    mu = sp.Function("mu")
    F = sp.Integral((1 - mu(s)) * s, (s, 0, u))
    J = Lam - 2 * a**2 * F.subs(u, sp.sqrt(Y) / a)
    dJ = sp.diff(J, Y)
    expr = sp.simplify(1 + dJ.doit())
    print("sympy: 1 + dJ/dY =", expr)
    checks["A1_symbolic"] = sp.simplify(expr - mu(sp.sqrt(Y) / a)) == 0

    # (a) numeric finite difference with the real mu
    Fnum = lambda uu: quad(lambda ss: float(1 - mu_of_x(np.array([ss]))[0]) * ss, 0, uu,
                           epsabs=1e-14, epsrel=1e-13, limit=400)[0]
    aa = 1.3
    worst = 0.0
    for Yv in [0.01, 0.5, 2.0, 9.0, 40.0]:
        Jf = lambda yy: 0.0 - 2 * aa**2 * Fnum(np.sqrt(yy) / aa)
        h = 1e-5 * Yv
        dJdY = (Jf(Yv + h) - Jf(Yv - h)) / (2 * h)
        lhs = 1 + dJdY
        rhs = float(mu_of_x(np.array([np.sqrt(Yv) / aa]))[0])
        worst = max(worst, abs(lhs - rhs))
        print(f"Y={Yv:<6g} 1+dJ/dY (FD) = {lhs:.10f}   mu(sqrt(Y)/a) = {rhs:.10f}")
    checks["A2_numeric_fd"] = worst < 1e-7

    # (b) C three ways
    C1 = quad(lambda ss: float(1 - mu_of_x(np.array([ss]))[0]) * ss, 0, np.inf,
              epsabs=1e-12, epsrel=1e-12, limit=1000)[0]
    # piecewise for safety
    edges = [0, 1, 10, 100, 1e3, 1e4, 1e5]
    C1b = sum(quad(lambda ss: float(1 - mu_of_x(np.array([ss]))[0]) * ss, lo, hi,
                   epsabs=1e-13, epsrel=1e-13, limit=1000)[0] for lo, hi in zip(edges[:-1], edges[1:]))
    mp.mp.dps = 30
    xt = lambda tt: tt**2 / (-mp.expm1(-tt))
    dxt = lambda tt: mp.diff(xt, tt)
    C2 = mp.quad(lambda tt: mp.exp(-tt) * xt(tt) * dxt(tt), [0, 1, 5, 20, 80, mp.inf])
    xm = lambda mm: mp.log(1 - mm)**2 / mm
    C3 = mp.quad(lambda mm: xm(mm)**2 / 2, [0, 0.5, 0.9, 0.99, 0.9999, 1])
    print(f"C: quad-in-x = {C1:.10f} (piecewise to 1e5: {C1b:.10f});  t-substitution = {mp.nstr(C2, 15)};"
          f"  by parts in mu = {mp.nstr(C3, 15)}")
    Cv = float(C2)
    R = 1 - Cv / (16 * np.pi)
    print(f"C = {Cv:.6f}  (claim {CLAIM_C});  1 - C/(16 pi) = {R:.6f}  (claim {CLAIM_R})")
    checks["B1_three_ways_agree"] = abs(C1 - Cv) < 1e-7 and abs(float(C3) - Cv) < 1e-12
    checks["B2_C_claim"] = abs(Cv - CLAIM_C) < 5e-4
    checks["B3_ratio_claim"] = abs(R - CLAIM_R) < 5e-4
    for k, v in checks.items():
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    with open(__file__.replace(".py", ".json"), "w") as f:
        json.dump({"C": Cv, "C_quad_x": C1, "C_by_parts": float(C3), "one_minus_C_over_16pi": R,
                   "checks": {k: bool(v) for k, v in checks.items()}}, f, indent=1)
    print("ALL PASS" if all(checks.values()) else "SOME FAIL")


if __name__ == "__main__":
    main()
