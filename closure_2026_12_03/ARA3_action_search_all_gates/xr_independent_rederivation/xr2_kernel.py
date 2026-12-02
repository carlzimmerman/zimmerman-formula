#!/usr/bin/env python3
"""XR item 2 -- the kernel nu(y) = 1/(1 - exp(-sqrt y)), its AQUAL mu, and the closed form
x(mu) = [ln(1 - mu)]^2 / mu.

Derivation (by hand, checked by sympy below):
  AQUAL/QUMOND correspondence: g = nu(g_N/a0) g_N and mu(g/a0) g = g_N, i.e. with
  x = g/a0, y = g_N/a0:  x = nu(y) y  and  x mu(x) = y  =>  mu = y/x = 1/nu(y).
  mu = 1 - exp(-sqrt y)  =>  sqrt y = -ln(1 - mu)  =>  y = ln(1-mu)^2  =>  x = y/mu = ln(1-mu)^2/mu.
Numerical checks on a log grid of x from 1e-8 to 1e8, with an independent bracketing root
finder (mpmath findroot on the closed form) against the vectorised Newton of xr_kernel.
"""
import json
import numpy as np
import sympy as sp
import mpmath as mp
from xr_kernel import mu_of_x, nu_of_y, t_of_x, dlnmu_dlnx


def main():
    checks = {}
    # --- symbolic ---
    t, m = sp.symbols("t mu", positive=True)
    nu = 1 / (1 - sp.exp(-sp.sqrt(t**2)))   # y = t^2
    y = t**2
    x = nu * y
    mu = sp.simplify(1 / nu)
    closed = sp.log(1 - m)**2 / m
    resid = sp.simplify(closed.subs(m, mu) - x)
    print("sympy: mu(t) =", mu, "; x(t) =", sp.simplify(x), "; closed form - x =", resid)
    checks["S1_closed_form_symbolic"] = (resid == 0)
    resid2 = sp.simplify(x * mu - y)
    print("sympy: x mu - y =", resid2)
    checks["S2_x_mu_equals_y_symbolic"] = (resid2 == 0)
    # monotonicity: dx/dmu > 0 on (0,1): x'(mu) = [ -2 ln(1-mu)/(1-mu) * mu - ln(1-mu)^2 ] / mu^2
    dx = sp.diff(closed, m)
    mus = np.linspace(1e-6, 1 - 1e-12, 200001)
    dxn = sp.lambdify(m, dx, "numpy")(mus)
    checks["S3_x_of_mu_increasing"] = bool(np.all(dxn > 0))
    print("min dx/dmu on (0,1) grid:", float(dxn.min()))

    # --- numeric ---
    xs = np.logspace(-8, 8, 3201)
    mus_n = mu_of_x(xs)
    ys = xs * mus_n
    nus = nu_of_y(ys)
    e1 = np.max(np.abs(mus_n * nus - 1))
    from xr_kernel import one_minus_mu_of_x
    sel = xs <= 4e5   # beyond this 1 - mu = e^-sqrt(x) underflows double precision
    # ln(1-mu): log1p(-mu) for small mu, log(1-mu) with 1-mu = e^-t near mu = 1 (no cancellation either side)
    ms = mus_n[sel]
    ln1m = np.where(ms < 0.5, np.log1p(-np.minimum(ms, 0.5)), np.log(one_minus_mu_of_x(xs[sel])))
    xc = ln1m**2 / ms
    e2 = np.max(np.abs(xc / xs[sel] - 1))
    print(f"max |mu nu - 1| = {e1:.3e};  max |x(mu)/x - 1| (closed form, x <= 4e5) = {e2:.3e}")
    checks["N1_mu_equals_1_over_nu"] = e1 < 1e-12
    checks["N2_closed_form_numeric"] = e2 < 1e-10
    # independent root finding with mpmath on the closed form
    mp.mp.dps = 30
    worst = 0.0
    for xv in [1e-6, 1e-3, 0.1, 0.5, 1.0, 1.8995, 2.4786, 10.0, 1e3, 1e6]:
        # closed form in l = ln(1 - mu) < 0:  x = l^2 / (1 - e^l); bisection on a bracket
        f = lambda l: l**2 / (-mp.expm1(l)) - xv
        a_, b_ = -2 * mp.sqrt(xv) - 5, -mp.mpf("1e-40")
        for _ in range(400):
            c_ = (a_ + b_) / 2
            if f(c_) > 0:
                a_ = c_
            else:
                b_ = c_
        r = -mp.expm1((a_ + b_) / 2)
        mv = float(mu_of_x(np.array([xv]))[0])
        worst = max(worst, abs(mv / float(r) - 1))
        print(f"x={xv:<10g} mu (Newton on t) = {mv:.15f}   mu (mpmath bisection on closed form) = {mp.nstr(r, 16)}")
    checks["N3_mu_vs_mpmath"] = worst < 1e-12
    # limits
    lo = mu_of_x(np.array([1e-8]))[0] / 1e-8
    hi = -np.log(one_minus_mu_of_x(np.array([1e4]))[0]) / np.sqrt(1e4)
    print(f"deep-MOND limit mu/x at x=1e-8: {lo:.10f} (->1);  -ln(1-mu)/sqrt(x) at x=1e4: {hi:.10f} (->1)")
    checks["N4_limits"] = abs(lo - 1) < 1e-6 and abs(hi - 1) < 1e-3
    # ellipticity: d(x mu)/dx = mu (1 + L) > 0, L in [0, 1]
    L = dlnmu_dlnx(xs)
    print(f"L = dln mu/dln x in [{L.min():.6f}, {L.max():.6f}]")
    checks["N5_L_in_0_1"] = bool(L.min() >= -1e-12 and L.max() <= 1 + 1e-9)
    # FD check of L
    h = 1e-6
    Lfd = (np.log(mu_of_x(xs * (1 + h))) - np.log(mu_of_x(xs * (1 - h)))) / (np.log1p(h) - np.log1p(-h))
    eL = np.max(np.abs(Lfd - L)[xs < 1e6])
    print(f"max |L - L_fd| = {eL:.2e}")
    checks["N6_L_fd"] = eL < 1e-6
    for k, v in checks.items():
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    with open(__file__.replace(".py", ".json"), "w") as f:
        json.dump({"checks": {k: bool(v) for k, v in checks.items()},
                   "max_mu_nu_minus_1": float(e1), "max_closed_form_rel": float(e2),
                   "max_mu_vs_mpmath_rel": float(worst)}, f, indent=1)
    print("ALL PASS" if all(checks.values()) else "SOME FAIL")


if __name__ == "__main__":
    main()
