#!/usr/bin/env python3
"""DRV1 addendum A3 regressions: independent checks of what DRV1/Newton.lean states.

 R1  N4: sympy Laplacian of (x^2 + y^2 + z^2 + eps^2)^(-1/2) = -3 eps^2 (r^2 + eps^2)^(-5/2)      (exact zero)
 R2  N5: mpmath integral over R^3 of 3 (1 + r^2)^(-5/2) = 4 pi                                     (|err| < 1e-12)
 R3  N9: for the radial C^2 bump rho = (1 - r^2)^3 (r < 1), the Newtonian potential from the shell formula
     u(r) = -G [ (1/r) int_0^r 4 pi s^2 rho ds + int_r^1 4 pi s rho ds ] satisfies u'' + 2 u'/r = 4 pi G rho at
     r = 0.2, 0.5, 0.8 (inside) and = 0 at r = 1.5, 3 (outside)                                    (rel. 1e-12)
 R4  N10 (decay): r u(r) -> -G M at large r                                                          (rel. 1e-12)
    python3 drv1_a3_regress.py   (writes drv1_a3_regress.out)
"""
import os, sys
import sympy as sp
import mpmath as mp

mp.mp.dps = 40
out = []; ok_all = True
def P(s=""):
    print(s, flush=True); out.append(s)
def check(tag, err, tol):
    global ok_all
    ok = err <= tol; ok_all &= ok
    P(f"{tag}: err {mp.nstr(err, 5)} {'PASS' if ok else 'FAIL'}")

x, y, z, e = sp.symbols('x y z epsilon', positive=True)
k = (x**2 + y**2 + z**2 + e**2) ** sp.Rational(-1, 2)
lap = sum(sp.diff(k, v, 2) for v in (x, y, z))
r1 = sp.simplify(lap + 3 * e**2 * (x**2 + y**2 + z**2 + e**2) ** sp.Rational(-5, 2))
check("R1 lap k_eps", mp.mpf(0) if r1 == 0 else mp.mpf(1), 0)

I = 4 * mp.pi * mp.quad(lambda r: r**2 * 3 * (1 + r**2) ** mp.mpf(-2.5), [0, 1, 10, mp.inf])
check("R2 mass 4 pi", abs(I - 4 * mp.pi), mp.mpf('1e-12'))

G = mp.mpf('0.7')
rho = lambda r: (1 - r**2) ** 3 if r < 1 else mp.mpf(0)
def u(r):
    inner = mp.quad(lambda s: 4 * mp.pi * s**2 * rho(s), [0, min(r, 1)])
    outer = mp.quad(lambda s: 4 * mp.pi * s * rho(s), [r, 1]) if r < 1 else mp.mpf(0)
    return -G * (inner / r + outer)
for r in [mp.mpf('0.2'), mp.mpf('0.5'), mp.mpf('0.8'), mp.mpf('1.5'), mp.mpf(3)]:
    d1 = mp.diff(u, r, 1); d2 = mp.diff(u, r, 2)
    lhs = d2 + 2 * d1 / r; rhs = 4 * mp.pi * G * rho(r)
    err = abs(lhs - rhs) / max(abs(rhs), mp.mpf(1))
    check(f"R3 Poisson at r = {mp.nstr(r, 3)}", err, mp.mpf('1e-12'))
M = mp.quad(lambda s: 4 * mp.pi * s**2 * rho(s), [0, 1])
for r in [mp.mpf(10), mp.mpf(1000)]:
    check(f"R4 r u(r) = -G M at r = {mp.nstr(r, 4)}", abs(r * u(r) + G * M) / (G * M), mp.mpf('1e-12'))

P(f"A3 REGRESS VERDICT: {'ALL PASS' if ok_all else 'FAIL'}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "drv1_a3_regress.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
