#!/usr/bin/env python3
"""DRV1 addendum A7 regressions: independent numerical checks of what DRV1/BiPotential.lean states (1-D, n = 0).

 R1  B1: d/dt S[Phi + t eta, psi] at 0 (central difference of the quadrature) = integral eta (psi''/(4 pi G) - rho)
 R2  B2: d/dt S[Phi, psi + t eta] at 0 = integral eta (Phi'' - (Q'(psi'^2/a0^2) psi')')/(4 pi G), Q = Q_eps
 R3  B4: Q_eps'(z) = nu(sqrt z) for z >= eps (numerical derivative of the integral)
 R4  B5: g = nu(g_N/a0) g_N satisfies g^2/(a0 + g) = g_N
    python3 drv1_a7_regress.py   (writes drv1_a7_regress.out)
"""
import os, sys
import mpmath as mp

mp.mp.dps = 30
out = []; ok_all = True
def P(s=""):
    print(s, flush=True); out.append(s)
def check(tag, ok, detail):
    global ok_all
    ok_all &= ok
    P(f"{tag}: {detail} {'PASS' if ok else 'FAIL'}")

G, a0, eps = mp.mpf('0.7'), mp.mpf('0.45'), mp.mpf('0.05')
nu = lambda y: mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 + 1 / y)
Qd = lambda z: nu(mp.sqrt(max(z, eps)))
Qe = lambda z: mp.quad(Qd, [0, eps, z]) if z > eps else mp.quad(Qd, [0, z])
a, b = mp.mpf(0), mp.mpf(1)
rho = lambda x: 1 + x ** 2
Phi = lambda x: mp.sin(2 * x) + x
psi = lambda x: 3 * x + mp.cos(x)           # psi' = 3 - sin x >= 2: |psi'|^2/a0^2 >= eps on [0, 1]
eta = lambda x: (x * (1 - x)) ** 3          # vanishes to second order at both ends
d = lambda f: (lambda x: mp.diff(f, x))
def S(F, Y):
    L = lambda x: -(1 / (8 * mp.pi * G)) * (2 * d(F)(x) * d(Y)(x) - a0 ** 2 * Qe(d(Y)(x) ** 2 / a0 ** 2)) - rho(x) * F(x)
    return mp.quad(L, [a, b])
h = mp.mpf('1e-6')
lhs1 = (S(lambda x: Phi(x) + h * eta(x), psi) - S(lambda x: Phi(x) - h * eta(x), psi)) / (2 * h)
rhs1 = mp.quad(lambda x: eta(x) * (mp.diff(psi, x, 2) / (4 * mp.pi * G) - rho(x)), [a, b])
check("R1 B1 first variation in Phi", abs(lhs1 - rhs1) < mp.mpf('1e-8'), f"{mp.nstr(lhs1, 14)} vs {mp.nstr(rhs1, 14)}")
lhs2 = (S(Phi, lambda x: psi(x) + h * eta(x)) - S(Phi, lambda x: psi(x) - h * eta(x))) / (2 * h)
J = lambda x: d(Phi)(x) - Qd(d(psi)(x) ** 2 / a0 ** 2) * d(psi)(x)
rhs2 = mp.quad(lambda x: eta(x) * mp.diff(J, x) / (4 * mp.pi * G), [a, b])
check("R2 B2 first variation in psi", abs(lhs2 - rhs2) < mp.mpf('1e-8'), f"{mp.nstr(lhs2, 14)} vs {mp.nstr(rhs2, 14)}")
for z in [mp.mpf('0.3'), mp.mpf('7.5')]:
    dz = mp.diff(Qe, z)
    check(f"R3 Q_eps'({mp.nstr(z, 3)}) = nu(sqrt z)", abs(dz - nu(mp.sqrt(z))) < mp.mpf('1e-15'), mp.nstr(dz, 15))
for y in [mp.mpf('0.01'), mp.mpf('1'), mp.mpf('100')]:
    gN = y * a0; g = nu(y) * gN
    e = abs(g ** 2 / (a0 + g) - gN) / gN
    check(f"R4 law at g_N/a0 = {mp.nstr(y, 3)}", e < mp.mpf('1e-25'), f"rel {mp.nstr(e, 3)}")
P(f"A7 REGRESS VERDICT: {'ALL PASS' if ok_all else 'FAIL'}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "drv1_a7_regress.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
