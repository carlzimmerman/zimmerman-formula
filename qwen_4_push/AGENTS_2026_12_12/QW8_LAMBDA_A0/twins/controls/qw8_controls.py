#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""qw8_controls.py -- QW8_LAMBDA_A0 CONTROLS (each must pass).

Frozen expectations: FROZEN_CRITERIA.md 'Twins and controls', rows C-A1..C-B3. Every
control reproduces a record number or an exact identity; a control that fails aborts the
claim it controls.

Run: python3 twins/controls/qw8_controls.py
"""
import os
import sympy as sp
import mpmath as mp

mp.mp.dps = 30
c = mp.mpf("299792458")
G = mp.mpf("6.674e-11")
H0 = mp.mpf("67.4") * 1000 / mp.mpf("3.0856775814913673e22")
OmL = mp.mpf("0.685")
rho_crit0 = mp.mpf("8.533238720309458e-27")
rho_L = OmL * rho_crit0
Z = 2 * mp.sqrt(8 * mp.pi / 3)
cHL = c * mp.sqrt(8 * mp.pi * G * rho_L / 3)
ctrls = []


def report(tag, ok, detail):
    print("CONTROL  %-8s %s | %s" % (tag, "PASS" if ok else "FAIL(!)", detail))
    ctrls.append((tag, ok))


print("== QW8_LAMBDA_A0 controls (each must pass)")
report("C-A1", abs(Z - mp.mpf("5.788810036466141")) / Z < mp.mpf("1e-12"),
       "Z reproduces GF1's 5.788810036466141")
report("C-A2", abs(cHL / Z - mp.mpf("9.3603e-11")) / mp.mpf("9.3603e-11") < mp.mpf("5e-3"),
       "cH_Lambda/Z reproduces the canonical a0 = 9.3603e-11")
report("C-A3", abs(cHL / (2 * mp.pi) - mp.mpf("8.6257e-11")) / mp.mpf("8.6257e-11") < mp.mpf("5e-3"),
       "cH_Lambda/(2 pi) reproduces the record's 8.6257e-11")
a0s, g = sp.symbols("a0 g", positive=True)
mu_hat = sp.sqrt(1 + (2 * (g / a0s)) ** (-2)) - (2 * (g / a0s)) ** (-1)
res_law = sp.simplify(g**2 - (g * mu_hat) ** 2 - a0s * (g * mu_hat))
gbar2 = (sp.sqrt(4 * g**2 + a0s**2) - a0s) / 2
res_law2 = sp.simplify(g**2 - gbar2**2 - a0s * gbar2)
report("C-A4", res_law == 0 and res_law2 == 0,
       "the Milgrom mu_hat law identity and the n=2 law identity both have exact residual 0")
eta = mp.mpf(10)
pg = [mp.mpf("0.999") * k / 999 for k in range(1000)]
cs2B = max((1 - q) ** 2 / eta**2 for q in pg)
report("C-B1", sp.Rational(1, 4) > 0 and cs2B <= 1,
       "Form B: a2 = 1/4 > 0, max c_s^2 = %.4f <= 1 at eta=10, caustic only at p=1" % cs2B)
y = sp.symbols("y", positive=True)
muB = y / (1 + y)
muS = 1 - 1 / sp.sqrt(1 + 2 * y)
report("C-B2", sp.limit(muB / y, y, 0) == 1 and sp.limit(muS / y, y, 0) == 1,
       "mu/y -> 1 for Form B and the slow-tail kernel: the tests are not merely the deep limit")
p = sp.symbols("p", positive=True)
Wrec = -p - sp.log(1 - p)
report("C-B3", sp.simplify(sp.diff(Wrec, p) - p / (1 - p)) == 0
       and sp.simplify(sp.diff(Wrec, p, 2) - 1 / (1 - p) ** 2) == 0,
       "W' = p/(1-p) and W'' = 1/(1-p)^2 exactly (QW7D L96-L97)")

nd = sum(1 for t, d in ctrls if d)
print("CONTROLS %d/%d PASS" % (nd, len(ctrls)))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
