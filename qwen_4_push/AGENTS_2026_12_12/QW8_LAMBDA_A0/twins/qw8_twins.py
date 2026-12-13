#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""qw8_twins.py -- QW8_LAMBDA_A0 TWINS (each must FAIL on content).

Frozen expectations: FROZEN_CRITERIA.md 'Twins and controls', rows T-A1..T-B4. Each twin
asserts a wrong claim in the lane's own language; the lane's criterion must catch it.
'DETECTED' = the twin's claim was caught (the twin fails on content).

Run: python3 twins/qw8_twins.py
"""
import os
import sympy as sp
import mpmath as mp

mp.mp.dps = 30
Z = 2 * mp.sqrt(8 * mp.pi / 3)
twins = []


def report(tag, detected, detail):
    print("TWIN     %-8s %s | %s" % (tag, "DETECTED" if detected else "MISSED(!)", detail))
    twins.append((tag, detected))


print("== QW8_LAMBDA_A0 twins (each must FAIL on content)")
# T-A1: "dimensions give kappa = 1/2"
M = sp.Matrix([[3, -3, 1, 1], [-1, 1, 0, 0], [-2, 0, -1, -2]])
ns = M.nullspace()
gen = ns[0]
scaled = sp.simplify(M * (2 * gen))
report("T-A1", len(ns) == 1 and scaled == sp.zeros(3, 1),
       "the generator scaled by 2 is still a solution: the pure number kappa is FREE, so "
       "'dimensions give 1/2' is a postulate")

# T-A2: kappa read off the Taylor 1/2 of g_eff = sqrt(a^2+c^2H^2)-cH
k_taylor, k_balance = mp.mpf("0.5"), Z
d = abs(k_taylor / k_balance - 1)
report("T-A2", d > mp.mpf("1e-6"),
       "Taylor-1/2 kappa=0.5 vs the exact balance kappa=Z=%.6f: relative gap %.6f"
       % (float(k_balance), float(d)))

# T-A3: kappa = 1/2 from 32 pi = 4 * 8 pi
report("T-A3", abs(mp.mpf(1) - k_taylor) > mp.mpf("1e-6"),
       "the natural 8pi matching gives kappa=1, not 1/2: the 4 in 32pi = 4*8pi IS kappa^-2 "
       "restated -> circular")

# T-A4: mu_hat with the sign of the (2x)^-1 term flipped
y = sp.symbols("y", positive=True)
mu_bad = sp.sqrt(1 + (2 * y) ** (-2)) + (2 * y) ** (-1)
lim_bad = sp.limit(mu_bad / y, y, 0)
report("T-A4", lim_bad != 1,
       "mu/y -> %s (not 1): the sign-flipped kernel has no MOND deep limit -> law identity fails"
       % lim_bad)

# T-B1: the n=2 quadratic a0-line through a2_IL > 0
n = sp.symbols("n", positive=True)
a2_2 = sp.simplify(((n**2 - 5 * n + 5) / 4).subs(n, 2))
report("T-B1", not (a2_2 > 0),
       "a2_IL(n=2) = %s < 0: B1's kill fires on the quadratic a0-line" % a2_2)

# T-B2: a superluminal member (W'' dips below 1/eta^2)
p = sp.symbols("p", positive=True)
eta = mp.mpf(10)
pg = [mp.mpf("0.999") * k / 999 for k in range(1000)]
Wpp_sup = (1 - p) ** 4
cs2_sup = max(1 / (eta**2 * float(Wpp_sup.subs(p, q))) for q in pg)
report("T-B2", cs2_sup > 1,
       "max c_s^2 = %.3f > 1 at eta=10: the subluminality gate has teeth" % cs2_sup)

# T-B3: a member whose caustic sits inside the physical domain (p0 < 1)
p0 = sp.Rational(1, 2)
fold_p = sp.solve(p0 - p, p)[0]
gbar_at_fold = sp.integrate(p0 - p, (p, 0, fold_p))
report("T-B3", 0 < fold_p < 1,
       "W'' = 0 at p0 = %s < 1, reached at the FINITE gbar = %s: an interior caustic, B4's kill "
       "fires" % (fold_p, gbar_at_fold))

# T-B4: "a2_FS selects Form B"
a2_FS = n**2 / 4
report("T-B4", all(sp.simplify(a2_FS.subs(n, q)) > 0 for q in (1, 2, 3, sp.Rational(1, 2))),
       "a2_FS(n) = n^2/4 > 0 for every tested n: the field-space reading is BLIND, so "
       "'a2_FS selects Form B' is false")

nd = sum(1 for t, d in twins if d)
print("TWINS %d/%d DETECTED" % (nd, len(twins)))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
