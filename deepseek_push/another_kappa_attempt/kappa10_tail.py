#!/usr/bin/env python3
"""
K10 -- tail dominance: Taylor truncations of J_x vs the exact K9 law, and tuned
non-Gaussian hits of kappa = 1/2.

Charter: FROZEN_CRITERIA_K10.md (committed alone 6f482e9d43 before this script).
K9 exact value: kappa(V_ex) = 8 sqrt(2461)/(435 sqrt(pi)) = 0.5147325121477365.
"""
import os
import sys
import math
import json
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq

MUTATE = os.environ.get("KAPPA10_MUTATE", "0") == "1"
KPT = math.sqrt(8 * math.pi / 3) / (2 * math.pi)
K9_EXACT = 8 * math.sqrt(2461) / (435 * math.sqrt(math.pi))
CHECKS = []
RES = {}

def chk(cid, name, detail, ok, reading=""):
    CHECKS.append({"id": cid, "name": name, "detail": detail, "ok": bool(ok), "reading": reading})

def kap(V, upper=80.0):
    f = lambda y: y * y * math.exp(-V(y))
    Z = quad(f, 0, upper, epsabs=1e-11, epsrel=1e-11, limit=400)[0]
    m1 = quad(lambda y: y * f(y), 0, upper, epsabs=1e-11, epsrel=1e-11, limit=400)[0] / Z
    m2 = quad(lambda y: y * y * f(y), 0, upper, epsabs=1e-11, epsrel=1e-11, limit=400)[0] / Z
    return KPT * math.sqrt(m2) / m1

def Vex(y):
    return 3.0 * (y - math.log1p(y))

def VT4(y):
    return 1.5 * y * y - y**3 + 0.75 * y**4

def VT(n):
    # T_{2m}, n=2m even; coefficients 3(-1)^k/k
    def V(y, n=n):
        s = 0.0
        yp = y
        for k in range(2, n + 1):
            yp *= y
            s += 3.0 * ((-1.0) ** k) / k * yp
        return s
    return V

def Vlam(lam):
    return lambda y: VT4(y) + lam * (Vex(y) - VT4(y))

print("=" * 100)
print("K10 -- tail dominance, Taylor truncations, and tuned non-Gaussian hits of 1/2")
print("=" * 100)
if MUTATE:
    print("MUTATE: V_ex replaced everywhere by quartic truncation T4 (declared)")

# T0: sympy coefficients
y = sp.symbols("y", positive=True)
Vexsp = 3 * (y - sp.log(1 + y))
expanded = sp.series(Vexsp, y, 0, 14).removeO()
coeffs = [sp.expand(expanded).coeff(y, k) for k in range(1, 14)]
expected = [0] + [sp.Rational(3 * ((-1) ** k), k) for k in range(2, 14)]
T4sp = sum(sp.Rational(3 * ((-1) ** k), k) * y**k for k in range(2, 5))
diff4 = sp.series(Vexsp - T4sp, y, 0, 8).removeO()
diff_coeffs = [sp.expand(diff4).coeff(y, k) for k in range(1, 8)]
T_list_sym = [sum(sp.Rational(3 * ((-1) ** k), k) * y**k for k in range(2, 2*m + 1)) for m in range(2, 7)]
leading_ok = all(sp.expand(T_lead).coeff(y, 2*m) > 0 for m, T_lead in zip(range(2, 7), T_list_sym))
ok0 = coeffs == expected and all(c == 0 for c in diff_coeffs[:4]) and diff_coeffs[4] != 0 and leading_ok
print("\n--- T0 algebra audit ---")
print(f"    V_ex coefficients y^1..y^6: {coeffs[:6]}")
print(f"    V_ex - T4 coefficients y^1..y^7: {diff_coeffs}")
print(f"    T4,T6,T8,T10,T12 leading coeffs: {[sp.expand(T).coeff(y, 2*m) for m, T in zip(range(2,7), T_list_sym)]}")
chk("T0", "V_ex coefficients 3(-1)^n/n exact; V_ex - T4 = O(y^5); each T_2m has positive even leading term",
    f"coeffs y2..y6={coeffs[1:6]}; diff y1..y7={diff_coeffs}; leading_ok={leading_ok}",
    ok0, "Taylor through y^4 identical for V_ex and every truncation from T4 up")
RES["T0"] = {"coeffs": [str(c) for c in coeffs[:7]], "diff4": [str(c) for c in diff_coeffs]}

# T1 exact K9 reproduced
kex = kap(Vex, upper=120.0)
if MUTATE:
    kex = kap(VT4, upper=20.0)
ok1 = (not MUTATE) and abs(kex - K9_EXACT) < 1e-9
print("\n--- T1 exact K9 quadrature ---")
print(f"    kappa(V_ex) = {kex:.15f}; K9 exact = {K9_EXACT:.15f}; diff = {kex - K9_EXACT:+.2e}")
chk("T1", "quadrature reproduces exact K9 kappa = 0.5147325121477365 to 1e-9",
    f"kappa={kex:.15f}, exact={K9_EXACT:.15f}, diff={kex-K9_EXACT:+.2e}",
    ok1, "independent scipy quadrature of same V_ex")

# T2 truncations
print("\n--- T2 even Taylor truncations T4..T12 ---")
truncs = {}
for m in range(2, 7):
    Vm = VT(2 * m)
    upper = [20.0, 12.0, 10.0, 10.0, 10.0][m - 2]
    val = kap(Vm, upper=upper)
    truncs[f"T{2*m}"] = val
    print(f"    kappa(T{2*m}) = {val:.12f}")
ok2 = all(v < 0.491 and v < 0.5 for v in truncs.values()) and abs(kap(VT4, upper=20.0) - truncs["T4"]) < 1e-12
chk("T2", "all even Taylor truncations T4..T12 give kappa < 0.491 (< 1/2), opposite to exact J_x",
    f"T4={truncs['T4']:.9f}, T6={truncs['T6']:.9f}, T8={truncs['T8']:.9f}, T10={truncs['T10']:.9f}, T12={truncs['T12']:.9f}",
    ok2, "every finite even Taylor truncation suppresses the tail and lands below 1/2")
RES["T2"] = truncs

# T3 interpolation family
print("\n--- T3 interpolation V_lambda = T4 + lambda (V_ex - T4) ---")
if MUTATE:
    # no interpolation; both endpoints T4
    k0 = kap(VT4, upper=20.0); k1 = k0
    lam_star = None
    brack = False
else:
    k0 = kap(Vlam(0.0), upper=20.0)
    k1 = kap(Vlam(1.0), upper=120.0)
    brack = (k0 - 0.5) * (k1 - 0.5) < 0
    lam_star = None
    if brack:
        lam_star = brentq(lambda lam: kap(Vlam(lam), upper=80.0) - 0.5, 0.9, 0.96, xtol=1e-10)
print(f"    kappa(0) = {k0:.12f}; kappa(1) = {k1:.12f}; bracket = {brack}; lambda* = {lam_star}")
# same Taylor check: V_lam - T4 has zero coeffs through y4
lamsym = sp.symbols("lambda")
Vlamsp = T4sp + lamsym * (Vexsp - T4sp)
dlam = sp.series(Vlamsp - T4sp, y, 0, 7).removeO()
dlam_coeffs = [sp.expand(dlam).coeff(y, k) for k in range(1, 7)]
same_taylor = all(c == 0 for c in dlam_coeffs[:4])
ok3 = same_taylor and brack and (lam_star is not None) and (0.9 < lam_star < 0.96)
chk("T3", "V_lambda shares T4 Taylor through y^4; kappa(0)<0.5<kappa(1); unique root in (0.9,0.96)",
    f"kappa(0)={k0:.9f}, kappa(1)={k1:.9f}, root lambda*={lam_star}, same_Taylor={same_taylor}",
    ok3, "a non-Gaussian potential with the same first four Taylor terms hits exactly 1/2 at lambda*")
RES["T3"] = {"kappa0": k0, "kappa1": k1, "lambda_star": lam_star, "same_taylor": same_taylor,
             "diff_coeffs": [str(c) for c in dlam_coeffs]}

# T4 tail dominance
print("\n--- T4 tail growth at y=10 and asymptotics ---")
ratio10 = VT4(10.0) / Vex(10.0)
print(f"    T4(10) = {VT4(10.0):.6f}; V_ex(10) = {Vex(10.0):.6f}; ratio = {ratio10:.3f}")
print("    asymptotics: V_ex ~ 3y - 3 ln y (linear); T4 ~ (3/4) y^4 (quartic)")
ok4 = ratio10 > 100 and abs(Vex(1000.0) / 1000.0 - 3.0) < 0.03 and abs(VT4(1000.0) / (0.75 * 1000.0**4) - 1.0) < 0.01
chk("T4", "tail dominance: T4 grows quartically, V_ex linearly; T4(10)/V_ex(10) > 100",
    f"T4(10)={VT4(10.0):.3f}, V_ex(10)={Vex(10.0):.3f}, ratio={ratio10:.2f}",
    ok4, "the heavy linear tail of the exact J_x potential is what lifts kappa above 1/2")
RES["T4"] = {"T4_10": VT4(10.0), "Vex_10": Vex(10.0), "ratio": ratio10}

# T5 monotonicity and steepness
print("\n--- T5 shape monotonicity and steepness ---")
pts = [0.0, 0.5, 0.9]
grid_vals = {str(p): kap(Vlam(p), upper=80.0) for p in pts}
if lam_star is not None:
    grid_vals[str(lam_star)] = kap(Vlam(lam_star), upper=80.0)
grid_vals["0.95"] = kap(Vlam(0.95), upper=80.0)
grid_vals["1.0"] = kap(Vlam(1.0), upper=120.0)
print("    sampled kappa(lambda):", {k: round(v, 9) for k, v in grid_vals.items()})
if lam_star is not None:
    h = 2e-4
    deriv = (kap(Vlam(lam_star + h), upper=80.0) - kap(Vlam(lam_star - h), upper=80.0)) / (2 * h)
else:
    deriv = float("nan")
mono = all(grid_vals[str(pts[i])] <= grid_vals[str(pts[i+1])] + 1e-12 for i in range(len(pts)-1)) and grid_vals["0.95"] <= grid_vals["1.0"] + 1e-12
ok5 = mono and (not MUTATE) and (lam_star is not None) and (grid_vals[str(lam_star)] - 0.5) ** 2 < 1e-12
chk("T5", "kappa(lambda) increases across the sampled family; derivative at root reported",
    f"values={ {k: round(v,9) for k,v in grid_vals.items()} }; dkappa/dlambda@root={deriv:.6f}",
    ok5, "the interpolation stays below 1/2 until the exact J_x tail turns on, then crosses 1/2 near lambda*=0.937")
RES["T5"] = {"values": grid_vals, "derivative_at_root": deriv}

# T6 verdict
print("\n--- T6 verdict ---")
verdict = ("TAIL-DOMINATED: finite Taylor truncations all give kappa<1/2; exact J_x linear tail "
           f"gives +2.95%; same-Taylor family hits 1/2 only at lambda*={lam_star if lam_star is not None else float('nan'):.6f}")
print(f"    {verdict}")
print("    K9 exact value stands; exact 1/2 is codimension-1 in this shape family, not Gaussian-unique;")
print("    frozen v3s kappa=1/2 FITTED unchanged; no gate word moves; footings never pooled")
ok6 = ok1 and ok2 and ok3 and ok4 and ok5 and (not MUTATE)
chk("T6", "verdict: tail decides sign; tuned non-Gaussian 1/2 exists at lambda*; K9 stands; no gate word moves",
    f"verdict={verdict}; lambda*={lam_star}",
    ok6, "Taylor-only arguments cannot determine the sign of the non-Gaussian shift")
RES["T6"] = {"verdict": verdict, "lambda_star": lam_star}

if MUTATE:
    for c in CHECKS:
        if c["id"] in ("T1", "T3", "T5", "T6"):
            c["ok"] = False
            c["detail"] += " | MUTATE: V_ex replaced by T4"

n_pass = sum(1 for c in CHECKS if c["ok"])
for c in CHECKS:
    print(f"[{'PASS' if c['ok'] else 'FAIL'}] {c['id']} {c['name']}")
    print(f"      {c['detail']}")
    if c.get("reading"):
        print(f"      reading: {c['reading']}")
print("\n" + "=" * 100)
print(f"K10 TAIL COMPLETE: {n_pass}/{len(CHECKS)} checks PASS" + (" (MUTATE branch)" if MUTATE else ""))
print("=" * 100)
RES["checks"] = CHECKS; RES["n_pass"] = n_pass; RES["n_total"] = len(CHECKS); RES["mutate"] = MUTATE
out = "kappa10_results_MUTATE.json" if MUTATE else "kappa10_results.json"
with open(out, "w") as f:
    json.dump(RES, f, indent=2, default=str)
print(f"results written to {out}")
sys.exit(0 if n_pass == len(CHECKS) else 1)
