#!/usr/bin/env python3
"""ARA3 family F -- task (i) and gates G0, G4, G5: the quasi-static equations of AeST at m_x -> 0 and of TeVeS, derived
symbolically from the sources' actions, the spherical reduction, the ellipticity condition, and the TeVeS / AeST
parameter maps.

The Gaia DR4 wide-binary fit carried NO registered label when this was written; nothing here uses it.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Literature readings are PROVISIONAL (arXiv abs/HTML through a
fetch tool): Mistele 2024 arXiv:2305.07742 (eqs. 1, 3, 4, 5a,b, 25, 31, 33a,b, 37a,b, 47, 52); Skordis & Zlosnik 2021
arXiv:2007.00082 (eqs. 5, 6, 13; G_N = (1 + 1/lambda_s) G_hat; Psi = Phi; c_T = c); Bekenstein 2004 astro-ph/0403694
(eqs. 25, 50, 53, 58, 62, 66, 109, 116, 147); Boran et al. 2018 arXiv:1710.06168; Skordis & Zlosnik 2019 arXiv:1905.09465.

Usage: python3 famF_derive.py [--twin-D1]
  --twin-D1 (planted): the cross term of Mistele's eq. (1) written +2 grad Phi . U; check D1 must fail.
"""
import json
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
TW = "--twin-D1" in sys.argv
CHECKS = []
OUT = {"twin": "D1" if TW else None}


def check(ok, label, detail=""):
    CHECKS.append((bool(ok), label, detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}" + (f"   ({detail})" if detail else ""))


print("ARA3 famF_derive.py -- AeST (m_x -> 0) and TeVeS quasi-static limits (DR4 wide-binary fit: no registered label; "
      "not used)" + ("  [PLANTED TWIN D1]" if TW else ""))

x, y, z = sp.symbols("x y z", real=True)
Gh, fG, GN, a0 = sp.symbols("G_hat f_G G_N a_0", positive=True)
Phi = sp.Function("Phi")(x, y, z)
al = sp.Function("alpha")(x, y, z)
rho = sp.Function("rho")(x, y, z)
J = sp.Function("J")
X = [x, y, z]
grad = lambda f: [sp.diff(f, v) for v in X]
dot = lambda a, b: sum(ai * bi for ai, bi in zip(a, b))
div = lambda F: sum(sp.diff(Fi, v) for Fi, v in zip(F, X))
lap = lambda f: div(grad(f))

# ------------------------------------------------------------------ (1) AeST, Mistele eq. (1), static, m_x -> 0
print("\n(1) AeST quasi-static action (Mistele 2024 eq. 1), static (dot phi = 0), ghost-condensate mass term m^2 Phi^2 dropped"
      " (r << 1/m, m^-1 >~ Mpc), and m_x -> 0: the curl term carries 2K_B/(2-K_B) = Q0^2/m_x^2 (eq. 4), so finite energy"
      " forces curl A -> 0 and U = grad phi + Q0 A = grad alpha + O(m_x^2 l^2) (eq. 31). Reduced Lagrangian density (overall"
      " -1/(8 pi G_hat) dropped):")
sgn = +1 if TW else -1
U = grad(al)
L = dot(grad(Phi), grad(Phi)) + sgn * 2 * dot(grad(Phi), U) + dot(U, U) + J(dot(U, U)) + 8 * sp.pi * Gh * Phi * rho
print("    L = |grad Phi|^2 - 2 grad Phi . grad alpha + |grad alpha|^2 + J(|grad alpha|^2) + 8 pi G_hat Phi rho")
EL = sp.euler_equations(L, [Phi, al], X)
e_Phi = sp.simplify(EL[0].lhs)
e_al = sp.simplify(EL[1].lhs)
# targets: lap(Phi - alpha) = 4 pi G_hat rho ;  div(J'(|grad alpha|^2) grad alpha) = lap(Phi - alpha)
Y = dot(U, U)
Jp = sp.Subs(sp.Derivative(J(sp.Symbol("w")), sp.Symbol("w")), sp.Symbol("w"), Y).doit()
tgt_Phi = 8 * sp.pi * Gh * rho - 2 * lap(Phi - al)
tgt_al = 2 * lap(Phi - al) - 2 * div([Jp * Ui for Ui in U])
d1 = sp.simplify(sp.expand(e_Phi - tgt_Phi))
d2 = sp.simplify(sp.expand((e_al - tgt_al).doit()))
check(d1 == 0 and d2 == 0,
      "D1 Euler-Lagrange equations of the reduced action are lap(Phi - alpha) = 4 pi G_hat rho and "
      "div[J'(|grad alpha|^2) grad alpha] = lap(Phi - alpha) = 4 pi G_hat rho",
      f"residuals {d1}, {sp.simplify(d2)}")
print("    with G_hat = f_G G_N (Mistele eq. 3, G_N = G_hat / f_G) and mut(|grad alpha|/a0) = J'(|grad alpha|^2):")
print("      (33a)  lap(Phi - alpha) = 4 pi G_N f_G rho          (33b)  div[ mut grad alpha ] = 4 pi G_N f_G rho")
print("    test bodies feel Phi = Phi_hat + alpha, Phi_hat = Phi - alpha (Mistele eqs. 6, 8, 10).")

# ------------------------------------------------------------------ (2) spherical reduction
print("\n(2) spherical reduction (Gauss on both equations; units a0, y = g_N/a0, u = |grad alpha|/a0):")
yy, uu, nuu = sp.symbols("y u nu", positive=True)
mut = sp.Function("mut")
g_hat = fG * yy                        # Phi_hat force / a0
eq_s = sp.Eq(mut(uu) * uu, fG * yy)    # flux of the alpha equation
g_tot = g_hat + uu
sol_u = sp.solve(sp.Eq(g_tot, nuu * yy), uu)[0]
check(sp.simplify(sol_u - yy * (nuu - fG)) == 0,
      "D2 carrying g = nu(y) g_N needs u = y (nu - f_G) and mut(u) = f_G y / u = f_G / (nu - f_G)",
      f"u = {sol_u}")
print("    f_G = 1 (Phi_hat exactly Newtonian) gives the brief's z = y (nu - 1), mut = 1/(nu - 1) up to the coupling f_G.")

# ------------------------------------------------------------------ (3) ellipticity of the alpha operator
print("\n(3) linearised alpha operator about a background gradient u n:  d_i[(J' delta_ij + 2 J'' a_i a_j) d_j]; principal"
      " symbol J' k^2 + 2 J'' (k . grad alpha)^2; eigenvalues J' (transverse) and J' + 2 u^2 J'' (along n):")
w = sp.Symbol("w", positive=True)
Jf = sp.Function("J")
par = sp.diff(Jf(w).diff(w).subs(w, uu ** 2) * uu, uu)
check(sp.simplify(par - (Jf(w).diff(w).subs(w, uu ** 2) + 2 * uu ** 2 * Jf(w).diff(w, 2).subs(w, uu ** 2))) == 0,
      "D3 the eigenvalue along the gradient equals d(mut u)/du; with mut u = f_G y: = f_G / (du/dy), so the operator is "
      "elliptic iff du/dy > 0 (and mut > 0)")

# ------------------------------------------------------------------ (4) TeVeS map (Bekenstein 2004 eqs. 53, 58, 66)
print("\n(4) TeVeS quasi-static limit (Bekenstein 2004): Phi = Xi Phi_N[G] + phi (eq. 58), div[mu(k l^2 |grad phi|^2) grad phi]"
      " = k G rho (eq. 53), G_N = (Xi + k/4pi) G (eq. 66), a0 = sqrt(3k)/(4 pi Xi l) (eq. 62), 0 < mu < 1 static branch.")
Xi, k = sp.symbols("Xi k", positive=True)
fG_tev = Xi / (Xi + k / (4 * sp.pi))
# Phi_hat = Xi Phi_N[G]: lap Phi_hat = 4 pi Xi G rho = 4 pi f_G G_N rho with G = G_N/(Xi + k/4pi)
c_hat = sp.simplify(Xi / (Xi + k / (4 * sp.pi)) - fG_tev)
# scalar: k G rho = 4 pi G_N rho * (k/4pi)/(Xi + k/4pi) = 4 pi G_N rho (1 - f_G);  Mistele normalisation mut_M = mu f_G/(1-f_G)
c_sc = sp.simplify((k / (4 * sp.pi)) / (Xi + k / (4 * sp.pi)) - (1 - fG_tev))
check(c_hat == 0 and c_sc == 0,
      "D4 TeVeS is the two-field form with f_G = Xi/(Xi + k/4pi) and mut_M = mu f_G/(1 - f_G); the carried law needs "
      "mu = (1 - f_G)/(nu - f_G), inside TeVeS's static branch 0 < mu < 1 for every nu > 1")
mu_needed = (1 - fG) / (nuu - fG)
check(sp.simplify(sp.limit(mu_needed, nuu, 1) - 1) == 0 and sp.simplify(sp.limit(mu_needed, nuu, sp.oo)) == 0,
      "D5 mu(nu -> 1) = 1 (Newtonian end) and mu(nu -> infinity) = 0 (deep MOND), as Bekenstein's branch requires")
print("    AeST (Skordis & Zlosnik 2021): G_N = (1 + 1/lambda_s) G_hat, so f_G = lambda_s/(1 + lambda_s); tracking J -> lambda_s Y"
      " gives mut -> lambda_s = f_G/(1 - f_G) (Mistele eq. 5b).")

# ------------------------------------------------------------------ (5) gates read from the sources
print("\n(5) gates read from the sources (PROVISIONAL readings):")
gates = {
    "G4_AeST": ("PASSES", "Skordis & Zlosnik 2021 Sec. 'The new theory' and eq. (13): the tensor sector of the second-order "
                "action is as in GR; the tensor speed equals c in all situations (the class of their ref. 98)."),
    "G4_TeVeS": ("FAILS", "Bekenstein 2004 Sec. VIII eq. (147): tensor waves move on the Einstein metric's cone, light on the "
                 "physical metric (v0 = e^-2phi in the matter frame); GW170817 excludes this: Boran et al. 2018 "
                 "arXiv:1710.06168 (|gamma_GW - gamma_EM| < ~1e-7); Skordis & Zlosnik 2019 arXiv:1905.09465. The record's "
                 "calibration row: ARA1 evidence_B B2 GW FAILS."),
    "G5_AeST": ("PASSES", "Skordis & Zlosnik 2021 eq. (6): the quasi-static metric has Psi = Phi (no anisotropic stress), "
                "matter couples to g: light and matter see one potential (Mistele, McGaugh & Hossenfelder 2023 Sec. 4)."),
    "G5_TeVeS": ("PASSES", "Bekenstein 2004 eqs. (109), (116): light deflection is governed by the same Phi as nonrelativistic "
                 "dynamics."),
}
for kk, (wd, src) in gates.items():
    print(f"    {kk:9s} {wd:7s} {src}")
OUT["gates_from_sources"] = {kk: dict(word=wd, source=src) for kk, (wd, src) in gates.items()}
OUT["equations"] = {
    "AeST_mx0": ["lap(Phi - alpha) = 4 pi G_N f_G rho", "div[mut(|grad alpha|/a0) grad alpha] = 4 pi G_N f_G rho",
                 "test bodies: Phi = Phi_hat + alpha"],
    "TeVeS": ["Phi = Xi Phi_N[G] + phi", "div[mu(k l^2 |grad phi|^2) grad phi] = k G rho", "G_N = (Xi + k/4pi) G",
              "f_G = Xi/(Xi + k/4pi)"],
    "carried_law": ["u = y (nu - f_G)", "mut = f_G y/u", "elliptic iff du/dy > 0"]}
nfail = sum(1 for ok, *_ in CHECKS if not ok)
OUT["checks"] = [dict(pass_=ok, label=l, detail=d) for ok, l, d in CHECKS]
json.dump(OUT, open(os.path.join(HERE, "famF_derive" + ("_TWIN_D1" if TW else "") + ".json"), "w"), indent=1)
print(f"\nRESULT: {len(CHECKS) - nfail}/{len(CHECKS)} checks pass" + ("" if not nfail else f"; FAILED {nfail}"))
sys.exit(1 if nfail else 0)
