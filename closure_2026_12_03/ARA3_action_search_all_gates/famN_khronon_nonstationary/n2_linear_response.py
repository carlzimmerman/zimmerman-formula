#!/usr/bin/env python3
"""ARA3 family N, step N2 -- linear response of the khronon charge (reduced model) and its frequencies.

The Gaia DR4 wide-binary fit carried no registered label when this was written; this script does not use it.
kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

Slow-motion system (n1_nr_limit.py; Flanagan 2023 arXiv:2302.14846 eqs. 18-25; Blanchet & Skordis 2024 arXiv:2404.06584
eqs. 17, 27, 30):
    lap Phi = 4 pi G (rho_b + rho_T),  4 pi G rho_T = div[K'(|grad Xi|^2) grad Xi],  Xi = Phi - d_t sigma + |grad sigma|^2/2,
    d_t rho_T + div(rho_T v_T) = 0,  v_T = -grad sigma,  K' = 1 - mu  (mu the AQUAL form of Arm A's nu).
Reduced model (WKB, local): background khronon at rest, uniform acceleration grad Xi_0 = A0 zhat, uniform charge rho0
(rho0 is held fixed, the Jeans swindle). Linear perturbations ~ exp(i k.x - i omega t).

Part L (sympy):
  L1  delta rho_T = chi_s(khat) * w_p^2 / (w_p^2 - omega^2) * delta rho_b,  chi_s = m/(1 - m),  w_p^2 = 4 pi G rho0 (1 - m)/m,
      m(khat) = khat.M.khat,  M = K' (I - zz) + (K' + 2 Y0 K'') zz
  L2  omega -> 0 equals the static linearised AQUAL response computed independently from ARA2's operator
      div[mu (I + L e e) grad dPhi] = 4 pi G d rho_b  (needs 1 - m_perp = mu, 1 - m_par = mu (1 + L) = d(x mu)/dx)
  L3  rho0 -> 0 at fixed omega != 0: delta rho_T -> 0 (a source moving through an uncharged khronon carries no phantom;
      the limits v -> 0 and rho0 -> 0 do not commute; cf. the record's X15 S0-5 and AS3 for v3s / v9)
  L4  free modes (delta rho_b = 0) exist only at omega^2 = w_p^2(khat): zero sound speed, a k-independent frequency set
      by the local charge (Flanagan's linearised eq. 31 with Phi eliminated gives the same)
Part W (numerics, Arm A's kernel, both footings):
  W1  on the static isolated AQUAL halo, deep-MOND limit: w_perp^2 -> G M / r^3, w_par^2 -> 2 G M / r^3
  W2  f(x) = (1 - mu) x peaks at x* (the longitudinal coefficient m_par = f'(x) changes sign): for |grad Xi| > x* a0 the
      static branch has w_par^2 < 0 (local WKB growth; Flanagan Sec. IV expects trouble near a0) -- reported, not gated
  W3  the linear external-field phantom of a point mass changes sign (negative in a belt across the field direction):
      the static branch has rho_T0 < 0 regions, where Flanagan's stability condition rho_T0 >= 0 (his eq. 48) fails --
      reported, not gated
  W4  m_perp, m_par, chi_s at the Galactic field 1.778e-10 m/s^2 on both footings (inputs of n3)
Twin T2 (--twin T2): drop the K'' term (M isotropic); L2 must fail.
Usage: python3 n2_linear_response.py [--twin T2]
"""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
TWIN = sys.argv[sys.argv.index("--twin") + 1] if "--twin" in sys.argv else None
CHECKS, FACTS = [], {}
T0 = time.time()
mp.mp.dps = 40


def check(label, ok, detail=""):
    CHECKS.append({"label": label, "pass": bool(ok), "detail": detail})
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}   {detail}", flush=True)


print("famN n2_linear_response.py -- the DR4 wide-binary fit carried no registered label; not used here."
      + (f"  TWIN {TWIN}" if TWIN else ""))

# ------------------------------------------------------------------ L: linear response, sympy
print("\nL  linear response about a uniform background (WKB)")
G, rho0, A0 = sp.symbols("G rho0 A0", positive=True)
kx, ky, kz, w = sp.symbols("k_x k_y k_z omega", real=True)
Kp, Kpp = sp.symbols("Kp Kpp", real=True)      # K'(Y0), K''(Y0) at Y0 = A0^2
dPhi, dsig, drT, drb = sp.symbols("dPhi dsigma drho_T drho_b")
I = sp.I
k = sp.Matrix([kx, ky, kz])
k2 = kx ** 2 + ky ** 2 + kz ** 2
zz = sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 0, 1]])
M = Kp * (sp.eye(3) - zz) + (Kp + (0 if TWIN == "T2" else 2 * A0 ** 2 * Kpp)) * zz
# perturbation of K'(|grad Xi|^2) grad Xi = M . grad dXi  (from d[K'(Y) A] = K' dA + 2 K'' A (A.dA))
dXi = dPhi - (-I * w) * dsig                      # d_t -> -i omega; the |grad sigma|^2 term is second order (v_T0 = 0)
kMk = (k.T * M * k)[0]
eqs = [
    sp.Eq(4 * sp.pi * G * drT, -kMk * dXi),                    # 4 pi G drho_T = div(M grad dXi)
    sp.Eq(-I * w * drT + rho0 * k2 * dsig, 0),                 # continuity: d_t drho_T + rho0 div(dv) = 0, dv = -grad dsigma
    sp.Eq(-k2 * dPhi, 4 * sp.pi * G * (drb + drT)),            # Poisson
]
sol = sp.solve(eqs, [dPhi, dsig, drT], dict=True)[0]
resp = sp.simplify(sol[drT] / drb)
m = sp.simplify(kMk / k2)
chi_s = m / (1 - m)
wp2 = 4 * sp.pi * G * rho0 * (1 - m) / m
target = chi_s * wp2 / (wp2 - w ** 2)
okL1 = sp.simplify(resp - target) == 0
check("L1 delta rho_T / delta rho_b = [m/(1-m)] w_p^2/(w_p^2 - omega^2), w_p^2 = 4 pi G rho0 (1-m)/m, m = khat.M.khat", okL1)

# L2: static AQUAL from ARA2's operator, independently. mu, L at the background field x0 = A0/a0.
mu0, L0 = sp.symbols("mu0 L0", positive=True)
S = mu0 * (sp.eye(3) + L0 * zz)
kSk = (k.T * S * k)[0]
static_aqual = sp.simplify(k2 / kSk - 1)          # drho_T = lap(dPhi)/(4 pi G) - drho_b, with -kSk dPhi = 4 pi G drho_b
# K' = 1 - mu, and 2 Y K'' + K' = 1 - d(x mu)/dx = 1 - mu (1 + L)  (exact identities of the AQUAL kernel; checked in W)
static_from_khronon = sp.simplify(sp.limit(resp, w, 0).subs({Kp: 1 - mu0, Kpp: (-(mu0 * L0)) / (2 * A0 ** 2)}))
okL2 = sp.simplify(static_from_khronon - static_aqual) == 0
check("L2 omega -> 0 reproduces the static linearised AQUAL response of ARA2's operator div[mu (I + L e e) grad]",
      okL2, "twin drops K''" if TWIN == "T2" else "")
lim_rho0 = sp.simplify(sp.limit(resp, rho0, 0))
check("L3 rho0 -> 0 at fixed omega != 0 gives delta rho_T = 0 (no phantom rides a moving source through an uncharged "
      "khronon)", lim_rho0 == 0, f"limit = {lim_rho0}")
# L4 free modes
det = sp.Matrix([[(-kMk), -kMk * I * w, -4 * sp.pi * G], [0, rho0 * k2, -I * w], [-k2, 0, -4 * sp.pi * G]]).det()
roots = sp.solve(sp.simplify(det), w)
okL4 = all(sp.simplify(r ** 2 - wp2) == 0 for r in roots if r != 0) and len([r for r in roots if r != 0]) == 2
check("L4 free modes only at omega^2 = w_p^2(khat): no k-dependence (zero sound speed); w_p = 0 when rho0 = 0", okL4,
      f"{len(roots)} roots")
# Flanagan eq. 31 form with Phi eliminated: omega^2 (k.h.k) = rho0 k^2, h = M_eff/(4 pi G) with khat.M_eff.khat = m/(1-m)
h_eff = m / (1 - m) / (4 * sp.pi * G)
check("L5 the same frequency from the quadratic action with Phi eliminated: omega^2 = rho0 / h, h = m/((1-m) 4 pi G) "
      "(the form of Flanagan's linearised khronon eq. 31)", sp.simplify(rho0 / h_eff - wp2) == 0)
print(f"  [info] part L took {time.time() - T0:.1f} s")

# ------------------------------------------------------------------ W: Arm A's kernel numbers
print("\nW  frequencies on the static branch, Arm A's kernel")


def t_of_x(x):
    """x = t^2/(1 - e^-t), mu = 1 - e^-t (AQUAL form of nu = 1/(1 - exp(-sqrt y))); bisection in t."""
    x = mp.mpf(x)
    lo, hi = (mp.sqrt(1 + 4 * x) - 1) / 2, min(x, mp.sqrt(x)) if x < 1 else mp.sqrt(x) + 1
    lo = max(lo, mp.mpf(0))
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid * mid / (-mp.expm1(-mid)) < x:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def kernel(x):
    """mu, L = dln mu/dln x, m_perp = 1 - mu, m_par = f'(x) for f = (1 - mu) x (all from t)."""
    t = t_of_x(x)
    E = mp.exp(-t)
    mu = 1 - E
    dxdt = (2 * t * (1 - E) - t * t * E) / (1 - E) ** 2
    dmudt = E
    L = (dmudt / dxdt) * x / mu
    f_t = t * t * E / (1 - E)                          # f = (1 - mu) x
    dfdt = (2 * t * E * (1 - E) - t * t * E * (1 - E) - t * t * E * E) / (1 - E) ** 2
    return {"mu": mu, "L": L, "m_perp": 1 - mu, "m_par": dfdt / dxdt, "f": f_t}


# identities used in L2: m_par = 1 - mu (1 + L)
worst = max(abs(kernel(x)["m_par"] - (1 - kernel(x)["mu"] * (1 + kernel(x)["L"]))) for x in (1e-4, 0.01, 0.3, 1.0, 2.0, 5.0, 30.0))
check("W0 identity m_par = K' + 2 Y K'' = 1 - mu (1 + L) for Arm A's kernel (7 field strengths)", worst < 1e-25,
      f"max residual {mp.nstr(worst, 3)}")
# x*: f'(x) = 0  <=>  2 - 2 e^-t = t
tstar = mp.findroot(lambda tt: 2 - 2 * mp.exp(-tt) - tt, 1.6)
xstar = tstar ** 2 / (1 - mp.exp(-tstar))
fmax = tstar ** 2 * mp.exp(-tstar) / (1 - mp.exp(-tstar))
FACTS["x_star"] = float(xstar)
FACTS["f_max"] = float(fmax)
okW2 = kernel(float(xstar) * 0.98)["m_par"] > 0 and kernel(float(xstar) * 1.02)["m_par"] < 0
check("W2 m_par = f'(x) changes sign at x* = |grad Xi|/a0 (f = (1-mu) x peaks there): longitudinal khronon coefficient "
      "negative above x*", okW2, f"x* = {mp.nstr(xstar, 6)}, f_max = {mp.nstr(fmax, 5)}")

# static isolated halo: x_N = g_N/a0 = (r_M/r)^2; x mu(x) = x_N; 4 pi G rho_T = (1/r^2) d/dr[r^2 (1-mu) g]
# in units G M = a0 = 1 (r in r_M): g = x, r = x_N^-1/2; omega^2 in units a0/r_M = GM/r_M^3
rows = []
for xN in np.logspace(-6, 3, 37):
    xN = mp.mpf(xN)
    r = 1 / mp.sqrt(xN)
    # solve x mu(x) = xN: x = t^2/(1 - e^-t), x mu = t^2 -> t = sqrt(xN)
    t = mp.sqrt(xN)
    x = t * t / (-mp.expm1(-t))

    def Fr(rr):
        tt = 1 / rr                                     # t = sqrt(x_N) = 1/r
        xx = tt * tt / (-mp.expm1(-tt))
        return rr ** 2 * mp.exp(-tt) * xx               # r^2 (1 - mu) g
    fourpiGrho = mp.diff(Fr, r) / r ** 2
    kk = kernel(x)
    w_perp2 = fourpiGrho * (1 / kk["m_perp"] - 1)
    w_par2 = fourpiGrho * (1 / kk["m_par"] - 1)
    kep2 = 1 / r ** 3
    rows.append((float(xN), float(x), float(r), float(fourpiGrho), float(w_perp2 / kep2), float(w_par2 / kep2)))
print("  x_N=g_N/a0      x=g/a0    r/r_M     4piG rho_T [a0/r_M]   w_perp^2 r^3/GM   w_par^2 r^3/GM")
for row in rows[::4]:
    print(f"  {row[0]:9.3e}  {row[1]:9.3e}  {row[2]:8.3e}  {row[3]:12.4e}        {row[4]:10.4f}        {row[5]:12.4f}")
FACTS["static_halo_rows"] = rows
deep = rows[0]
check("W1 deep MOND (x_N = 1e-6): w_perp^2 -> G M/r^3 and w_par^2 -> 2 G M/r^3 (the khronon responds at the orbital "
      "rate; response speed w r = sqrt(G M/r))", abs(deep[4] - 1) < 0.01 and abs(deep[5] - 2) < 0.02,
      f"{deep[4]:.4f}, {deep[5]:.4f}")
newt = [r_ for r_ in rows if r_[1] > float(xstar) * 1.05]
check("W2b on the static branch inside the surface |g| = x* a0, w_par^2 < 0 (local WKB growth at about the orbital rate)",
      all(r_[5] < 0 for r_ in newt), f"{len(newt)} rows, w_par^2 r^3/GM from {min(r_[5] for r_ in newt):.2f} to "
                                     f"{max(r_[5] for r_ in newt):.2f}")
# where is x*? r_* / r_M for the isolated halo
t_s = tstar
xN_s = t_s ** 2
FACTS["r_star_over_rM_isolated"] = float(1 / mp.sqrt(xN_s))
print(f"  [info] isolated halo: |g| = x* a0 at r = {float(1/mp.sqrt(xN_s)):.4f} r_M")

# W3: linear external-field phantom sign
R_, Z_, b2 = sp.symbols("R Z b2", positive=True)
q = R_ ** 2 + Z_ ** 2 / b2
fpot = q ** sp.Rational(-1, 2)
lapf = sp.diff(fpot, R_, 2) + sp.diff(fpot, R_) / R_ + sp.diff(fpot, Z_, 2)
claim = (1 - 1 / b2) * q ** sp.Rational(-5, 2) * (R_ ** 2 - 2 * Z_ ** 2 / b2)
okW3a = sp.simplify(lapf - claim) == 0
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GEXT = 1.778e-10
w4 = {}
for f, a0 in FOOT.items():
    xe = GEXT / a0
    kk = kernel(xe)
    w4[f] = {"x_e": xe, "mu": float(kk["mu"]), "L": float(kk["L"]), "m_perp": float(kk["m_perp"]),
             "m_par": float(kk["m_par"]), "chi_perp": float(kk["m_perp"] / (1 - kk["m_perp"])),
             "chi_par": float(kk["m_par"] / (1 - kk["m_par"]))}
    print(f"  [info] {f:9s} x_e = {xe:.4f}: mu = {w4[f]['mu']:.4f}, L = {w4[f]['L']:.4f}, m_perp = {w4[f]['m_perp']:.4f}, "
          f"m_par = {w4[f]['m_par']:.4f}")
FACTS["galactic_field_kernel"] = w4
okW3 = okW3a and all(v["L"] > 0 for v in w4.values())
check("W3 linear external-field response dPhi ~ -1/sqrt(R^2 + Z^2/(1+L)): lap gives (1-1/b^2) q^-5/2 (R^2 - 2 Z^2/b^2), "
      "b^2 = 1 + L > 1, so rho_T < 0 in the belt R^2 > 2 Z^2/b^2 across the field on both footings (static branch "
      "violates Flanagan's rho_T0 >= 0)", okW3)
check("W4 at the Galactic field both m's lie in (0, 1) on both footings (the moving branch's background is then stable iff its ambient charge rho_amb >= 0, not established here)",
      all(0 < v["m_perp"] < 1 and 0 < v["m_par"] < 1 for v in w4.values()))

FACTS["runtime_s"] = round(time.time() - T0, 1)
out = {"twin": TWIN, "facts": FACTS, "checks": CHECKS}
json.dump(out, open(os.path.join(HERE, f"n2_linear_response{'_TWIN_' + TWIN if TWIN else ''}.json"), "w"), indent=1)
nfail = sum(not cc["pass"] for cc in CHECKS)
print(f"\nruntime {time.time() - T0:.1f} s")
if TWIN:
    print("RESULT (twin):", "bites (a check fails)" if nfail else "DOES NOT BITE")
    sys.exit(0 if nfail else 1)
print("RESULT:", "all checks PASS" if nfail == 0 else f"{nfail} check(s) FAIL")
sys.exit(0 if nfail == 0 else 1)
