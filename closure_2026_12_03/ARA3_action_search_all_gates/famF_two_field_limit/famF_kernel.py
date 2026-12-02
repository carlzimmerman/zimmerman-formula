#!/usr/bin/env python3
"""ARA3 family F -- task (ii)/(iii): can a two-field member (Phi = Phi_hat + alpha, alpha with its own kinetic function)
carry Arm A's law nu(y) = 1/(1 - exp(-sqrt y)) with a single-valued, elliptic kinetic function?

The Gaia DR4 wide-binary fit carried NO registered label when this was written; nothing here uses it.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Spherical reduction of the two-field equations (famF_derive.py; Mistele 2024 eqs. 33a,b, 37a,b):
    Phi_hat force = f_G g_N,    alpha force = a0 u with mut(u) u = f_G y,    total g = f_G g_N + a0 u.
Carrying nu exactly:  u(y) = y (nu(y) - f_G);  the claim to test is the case f_G = 1 (Phi_hat exactly Newtonian):
    z(y) = y (nu - 1) = y / (exp(sqrt y) - 1).
Ellipticity of the alpha operator (famF_derive.py): eigenvalues mut and mut (1 + L) = d(mut u)/du = f_G / (du/dy);
elliptic iff du/dy > 0. Single-valuedness: mut(u) must be a function of u, i.e. u(y) injective.

Parts: A the claim at f_G = 1 (analytic turning point + numerics, single-valuedness, ellipticity sign);
       B the theorem for any f_G = 1 member whose scalar force vanishes at high acceleration;
       C general f_G: healthy iff f_G < D_min = min_y d(y nu)/dy; bands of lost ellipticity for f_G in [D_min, 1];
       D the nearest healthy member at f_G = 1 (running-maximum envelope) and its Solar-System anomaly vs gate S2;
       E the healthy members f_G < D_min: kinetic function, Mistele's limits (5a,b), TeVeS mapping k/Xi.
Usage: python3 famF_kernel.py [--twin-K1 | --twin-K2]
  --twin-K1 (planted): z = y nu (the Newtonian part not subtracted) -> no turning point; check A1 must fail.
  --twin-K2 (planted): D(y) with the sign of the exp(-s) s/2 term flipped -> D_min > 1; check C1 must fail.
"""
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq, minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
TW1 = "--twin-K1" in sys.argv
TW2 = "--twin-K2" in sys.argv
TAG = "_TWIN_K1" if TW1 else ("_TWIN_K2" if TW2 else "")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G_SI, M_SUN, AU = 6.67430e-11, 1.98892e30, 1.495978707e11
GM = G_SI * M_SUN
S2_BOUND = {"Mars": (1.5237 * AU, 1.4e-15), "Saturn": (9.5826 * AU, 7.0e-15)}   # prep_2026/planetary_doors/BOUNDS.md via ARA2 S2
CHECKS = []
OUT = {"twin": TAG[1:] or None}


def check(ok, label, detail=""):
    CHECKS.append((bool(ok), label, detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}" + (f"   ({detail})" if detail else ""))


def nu(y):
    y = np.asarray(y, float)
    return 1.0 / (-np.expm1(-np.sqrt(np.maximum(y, 1e-300))))


def num1(y):
    y = np.asarray(y, float)
    return 1.0 / np.expm1(np.sqrt(np.maximum(y, 1e-300)))


def u_of_y(y, fG):
    if TW1:
        return np.asarray(y, float) * nu(y)
    return np.asarray(y, float) * (1.0 - fG) + np.asarray(y, float) * num1(y)


def D(y):
    """d(y nu)/dy in closed form: 1/(1-q) - (s/2) q/(1-q)^2, q = exp(-s), s = sqrt y."""
    s = np.sqrt(np.asarray(y, float))
    q = np.exp(-s)
    sg = -1.0 if TW2 else 1.0
    return 1.0 / (1.0 - q) - sg * (s / 2.0) * q / (1.0 - q) ** 2


print("ARA3 famF_kernel.py -- can a two-field kinetic function carry nu_RAR? (DR4 wide-binary fit: no registered label; "
      "not used)" + (f"  [PLANTED TWIN {TAG[1:]}]" if TAG else ""))

# ------------------------------------------------------------------ A: the claim at f_G = 1
print("\nA. f_G = 1 (Phi_hat exactly Newtonian): z(y) = y (nu - 1) = s^2/(e^s - 1), s = sqrt y")
# analytic: dz/ds = s [2(e^s - 1) - s e^s]/(e^s - 1)^2 = s e^s h(s)/(e^s-1)^2, h(s) = 2(1 - e^-s) - s;
# h(0) = 0, h'(0) = 1 > 0, h'' = -2 e^-s < 0 (concave), h -> -inf: exactly one positive root s*.
h = lambda s: 2.0 * (1.0 - math.exp(-s)) - s
s_star = brentq(h, 0.5, 3.0, xtol=1e-15)
y_star = s_star ** 2
z_star = float(u_of_y(y_star, 1.0))
yy = np.logspace(-4, 4, 400001)
zz = u_of_y(yy, 1.0)
i_max = int(np.argmax(zz))
interior = 0 < i_max < len(yy) - 1
check(interior and abs(yy[i_max] / y_star - 1) < 1e-3,
      "A1 z(y) has an interior maximum at the analytic turning point s* = 2(1 - exp(-s*))",
      f"s* = {s_star:.10f}, y* = {y_star:.8f}, z* = {z_star:.8f}; dense-grid argmax y = {yy[i_max]:.5f}")
dz = np.gradient(zz, yy)
check(np.all(dz[(yy > 1.02 * y_star)] < 0) and np.all(dz[(yy < 0.98 * y_star)] > 0),
      "A2 z increases for y < y* and decreases for y > y* on 1e-4..1e4 (one turning point only)")
# single-valuedness: each u in (0, z*) is reached twice
pairs = []
for ut in (0.1, 0.3, 0.5, 0.6):
    try:
        y1 = brentq(lambda y: float(u_of_y(y, 1.0)) - ut, 1e-8, y_star)
        y2 = brentq(lambda y: float(u_of_y(y, 1.0)) - ut, y_star, 1e4)
    except ValueError:          # no second root: single-valued (what a planted twin produces)
        y1 = y2 = float("nan")
    pairs.append((ut, y1, y2, y1 / ut, y2 / ut))
check(all(abs(p[3] - p[4]) > 0.1 * p[3] for p in pairs),
      "A3 every scalar gradient u in (0, z*) is produced by two Newtonian fields: mut(u) = f_G y/u would need two values",
      "; ".join(f"u = {p[0]}: y = {p[1]:.4f} and {p[2]:.4f} -> mut = {p[3]:.3f} vs {p[4]:.3f}" for p in pairs))
# ellipticity: 1 + L = d ln(mut u)/d ln u = (u/y)/(du/dy)
onepL = lambda y: float(u_of_y(y, 1.0) / y / ((D(y) - 1.0) if not TW1 else D(y)))
rowsA = [(y, float(u_of_y(y, 1.0)), float(D(y) - 1.0), onepL(y)) for y in (0.3, 1.0, 2.0, 2.4, 2.7, 3.0, 5.0, 10.0, 100.0)]
check(all((r[3] > 0) == (r[0] < y_star) for r in rowsA),
      "A4 the alpha operator is elliptic (1 + L > 0) exactly on y < y* and NOT elliptic (1 + L < 0) on y > y*",
      "; ".join(f"y {r[0]}: 1+L = {r[3]:+.3g}" for r in rowsA))
for r in rowsA:
    print(f"      y = {r[0]:7.2f}  u = {r[1]:.5f}  du/dy = {r[2]:+.5f}  1+L = {r[3]:+.4g}")
OUT["A"] = dict(s_star=s_star, y_star=y_star, z_star=z_star, two_valued=[dict(u=p[0], y1=p[1], y2=p[2]) for p in pairs],
                ellipticity=[dict(y=r[0], u=r[1], du_dy=r[2], one_plus_L=r[3]) for r in rowsA])
print(f"  The region y > y* is r < r_M/sqrt(y*) = {1/math.sqrt(y_star):.4f} r_M around every mass: the whole Solar System"
      f" (r_M = {math.sqrt(GM/A0['canonical'])/AU:.0f} AU canonical) lies in the non-elliptic region.")

# ------------------------------------------------------------------ B: theorem
print("\nB. Theorem (f_G = 1): if u(y) > 0 somewhere and u(y) -> 0 as y -> infinity, u has a maximum, so du/dy < 0 on a set"
      " of positive measure (mean-value theorem) and the operator is not elliptic there. nu_RAR: u ~ y exp(-sqrt y) -> 0.")
yb = np.array([1e2, 1e3, 1e4])
check(np.all(np.diff(u_of_y(yb, 1.0)) < 0) and float(u_of_y(1e4, 1.0)) < 1e-30,
      "B1 nu_RAR's scalar force vanishes at high acceleration (the theorem's hypothesis)",
      f"u(1e2) = {float(u_of_y(1e2, 1.0)):.3e}, u(1e4) = {float(u_of_y(1e4, 1.0)):.3e}")

# ------------------------------------------------------------------ C: general f_G
print("\nC. general f_G: du/dy = D(y) - f_G,  D = d(y nu)/dy;  healthy (single-valued AND elliptic for all y) iff f_G < min D")
r = minimize_scalar(lambda y: float(D(y)), bounds=(1.0, 40.0), method="bounded", options={"xatol": 1e-12})
D_min, y_m = float(r.fun), float(r.x)
ysc = np.logspace(-6, 6, 600001)
Dsc = D(ysc)
check(D_min < 1.0 and abs(np.min(Dsc) - D_min) < 1e-8 and D(400.0) < 1.0,
      "C1 D(y) dips below 1: D_min < 1 (so f_G = 1 and every f_G in [D_min, 1] lose ellipticity somewhere)",
      f"D_min = {D_min:.10f} at y_m = {y_m:.6f} (s = {math.sqrt(y_m):.6f}); D -> 1 - e^-s (s/2 - 1) < 1 for s > 2")
bands = {}
for fG in (D_min, 0.97, 0.98, 0.99, 1.0 / (1.0 + 0.03 / (4 * math.pi)), 0.999, 1.0):
    bad = ysc[Dsc < fG]
    bands[f"{fG:.6f}"] = (float(bad.min()), float(bad.max()) if fG < 1 else float("inf")) if bad.size else None
    print(f"      f_G = {fG:.6f}: du/dy < 0 (not elliptic) for y in "
          f"{'[%.4f, %s]' % (bad.min(), '%.2f' % bad.max() if fG < 1 else 'infinity') if bad.size else 'nowhere'}")
OUT["C"] = dict(D_min=D_min, y_m=y_m, s_m=math.sqrt(y_m), nonelliptic_bands=bands,
                tev_es_k_over_Xi_min=4 * math.pi * (1.0 / D_min - 1.0),
                bekenstein_k003_fG=1.0 / (1.0 + 0.03 / (4 * math.pi)))
print(f"  TeVeS (Bekenstein 2004 eqs. 58, 66): f_G = Xi/(Xi + k/4pi); healthy carrying needs k/Xi > 4 pi (1/D_min - 1) = "
      f"{OUT['C']['tev_es_k_over_Xi_min']:.4f}; Bekenstein's k ~ 0.03 gives f_G = {OUT['C']['bekenstein_k003_fG']:.5f} (> D_min: "
      "not elliptic in a band).")
print("  Mistele 2024's illustration f_G = 0.99 (simple mu) would, with nu_RAR, lose ellipticity in the band printed above.")

# ------------------------------------------------------------------ D: nearest healthy member at f_G = 1
print("\nD. nearest healthy member at f_G = 1: the running-maximum envelope u_h(y) = max_{y'<=y} u(y') (u = z for y <= y*,"
      " z* after; the limit of elliptic members, mut -> infinity at u = z*)")
rowsD = []
for y in (0.1, 0.3, 1.0, 2.0, 3.0, 5.0, 10.0):
    u = float(u_of_y(y, 1.0))
    uh = u if y <= y_star else z_star
    rowsD.append(dict(y=y, nu_RAR=float(nu(y)), nu_h=1.0 + uh / y, rel_departure=(1.0 + uh / y) / float(nu(y)) - 1.0))
    print(f"      y = {y:5.2f}: nu_RAR {float(nu(y)):.5f}  envelope {1 + uh / y:.5f}  force departure "
          f"{((1 + uh / y) / float(nu(y)) - 1) * 100:+.2f} %")
ss = {}
for f, a0 in A0.items():
    for pl, (rp, bnd) in S2_BOUND.items():
        an = z_star * a0
        ss[f"{f}_{pl}"] = dict(anomaly=an, bound=bnd, ratio=an / bnd)
    print(f"  [{f}] the envelope leaves a constant extra inward pull z* a0 = {z_star*a0:.3e} m/s^2 at every"
          f" planet: {ss[f + '_Mars']['ratio']:.2e}x the Mars bound, {ss[f + '_Saturn']['ratio']:.2e}x the Saturn bound (gate S2)")
# any elliptic f_G = 1 member matching nu at a single wide-binary y0 has u(planet) >= u(y0)
lowest = min(float(u_of_y(y0, 1.0)) for y0 in np.linspace(0.1, 10.0, 1000))
for f, a0 in A0.items():
    ss[f"{f}_any_member_min_ratio_Saturn"] = lowest * a0 / S2_BOUND["Saturn"][1]
check(all(v["ratio"] > 1 for k, v in ss.items() if isinstance(v, dict)) and
      all(ss[f + "_any_member_min_ratio_Saturn"] > 1 for f in A0),
      "D1 every elliptic f_G = 1 member that carries nu_RAR at even one wide-binary acceleration (0.1 <= y <= 10) leaves a"
      " planetary anomaly above the S2 bounds (u non-decreasing => u(planet) >= u(y0) >= min_{0.1..10} u)",
      f"min_(0.1..10) u = {lowest:.4f} -> {ss['canonical_any_member_min_ratio_Saturn']:.2e}x / "
      f"{ss['alt_any_member_min_ratio_Saturn']:.2e}x the Saturn bound")
OUT["D"] = dict(envelope=rowsD, solar_system=ss, min_u_wb_range=lowest)

# ------------------------------------------------------------------ E: healthy members
print("\nE. healthy members f_G < D_min carry nu_RAR EXACTLY in spherical symmetry: mut(u) = f_G y/u, u = y(nu - f_G)")
rowsE = []
for fG in (0.0, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.96, 0.965):
    ygr = np.logspace(-8, 8, 200001)
    ugr = u_of_y(ygr, fG)
    mono = bool(np.all(np.diff(ugr) > 0))
    mut = fG * ygr / ugr if fG > 0 else np.ones_like(ygr)
    min1pL = float(np.min((ugr / ygr) / (D(ygr) - fG)))
    max1pL = float(np.max((ugr / ygr) / (D(ygr) - fG)))
    lim_small = float(mut[0] / (fG * ugr[0])) if fG > 0 else float("nan")       # Mistele (5a): mut -> f_G u
    lim_large = float(mut[-1] / (fG / (1 - fG))) if fG > 0 else float("nan")   # Mistele (5b): mut -> f_G/(1 - f_G)
    rowsE.append(dict(fG=fG, monotone=mono, min_1pL=min1pL, max_1pL=max1pL, lim5a=lim_small, lim5b=lim_large,
                      k_over_Xi=4 * math.pi * (1 / fG - 1) if fG > 0 else None))
    print(f"      f_G = {fG:5.3f}: u(y) monotone {mono}; 1+L in [{min1pL:.4f}, {max1pL:.2f}]; (5a) ratio {lim_small:.4f}; "
          f"(5b) ratio {lim_large:.6f}" + (f"; TeVeS k/Xi = {4*math.pi*(1/fG-1):.3f}" if fG > 0 else ""))
check(all(r["monotone"] and r["min_1pL"] > 0 for r in rowsE) and
      all(abs(r["lim5a"] - 1) < 1e-2 and abs(r["lim5b"] - 1) < 1e-6 for r in rowsE if r["fG"] > 0),
      "E1 every f_G < D_min scanned gives a single-valued, elliptic mut with Mistele's limits (5a) mut -> f_G u and "
      "(5b) mut -> f_G/(1 - f_G)")
OUT["E"] = rowsE
print("  Note: these members reproduce nu_RAR with NO departure for isolated spherical systems; they differ from one-field"
      " AQUAL only through the external-field effect (Q2, wide binaries), computed in famF_q2_two_field.py and famF_gammav.py.")

nfail = sum(1 for ok, *_ in CHECKS if not ok)
OUT["checks"] = [dict(pass_=ok, label=l, detail=d) for ok, l, d in CHECKS]
json.dump(OUT, open(os.path.join(HERE, f"famF_kernel{TAG}.json"), "w"), indent=1)
print(f"\nRESULT: {len(CHECKS) - nfail}/{len(CHECKS)} checks pass" + ("" if not nfail else f"; FAILED {nfail}"))
sys.exit(1 if nfail else 0)
