#!/usr/bin/env python3
"""famE / e5_health_scaling.py -- G8 health of each member's screened background (derived), and the screening radius each
member implies for wide-binary pairs, outer globular clusters (D10's Pal 4, Pal 14, NGC 2419, Pal 3) and galaxies.

Health (perturbations about the Sun's own static background; Z_tt the time-time coefficient):
 E1c cubic Galileon: Z^{mu nu} = eta^{mu nu}(1 + (2/L^3) box pi) - (2/L^3) d^mu d^nu pi on the exact background (sympy):
     Z_tt = 1 + (2/L^3) lap pi, Z_rr, Z_perp as in e2; c_r^2 = Z_rr/Z_tt, c_perp^2 = Z_perp/Z_tt.
 E2 k-mouflage K(X): Z_tt = K', Z_rr = K' + 2 X K'', Z_perp = K'  ->  c_r^2 = 1 + 2 X K''/K'.
 E3 variational: positivity of the radial 2x2 kinetic matrix of (dPsi, dphi) along the profile (e_screens.e3b_matrices).
 E1 BDE11: e1_bde_operator.py (spatial symbol indefinite inside 1.23 r_V; Z_tt = |p| > 0) -- quoted, not recomputed here.
Scaling: screen radius r_s(M) = r_s(Sun) (M/Msun)^p with p = 1/4 (BDE11, r_V^4 = 8 k G M a0/c^4), 1/3 (cubic Galileon),
1/2 (k-mouflage on the scalar gradient; Newtonian-field key). For extended systems: Vainshtein-type screens act where the mean
enclosed density exceeds rho_V = M_sun / r_V,sun^3 (x 3/4pi) for p = 1/3 (M/r^4 threshold for p = 1/4); field-keyed screens act
where g_N > g_s = G M_sun / r_s,sun^2. Cluster masses M = 1.6 L_V (D10's SPS prior P1 centre), radii r_hl, from D10's json.
Checks: S1 the Galileon Z_tt deep limit 3/4 x^(3/2) (sympy); S2 c_r^2 -> 4/3 and c_perp^2 -> 1/3 deep, c_r^2 > 1 far.
Twin (--twin): Z_tt taken as Z_rr (the S2 check must fail).
kappa = 1/2 FITTED. Footings never pooled.
"""
import json
import math
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
import e_screens as S  # noqa: E402

TWIN = "--twin" in sys.argv
CHECKS = []
G, MSUN, AU, PC = 6.67430e-11, 1.98892e30, 1.495978707e11, 3.0857e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}


def check(label, ok, detail=""):
    CHECKS.append((label, bool(ok), detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}  {detail}", flush=True)


out = {"twin": TWIN}
print("e5_health_scaling.py" + (" [TWIN]" if TWIN else ""))
# ---------------------------------------------------------------- health: cubic Galileon
r, L3, A = sp.symbols("r Lambda3 A", positive=True)
x = sp.Symbol("x", positive=True)
w = (L3 / 4) * (sp.sqrt(1 + 8 * A / (L3 * r ** 3)) - 1)
pip = r * w
pipp = sp.diff(pip, r)
lap = pipp + 2 * pip / r
Ztt = 1 + 2 / L3 * lap
Zrr = 1 + 2 / L3 * (lap - pipp)
Zpp = 1 + 2 / L3 * (lap - pip / r)
rV = (8 * A / L3) ** sp.Rational(1, 3)
Ztt_x = sp.simplify(Ztt.subs(r, rV / x))
Zrr_x = sp.simplify(Zrr.subs(r, rV / x))
Zpp_x = sp.simplify(Zpp.subs(r, rV / x))
if TWIN:
    Ztt_x = Zrr_x
lead = sp.limit(Ztt_x / x ** sp.Rational(3, 2), x, sp.oo)
check("S1 Galileon Z_tt on the exact background: deep limit (3/4) x^(3/2), positive everywhere (no ghost)",
      sp.simplify(lead - sp.Rational(3, 4)) == 0, f"Z_tt = {Ztt_x}; Z_tt/x^1.5 -> {lead}")
cr2_deep = sp.limit(Zrr_x / Ztt_x, x, sp.oo)
cp2_deep = sp.limit(Zpp_x / Ztt_x, x, sp.oo)
far = sp.series(Zrr_x / Ztt_x, x, 0, 4).removeO()
check("S2 Galileon perturbations: c_r^2 -> 4/3 (superluminal) and c_perp^2 -> 1/3 deep inside r_V; c_r^2 = 1 + x^3/2 + ... far",
      cr2_deep == sp.Rational(4, 3) and cp2_deep == sp.Rational(1, 3) and sp.simplify(far.coeff(x, 3) - sp.Rational(1, 2)) == 0,
      f"deep c_r^2 = {cr2_deep}, c_perp^2 = {cp2_deep}; far c_r^2 = {far}")
xs = np.geomspace(1e-3, 1e3, 400)
fZ = sp.lambdify(x, [Ztt_x, Zrr_x, Zpp_x], "numpy")
zt, zr, zp = [np.asarray(v, float) for v in fZ(xs)]
out["galileon"] = {"max_c_r2": float(np.max(zr / zt)), "min_Z_tt": float(np.min(zt)), "min_Z_perp": float(np.min(zp))}
# ---------------------------------------------------------------- health: k-mouflage
km = {}
for m in (1.0, 2.0, 4.0):
    rr = np.geomspace(1e-4, 1e3, 400)
    u = S._u_kmouf(rr, m)
    cr2 = 1 + 2 * m * u ** (2 * m) / (1 + u ** (2 * m))
    km[m] = {"deep_c_r2": float(cr2[0]), "analytic_deep": 1 + 2 * m, "max_c_r2": float(cr2.max())}
    print(f"    k-mouflage m = {m:g}: radial sound speed^2 up to {cr2.max():.3f} (deep limit 1 + 2m = {1+2*m:g}): superluminal")
out["kmouflage"] = km
# ---------------------------------------------------------------- health: E3 variational kinetic matrix
e3h = {}
for n in (1.5, 2.0, 4.0):
    rr = np.geomspace(1e-4, 1e3, 2000)
    Mrr, Mpp = S.e3b_matrices(rr, n)
    ev = np.linalg.eigvalsh(np.moveaxis(Mrr, 2, 0))
    e3h[n] = {"min_eig_radial": float(ev[:, 0].min()), "r_at_min": float(rr[np.argmin(ev[:, 0])])}
    print(f"    E3 variational n = {n:g}: radial kinetic matrix min eigenvalue {ev[:,0].min():.4f} at r/r_s = {rr[np.argmin(ev[:,0])]:.3f}"
          f" ({'positive definite' if ev[:,0].min() > 0 else 'NOT positive definite'})")
out["E3_variational_health"] = e3h

# ---------------------------------------------------------------- scaling
d10 = json.load(open(os.path.join(REPO, "doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar_results.json")))["clusters"]
P_EXP = {"E1 BDE11 (r_V^4 ~ M)": 0.25, "E1c cubic Galileon (r_V^3 ~ M)": 1 / 3, "E2 k-mouflage (gradient key)": 0.5,
         "E3 Newtonian-field key": 0.5}
RS_SUN = [26.8, 89.0, 199.0, 300.0, 1000.0]
print("\n  Screening radius per member (p = mass exponent), for the Sun's r_s in AU; clusters at Upsilon_V = 1.6 (D10 P1 centre)")
scal = {}
for name, p in P_EXP.items():
    rows = []
    for rs_sun in RS_SUN:
        row = {"rs_sun_AU": rs_sun}
        for Mpair in (1.25, 2.0):
            row[f"pair_{Mpair}Msun_rs_kAU"] = rs_sun * Mpair ** p / 1e3
        for cl, v in d10.items():
            M = 1.6 * v["LV"]
            rh_pc = v["rhl"]
            if p in (0.25, 1 / 3):
                # Vainshtein-type: screened where M(<r)/r^(1/p) > Msun / r_V,sun^(1/p); test at the half-light radius (M/2 inside)
                k_ = 1 / p
                lhs = (M / 2) / (rh_pc * PC / AU) ** k_
                rhs_ = 1.0 / rs_sun ** k_
                ratio = lhs / rhs_
            else:
                gN_rh = G * (M / 2) * MSUN / (rh_pc * PC) ** 2
                gs = G * MSUN / (rs_sun * AU) ** 2
                ratio = gN_rh / gs
            row[f"{cl}_screen_strength_at_rhl"] = ratio          # > 1 means screened at r_hl
        rows.append(row)
    scal[name] = {"p": p, "rows": rows}
    r_ = rows[2]
    print(f"    {name:34s} p = {p:.3f}: r_s(Sun) = {r_['rs_sun_AU']:.0f} AU -> pair 1.25 / 2 Msun {r_['pair_1.25Msun_rs_kAU']:.3f} / "
          f"{r_['pair_2.0Msun_rs_kAU']:.3f} kAU; screen strength at r_hl (>1 = screened): Pal 4 {r_['Pal 4_screen_strength_at_rhl']:.1e}, "
          f"Pal 14 {r_['Pal 14_screen_strength_at_rhl']:.1e}, NGC 2419 {r_['NGC 2419_screen_strength_at_rhl']:.1e}")
out["scaling"] = scal
allunscr = all(rw[f"{cl}_screen_strength_at_rhl"] < 1 for v in scal.values() for rw in v["rows"] for cl in ("Pal 4", "Pal 14"))
print(f"    outer globulars unscreened at r_hl for every member and every Sun screen radius scanned: {allunscr}")
out["globulars_unscreened_everywhere"] = allunscr
# galaxies: do the screens reach the MOND regions (r > r_M of the galaxy)?
gal = {"dSph 1e7 Msun, r_h 0.3 kpc": (1e7, 0.3), "gas-rich dwarf 1e8 Msun, R 2 kpc": (1e8, 2.0),
       "LSB disc 1e9 Msun, R 4 kpc": (1e9, 4.0), "Milky-Way-like 6e10 Msun, R 3 kpc": (6e10, 3.0)}
print("\n  Galaxies: screen radius of the whole mass vs its MOND radius r_M = sqrt(G M/a0) (canonical), Sun screen 199 AU")
galout = {}
for gname, (M, R) in gal.items():
    rM = math.sqrt(G * M * MSUN / A0["canonical"]) / PC / 1e3
    rowg = {"r_M_kpc": rM}
    for name, p in P_EXP.items():
        rs = 199.0 * M ** p * AU / PC / 1e3
        rowg[name] = rs
    galout[gname] = rowg
    print(f"    {gname:32s} r_M {rM:7.3f} kpc; screen radius: " + ", ".join(f"{k.split(' ')[0]} {v:.2e} kpc" for k, v in rowg.items() if k != "r_M_kpc"))
out["galaxies"] = galout
out["galaxies_MOND_regions_unscreened"] = all(v[k] < 0.1 * v["r_M_kpc"] for v in galout.values() for k in P_EXP)
print(f"    every screen stays inside 0.1 r_M of every galaxy listed (MOND regions unscreened): {out['galaxies_MOND_regions_unscreened']}")

nf = sum(1 for _, ok, _ in CHECKS if not ok)
out["checks"] = [{"label": l_, "pass": o_, "detail": d_} for l_, o_, d_ in CHECKS]
json.dump(out, open(os.path.join(HERE, "e5_health_scaling_TWIN.json" if TWIN else "e5_health_scaling.json"), "w"), indent=1, default=float)
print(f"\ne5_health_scaling: {len(CHECKS)-nf}/{len(CHECKS)} checks pass")
sys.exit(1 if nf else 0)
