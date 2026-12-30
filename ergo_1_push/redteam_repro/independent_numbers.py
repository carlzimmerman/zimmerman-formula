#!/usr/bin/env python3
"""Independent recomputation for the ERGO1 red-team audit.

Written from scratch; imports only mpmath + sympy + stdlib, does not import or call
anything from ../verify.py. 50-digit arithmetic; exact rationals where possible.
"""
import json
from fractions import Fraction

import mpmath as mp
import sympy as sp

mp.mp.dps = 60
out = {}

# ---------- 1. BTFR table (FALSIFIERS.md F1) ----------
rows = []
for y in ["0.01", "0.1", "1", "10"]:
    Y = mp.mpf(y)
    # form B: g^2 = y*(1+g)  -> g = (y + sqrt(y^2+4y))/2 ; factor = 1+g
    gB = (Y + mp.sqrt(Y * Y + 4 * Y)) / 2
    fB = 1 + gB
    fA = 1 + Y
    # cross-check by Newton on g^2 - y*g - y = 0
    gn = fB - 1
    res = gn * gn - Y * gn - Y
    rows.append({"y": y, "formB": mp.nstr(fB, 20), "a0line": mp.nstr(fA, 20),
                 "newton_residual": mp.nstr(res, 5)})
out["btfr_table"] = rows
# doc values
out["btfr_doc"] = {"0.01": ("1.105124921972504", "1.01"),
                   "0.1": ("1.3701562118716424", "1.10"),
                   "1": ("2.618033988749895", "2.00"),
                   "10": ("11.916079783099615", "11.00")}

# ---------- 2. shell ratio at D0 = 0.0741 (exact rational) ----------
D0 = Fraction(741, 10000)
ratio = (1 - D0) / D0
out["shell_ratio_exact_fraction"] = f"{ratio.numerator}/{ratio.denominator}"
out["shell_ratio_decimal"] = mp.nstr(mp.mpf(ratio.numerator) / ratio.denominator, 20)
out["shell_ratio_1_over_D0_minus_1"] = mp.nstr(1 / mp.mpf("0.0741") - 1, 20)
out["shell_ratio_doc"] = "12.49527665317139"

# ---------- 3. edge radii (FIRST_PRINCIPLES.md section 6 constants) ----------
G = mp.mpf("6.67430e-11")
MSUN = mp.mpf("1.98847e30")
KPC = mp.mpf("3.0856775814913673e19")
d0 = mp.mpf("0.0741")
footings = {"canonical": mp.mpf("9.3603e-11"), "alt": mp.mpf("1.1312e-10")}
radii = {}
for foot, a0v in footings.items():
    radii[foot] = {}
    for expo in (10, 11):
        Mb = mp.power(10, expo) * MSUN
        # r_e^2 = G M_b/a0 * (1-D0)/D0^2
        re_m = mp.sqrt(G * Mb / a0v * (1 - d0) / d0**2)
        radii[foot][f"1e{expo}"] = mp.nstr(re_m / KPC, 12)
out["edge_radii_kpc"] = radii
out["edge_radii_doc"] = {"canonical": {"1e10": 50.1107, "1e11": 158.4641},
                         "alt": {"1e10": 45.5833, "1e11": 144.1471}}
# fractional differences against record 48/44 and 155/141
rec = {"canonical": {10: 48, 11: 155}, "alt": {10: 44, 11: 141}}
frac = {}
for foot, a0v in footings.items():
    frac[foot] = {}
    for expo in (10, 11):
        Mb = mp.power(10, expo) * MSUN
        re_kpc = mp.sqrt(G * Mb / a0v * (1 - d0) / d0**2) / KPC
        frac[foot][f"1e{expo}"] = mp.nstr(100 * (re_kpc / rec[foot][expo] - 1), 8)
out["edge_frac_pct_vs_record"] = frac
# scaling check r_e ~ sqrt(Mb)
out["edge_scaling_ratio_1e11_over_1e10"] = {
    f: mp.nstr(mp.mpf(radii[f]["1e11"]) / mp.mpf(radii[f]["1e10"]), 12) for f in footings}

# ---------- 4. kappa / Z / a0 = cH/Z algebra, independent symbolics ----------
c, Gs, rho, a0s, kappa, rs, H = sp.symbols("c G rho a0 kappa rs H", positive=True)
# P4: a0 = c^2/(2 rs), 1/rs^2 = G rho/c^2  =>  rs = c/sqrt(G rho)
rs_expr = sp.solve(sp.Eq(1 / rs**2, Gs * rho / c**2), rs)[0]
out["rs_from_P4"] = str(rs_expr)
a0_expr = sp.simplify(c**2 / (2 * rs_expr))
out["a0_from_P4"] = str(a0_expr)
kappa_expr = sp.simplify(a0_expr / (c * sp.sqrt(Gs * rho)))
out["kappa_from_P4"] = str(kappa_expr)
# Z from flat Friedmann + kappa=1/2
Z = 2 * sp.sqrt(8 * sp.pi / 3)
Z2 = sp.simplify(Z**2)
out["Z_sq"] = str(Z2)
# a0 = cH/Z  <=>  a0^2 = c^2 H^2/Z^2 = c^2*(8 pi G rho/3)/(32 pi/3) = c^2 G rho/4
H2 = 8 * sp.pi * Gs * rho / 3
rhs = sp.simplify(c**2 * H2 / Z2)
lhs = sp.simplify(a0_expr**2)
out["a0_sq_from_kappa_half"] = str(lhs)
out["c2H2_over_Z2"] = str(rhs)
out["a0_eq_cH_over_Z_identity_holds"] = sp.simplify(lhs - rhs) == 0
# kappa implied by the two footing a0 values
mpv = {"canonical": mp.mpf("9.3603e-11"), "alt": mp.mpf("1.1312e-10")}
c_SI = mp.mpf("299792458")
# implied rho = (2 a0/c)^2 / G
implied = {}
for f, av in mpv.items():
    rho_imp = (2 * av / c_SI)**2 / G
    implied[f] = mp.nstr(rho_imp, 8)
out["rho_implied_by_a0_kg_m3"] = implied
# implied r_s = c^2/(2 a0) and a0 = cH/Z implies H
impliedH = {}
for f, av in mpv.items():
    Hv = av * Z.subs(sp.pi, sp.pi).evalf(30) / c_SI
    Hv = mp.mpf(str(Hv.evalf(30))) if hasattr(Hv, "evalf") else Hv
    impliedH[f] = mp.nstr(Hv * mp.power(10, 3) / 1000 * 1, 8)  # s^-1
out["H_implied_by_a0_s^-1"] = impliedH

# ---------- 5. Kottler lapse at r_s ----------
# 1/rs^2 = G rho/c^2, Lambda = 8 pi G rho/c^2 => Lambda rs^2 = 8 pi
Lam_rs2 = sp.simplify((8 * sp.pi * Gs * rho / c**2) * (c**2 / (Gs * rho)))
out["Lambda_rs_sq"] = str(Lam_rs2)
out["kottler_lapse_at_rs_with_M_ge_0"] = "1 - 2GM/(c^2 rs) - 8*pi/3 < 0 since 8*pi/3 > 1"

# ---------- 6. witnesses (FIRST_PRINCIPLES section 3) ----------
# static: a0=2,b=1,gN=gc=1, v=sqrt2, D0=1/2
bal = 1**2 + 1 * 1 * 1 - 2 * 1
out["static_witness_balance_residual"] = int(bal)
out["static_witness_v_sq_check"] = float(1 * (1 + 1) - 2)
# vacuum: c=G=rho=rs=1, a0=1/2, H=sqrt(8pi/3), Lambda=8pi
out["vacuum_witness_a0_check"] = float(1 / (2 * 1) - 0.5)
out["vacuum_witness_a0_eq_cH_over_Z"] = mp.nstr(
    (1 * mp.sqrt(8 * mp.pi / 3)) / (2 * mp.sqrt(8 * mp.pi / 3)), 10)

print(json.dumps(out, indent=2))
with open(__file__.rsplit("/", 1)[0] + "/independent_numbers.json", "w") as fh:
    json.dump(out, fh, indent=2)
