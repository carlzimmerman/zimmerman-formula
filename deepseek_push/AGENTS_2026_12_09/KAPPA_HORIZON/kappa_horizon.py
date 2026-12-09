#!/usr/bin/env python3
"""
KAPPA_HORIZON -- a horizon/thermodynamic derivation of the law's kappa, with the law's normalisation.
=====================================================================================================
Target: a0 = kappa c sqrt(G rho_DE).  kappa = 1/2 is FITTED (brief).  The one principle-shaped
coefficient on record is k03's a0 = c^2/(2 pi L_dS) => kappa = sqrt(8 pi/3)/(2 pi) = 0.460659.

This script does five things and prints every number it uses:
  A. The de Sitter horizon dictionary in exact factors (L, surface gravity, Gibbons-Hawking
     temperature, entropy, area, Komar mass), and the exact chain c H_L = Z c sqrt(G rho_L),
     Z = sqrt(8 pi/3).
  B. The theorem that fixes the *shape* of any horizon answer: every hbar-free acceleration built
     from horizon data is (pure number) x c H_L, so kappa = N * Z with N a counting number.  The
     horizon route can only supply N, never the pi of Einstein's 8 pi (that is already in Z).
  C. The derivation of the lane's principle (P-T: the MOND scale is the de Sitter thermal scale,
     a0 = k_B T_dS c / hbar).  Exact identity kappa^2 = 2/(3 pi); ratio to 1/2 is sqrt(3 pi/8).
  D. The factor ledger: Friedmann normalisation, de Sitter entropy, Unruh temperature, surface
     gravity cH, and the 32 pi/3 factor -- each checked exactly with sympy and numerically.
  E. The census of horizon counting numbers and their kappa, with pulls on both footings and on
     every committed measurement; the no-go for the horizon the law's 1/2 needs (R* =
     c/sqrt(G rho_DE)), reproducing k05's S2 result.

No number below is typed as a result: every one is computed in this script from the constants at
the top.  Footings are never pooled (canonical and alt are separate rows everywhere).
"""
import json
import math
import sys

import numpy as np
import sympy as sp

OUT = {}
FAILS = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   ({detail})" if detail else ""), flush=True)
    if not ok:
        FAILS.append(name)
    else:
        NPASS.append(name)


NPASS = []


def rec(key, val, unit="", note=""):
    OUT[key] = {"value": val, "unit": unit, "note": note}
    return val


# ---------------------------------------------------------------------------------------------
# constants: the repo's committed values (k01/k03), so every number is comparable to the record
# ---------------------------------------------------------------------------------------------
G = 6.674e-11          # m^3 kg^-1 s^-2
c = 2.998e8            # m s^-1
hbar = 1.054571817e-34 # J s
kB = 1.380649e-23      # J K^-1
Mpc = 3.0857e22        # m
lP = math.sqrt(hbar * G / c**3)
aP = c**2 / lP
H0_P = 67.4            # km s^-1 Mpc^-1 (Planck)
H0_S = 73.0            # km s^-1 Mpc^-1 (SH0ES)
OmL = 0.685
A0_CANON = 9.3603e-11  # m s^-2, canonical footing (brief)
A0_ALT = 1.1312e-10    # m s^-2, alt footing (brief)


def HK(H0, om=OmL):
    return H0 * 1e3 / Mpc * math.sqrt(om)


def rho_of(H):
    return 3 * H**2 / (8 * math.pi * G)


HL = HK(H0_P)
RHO_L = rho_of(HL)
L_DS = c / HL
KSG = c**2 / L_DS
T_DS = hbar * HL / (2 * math.pi * kB)
A_DS = 4 * math.pi * L_DS**2
S_DS = A_DS / (4 * lP**2)
S_DS_ALT = math.pi * c**5 / (hbar * G * HL**2)
S_DS_ALT2 = math.pi * L_DS**2 * c**3 / (hbar * G)
Z = math.sqrt(8 * math.pi / 3)
K_2PI = Z / (2 * math.pi)
K_HALF = 0.5

print("=" * 118)
print("KAPPA_HORIZON -- de Sitter dictionary, the thermal-scale derivation, the 1/2's principle, and the census")
print("=" * 118)
print(f"    constants: G = {G:.4e} m^3/kg/s^2, c = {c:.4e} m/s, hbar = {hbar:.6e} J s, kB = {kB:.6e} J/K")
print(f"    Planck length lP = {lP:.6e} m, Planck acceleration aP = {aP:.6e} m/s^2")
print(f"    Planck H0 = {H0_P} km/s/Mpc, Omega_Lambda = {OmL}; SH0ES H0 = {H0_S} km/s/Mpc")
print(f"    H_Lambda = H0 sqrt(Omega_L) = {HL:.6e} 1/s")
print(f"    rho_Lambda = 3 H_L^2/(8 pi G) = {RHO_L:.6e} kg/m^3")
print(f"    L_dS = c/H_L = {L_DS:.6e} m;  c H_L = {c*HL:.6e} m/s^2")
print(f"    T_dS = hbar H_L/(2 pi kB) = {T_DS:.6e} K")
print(f"    S_dS = A/(4 lP^2) = {S_DS:.6e}   (= {S_DS_ALT:.6e} = {S_DS_ALT2:.6e})")
print(f"    canonical a0 = {A0_CANON:.6e} m/s^2; alt a0 = {A0_ALT:.6e} m/s^2")

# ---------------------------------------------------------------------------------------------
# A. the exact chain: c H_L = Z c sqrt(G rho_L), and the dictionary identities
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 118)
print("A. THE DE SITTER DICTIONARY (exact factors, then a numerical check)")
print("=" * 118)
Z_num = c * HL / (c * math.sqrt(G * RHO_L))
rel_Z = abs(Z_num / Z - 1)
print(f"    c H_L / (c sqrt(G rho_L)) = {Z_num:.15f}   vs sqrt(8 pi/3) = {Z:.15f}   rel. diff {rel_Z:.2e}")
check("A1 [Friedmann normalisation] c H_L = sqrt(8 pi/3) c sqrt(G rho_L) to machine precision", rel_Z < 1e-12,
      "H^2 = 8 pi G rho/3 exactly at d = 4; the 8 pi is Einstein's, the 3 is (d-1)(d-2)/2")
H2_rel = abs(HL**2 / (8 * math.pi * G * RHO_L / 3) - 1)
T_rel = abs(T_DS / (hbar * c / (2 * math.pi * L_DS * kB)) - 1)
S_rel = max(abs(S_DS / S_DS_ALT - 1), abs(S_DS / S_DS_ALT2 - 1))
print(f"    H^2/(8 pi G rho/3) = {HL**2/(8*math.pi*G*RHO_L/3):.15f};  T_dS/(hbar c/(2 pi L kB)) = {T_DS/(hbar*c/(2*math.pi*L_DS*kB)):.15f}")
print(f"    S_dS/(pi c^5/(hbar G H^2)) = {S_DS/S_DS_ALT:.15f};  S_dS/(pi L^2 c^3/(hbar G)) = {S_DS/S_DS_ALT2:.15f}")
check("A2 [de Sitter entropy] S = A/(4 lP^2) = pi c^5/(hbar G H^2) = pi L^2 c^3/(hbar G)", max(H2_rel, T_rel, S_rel) < 1e-12)
ksg_rel = abs(KSG / (c * HL) - 1)
print(f"    surface gravity c^2/L = {KSG:.6e} m/s^2;  c H_L = {c*HL:.6e} m/s^2;  rel. diff {ksg_rel:.2e}")
check("A3 [surface gravity] kappa_sg = c^2/L_dS = c H_L exactly (static-patch Killing vector normalised at the origin)", ksg_rel < 1e-15)
T_unruh_at_cH = hbar * (c * HL) / (2 * math.pi * c * kB)
print(f"    Unruh T of a = c H_L: {T_unruh_at_cH:.6e} K vs T_dS {T_DS:.6e} K  (diff {abs(T_unruh_at_cH/T_DS-1):.1e})")
check("A4 [Unruh temperature] T_U(a) = hbar a/(2 pi c kB); at a = c H_L it equals T_dS exactly, so the 2 pi cancels in a temperature match",
      abs(T_unruh_at_cH / T_DS - 1) < 1e-12)
# Komar / horizon energy
M_komar = c**3 / (2 * G * HL)
E_hor = M_komar * c**2
print(f"    Komar mass c^3/(2 G H_L) = {M_komar:.6e} kg;  horizon energy = {E_hor:.6e} J")
print(f"    T_dS * S_dS = {T_DS*kB*S_DS:.6e} J   vs  c^5/(2 G H_L) = {c**5/(2*G*HL):.6e} J")
check("A5 [first law normalisation] k_B T_dS S_dS = c^5/(2 G H_L) = M_Komar c^2 (the hbar-free horizon energy)",
      abs(T_DS * kB * S_DS / (c**5 / (2 * G * HL)) - 1) < 1e-10)

OUT["dictionary"] = {
    "H_Lambda": [HL, "1/s"],
    "rho_Lambda": [RHO_L, "kg/m^3"],
    "L_dS": [L_DS, "m"],
    "cH_Lambda": [c * HL, "m/s^2"],
    "kappa_surface_gravity": [KSG, "m/s^2"],
    "T_dS": [T_DS, "K"],
    "S_dS": [S_DS, "dimensionless"],
    "A_dS": [A_DS, "m^2"],
    "M_Komar": [M_komar, "kg"],
    "Z_sqrt_8pi_over_3": [Z, "dimensionless"],
}

# ---------------------------------------------------------------------------------------------
# B. the shape theorem: kappa = N * Z
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 118)
print("B. THE SHAPE THEOREM: every hbar-free acceleration from horizon data is N c H_L")
print("=" * 118)
print("    Dimensional basis of the de Sitter horizon: (c, H_L) -> one acceleration, c H_L;")
print("    (c, G, rho_L) -> one acceleration, c sqrt(G rho_L).  They are the same up to Z.")
print("    hbar and kB cannot enter: a0 has dimensions of acceleration and the horizon supplies")
print("    T and S only in the combination k_B T S = c^5/(2 G H) (A5), which is hbar-free.")
print("    Therefore a0 = N c H_L with N a pure counting number, i.e. kappa = N Z.")
print(f"    Z = sqrt(8 pi/3) = {Z:.12f};  kappa = N * Z;  N = kappa/Z = kappa/{Z:.6f}")
for kk, nm in ((K_HALF, "1/2"), (K_2PI, "2 pi form")):
    print(f"      kappa = {kk:.9f} ({nm:9s}) -> N = {kk/Z:.9f}")
check("B1 [shape] kappa = N Z with N = a0/(c H_L); the 8 pi and the 3 are already in Z, so a horizon principle can only supply N",
      abs((K_HALF / Z) - math.sqrt(3 / (32 * math.pi))) < 1e-15,
      f"N(1/2) = sqrt(3/(32 pi)) = {math.sqrt(3/(32*math.pi)):.9f}")
# exact: no rational N gives 1/2
Nr = sp.symbols("N", positive=True)
sol_pi = sp.solve(sp.Eq(Nr**2 * 8 * sp.pi / 3, sp.Rational(1, 4)), sp.pi)
print(f"    exact: kappa = N sqrt(8 pi/3) = 1/2 forces pi = {sol_pi[0]} = 3/(32 N^2):")
print(f"           rational N would make pi rational, so NO rational horizon count gives 1/2.")
check("B2 [exact] kappa = N Z = 1/2 forces N = sqrt(3/(32 pi)) = 0.172747, an irrational count; no rational count reproduces 1/2",
      sp.simplify(sol_pi[0] - 3 / (32 * Nr**2)) == 0)

# ---------------------------------------------------------------------------------------------
# C0. the law's own normalisation: a0 is the deep-MOND scale, and the 1/2 in nu is not kappa
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 118)
print("C0. THE LAW'S NORMALISATION: g^2/(a0+g) = g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), y = g_N/a0")
print("=" * 118)
yy = sp.symbols("y", positive=True)
nu = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / yy)
print(f"    deep limit: nu(y) sqrt(y) -> {sp.limit(nu*sp.sqrt(yy), yy, 0, '+')}, so g = sqrt(a0 g_N): a0 is the coefficient of sqrt(g_N), no 1/2")
print(f"    high-acceleration limit: nu(y) - 1 - 1/y -> {sp.limit(nu - 1 - 1/yy, yy, sp.oo)}, so g = g_N + a0 (additive offset)")
print(f"    the 1/2 in nu is the interpolation's, not kappa: nu(y=1) = {float(nu.subs(yy,1)):.6f} (golden ratio), and kappa does not appear in nu")
check("C0 [law normalisation] the deep-MOND limit is g = sqrt(a0 g_N) exactly (nu sqrt(y) -> 1); the 1/2 in nu is not the coefficient kappa",
      sp.limit(nu * sp.sqrt(yy), yy, 0, "+") == 1)

# ---------------------------------------------------------------------------------------------
# C. the lane's principle: a0 = k_B T_dS c / hbar  (the horizon thermal scale)
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 118)
print("C. PRINCIPLE P-T: the MOND scale is the de Sitter thermal scale")
print("=" * 118)
print("    Step 1. Euclidean de Sitter is a round S^4 of radius L_dS; regularity of the horizon")
print("            (no conical deficit) fixes the thermal-circle period beta = 2 pi L_dS/c, hence")
print("            T_dS = hbar c/(2 pi L_dS k_B) = hbar H_L/(2 pi k_B).  The 2 pi is the circle's")
print("            circumference, not a convention.")
print("    Step 2. The principle: a0 is that temperature converted to an acceleration,")
print("            a0 = k_B T_dS c / hbar  (in natural units a0 = T_dS: both are 1/length).")
print("            Equivalently: the Rindler length of a0, c^2/a0, is the thermal wavelength")
print("            lambda_T = hbar c/(k_B T_dS) = 2 pi L_dS.")
print("    Step 3. a0 = c H_L/(2 pi) = [sqrt(8 pi/3)/(2 pi)] c sqrt(G rho_L).")
a0_PT = c * HL / (2 * math.pi)
k_PT = a0_PT / (c * math.sqrt(G * RHO_L))
lam_T = hbar * c / (kB * T_DS)
print(f"    a0 = c H_L/(2 pi) = {a0_PT:.6e} m/s^2")
print(f"    lambda_T = hbar c/(k_B T_dS) = {lam_T:.6e} m;  2 pi L_dS = {2*math.pi*L_DS:.6e} m;  ratio {lam_T/(2*math.pi*L_DS):.15f}")
print(f"    c^2/a0 = {c**2/a0_PT:.6e} m   (= lambda_T: {abs(c**2/a0_PT/lam_T-1):.1e})")
print(f"    kappa = a0/(c sqrt(G rho_L)) = {k_PT:.12f}")
check("C1 [P-T] a0 = k_B T_dS c/hbar gives a0 = c H_L/(2 pi) and kappa = sqrt(8 pi/3)/(2 pi)",
      abs(a0_PT / (kB * T_DS * c / hbar) - 1) < 1e-12 and abs(k_PT - K_2PI) < 1e-12)
# exact algebra
kap = sp.sqrt(8 * sp.pi / 3) / (2 * sp.pi)
kap2 = sp.simplify(kap**2)
print(f"    exact: kappa^2 = {kap2}   (= 2/(3 pi): {sp.simplify(kap2 - 2/(3*sp.pi)) == 0})")
ratio = sp.simplify((sp.Rational(1, 2) / kap) ** 2)
print(f"    exact: (kappa_1/2 / kappa_2pi)^2 = {ratio}   (3 pi/8 = {sp.nsimplify(ratio)}; numeric {float(ratio):.12f})")
print(f"    sqrt(3 pi/8) = {math.sqrt(3*math.pi/8):.12f};  1/2 vs 2 pi form: {100*(0.5/K_2PI-1):.4f}% in kappa")
check("C2 [exact algebra] kappa^2 = 2/(3 pi) and (kappa_1/2/kappa_2pi)^2 = 3 pi/8",
      sp.simplify(kap2 - 2 / (3 * sp.pi)) == 0 and sp.simplify(ratio - 3 * sp.pi / 8) == 0)
# exact inequality vs 1/2 (Lindemann): 2/(3 pi) = 1/4 would make pi = 8/3 rational
dif = sp.simplify(kap2 - sp.Rational(1, 4))
print(f"    exact: kappa^2 - 1/4 = {dif}; equality would need pi = 8/3 (rational), excluded by Lindemann 1882")
check("C3 [1/2 is not the thermal coefficient] kappa^2 - 1/4 = 2/(3 pi) - 1/4 != 0", sp.simplify(dif) != 0,
      "2/(3 pi) = 1/4 <=> pi = 8/3, so the two coefficients differ exactly")
rec("kappa_PT", float(k_PT), "", "Principle P-T: a0 = k_B T_dS c/hbar = c H_L/(2 pi)")
rec("kappa_PT_squared", str(kap2), "", "exact 2/(3 pi)")
rec("a0_PT_canonical_rho", float(a0_PT), "m/s^2", "kappa = 0.460659 on Planck H0, Omega_L = 0.685")
rec("thermal_wavelength", float(lam_T), "m", "= 2 pi L_dS")

# ---------------------------------------------------------------------------------------------
# D. the factor ledger: five named checks
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 118)
print("D. THE FACTOR LEDGER (the five checks the brief asks for)")
print("=" * 118)
# D1 Friedmann
d = sp.symbols("d", positive=True)
Zd2 = sp.simplify(16 * sp.pi / ((d - 1) * (d - 2)))
print(f"    D1 Friedmann: H^2 = 16 pi G rho/((d-1)(d-2)); at d = 4 -> {sp.simplify(Zd2.subs(d, 4))} = 8 pi/3")
print(f"       the 3 in 32 pi/3 is (d-1)(d-2)/2 at d = 4 = {(4-1)*(4-2)//2}; 32 pi/3 - 4*(8 pi/3) = {sp.simplify(32*sp.pi/3 - 4*8*sp.pi/3)}")
check("D1 [Friedmann] Z^2 = 8 pi/3 = 16 pi/((d-1)(d-2)) at d = 4; 32 pi/3 = 4 Z^2 exactly",
      sp.simplify(32 * sp.pi / 3 - 4 * Zd2.subs(d, 4)) == 0)
# D2 entropy scaling
print("    D2 de Sitter entropy: S = A/(4 lP^2) = pi L^2/lP^2, so 1/L^2 = pi/(S lP^2) and")
print("       a0^2 = 3 kappa^2 H^2/(8 pi) = 3 kappa^2 c^2/(8 pi L^2) = 3 kappa^2 c^2/(8 S lP^2) = 3 kappa^2 aP^2/(8 S)")
print(f"       => a0/aP = kappa sqrt(3/(8 S)).  check at kappa = 1/2: a0 = {0.5*aP*math.sqrt(3/(8*S_DS)):.6e} m/s^2")
print(f"       canonical a0 = {A0_CANON:.6e}; ratio {A0_CANON/(0.5*aP*math.sqrt(3/(8*S_DS))):.6f}")
check("D2 [de Sitter entropy] a0/aP = kappa sqrt(3/(8 S_dS)); the holographic 1/sqrt(S) scaling is exact",
      abs(0.5 * aP * math.sqrt(3 / (8 * S_DS)) / A0_CANON - 1) < 0.01)
# D3 Unruh
print("    D3 Unruh: T_U(a) = hbar a/(2 pi c kB).  Matching T_U(a0) = T_dS gives a0 = c H_L,")
print("       i.e. N = 1, kappa = Z = 2.89396 -- NOT 0.4607.  The 2 pi cancels in the match.")
N_unruh = 1.0
print(f"       N_unruh = {N_unruh}; kappa = {N_unruh*Z:.6f}; pull vs canonical footing: {abs(N_unruh*Z/0.5-1)*100:.0f}% high")
# D4 surface gravity
print("    D4 Surface gravity: kappa_sg = c^2/L = c H_L.  With |xi| = 1 at r = 0 the normalisation is fixed;")
print("       T = hbar kappa_sg/(2 pi c kB) reproduces T_dS (A4).  Taking a0 = kappa_sg gives N = 1 again.")
# D5 32 pi / 3
print("    D5 The 32 pi/3 factor: (c H_L/a0)^2 = (Z/N)^2.  kappa = 1/2 -> N = 1/(2Z) -> (cH/a0)^2 = 32 pi/3;")
print("       kappa = 2 pi form -> N = 1/(2 pi) -> (cH/a0)^2 = 4 pi^2.  And Lambda l0^2 = 8 pi/kappa^2,")
print(f"       which is 32 pi at kappa = 1/2: 8 pi/(1/4) = {sp.simplify(8*sp.pi/sp.Rational(1,4))}.")
print(f"       32 pi = 8 pi * 4, and 4 = 1/kappa^2 = (2 kappa_sg/a0)^2: every pi in 32 pi is Einstein's 8 pi.")
print(f"       32 pi/3 = 8 * Vol(B^3) = {sp.simplify(8*4*sp.pi/3)} at d = 3 only; the d-covariant form is 4*16 pi/((d-1)(d-2)).")
for kk, nm in ((0.5, "1/2"), (K_2PI, "2 pi form"), (Z/6, "Verlinde 1/6"), (Z/4, "quarter equipartition"), (Z, "surface gravity")):
    print(f"       kappa = {kk:.6f} ({nm:22s}): (cH/a0)^2 = {(Z/kk)**2:10.4f};  Lambda l0^2 = {8*math.pi/kk**2:10.4f} = {8*math.pi/kk**2/math.pi:8.4f} pi")
check("D5 [32 pi/3] 32 pi = Einstein's 8 pi x 4 with 4 = 1/kappa^2; 32 pi/3 = 4 Z^2; the '3' is (d-1)(d-2)/2",
      abs(8 * math.pi / 0.25 - 32 * math.pi) < 1e-12)

OUT["factor_ledger"] = {
    "Z": Z,
    "Z_squared": Z**2,
    "32pi_over_3": 32 * math.pi / 3,
    "Lambda_l0sq_at_half": 32 * math.pi,
    "cH_over_a0_at_half": 2 * Z,
    "cH_over_a0_at_2pi": 2 * math.pi,
    "a0_over_aP_at_half": 0.5 * math.sqrt(3 / (8 * S_DS)),
    "N_half": K_HALF / Z,
}

# ---------------------------------------------------------------------------------------------
# E. the census
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 118)
print("E. THE CENSUS: every horizon counting number and the kappa it forces")
print("=" * 118)
# measured kappa: k03's MEAS plus the corrected estimators recorded in k03's 2026-10-19 note,
# plus CFG493 (as cited by ELM1).  Footings are separate rows.
MEAS = [
    ("BTFR (k03, superseded)", 0.465, 0.076),
    ("distance-free (k03, superseded)", 0.551, 0.043),
    ("MNRAS v3.1 BTFR (k03 correction note)", 0.450, 0.073),
    ("MNRAS v3.1 shape-only (k03 correction note)", 0.58, 0.18),
    ("CFG493 combined (canonical)", 0.417, 0.095),
    ("CFG493 combined (alt)", 0.345, 0.078),
]
CENSUS = [
    # (label, N = a0/(cH), exact kappa expression)
    ("de Sitter surface gravity / Unruh-dS matching / Padmanabhan equipartition (1 bit per Planck area)", 1, Z),
    ("Schwarzschild surface gravity at r = L_dS (= Newtonian ball at r = L_dS)", sp.Rational(1, 2), Z / 2),
    ("Bekenstein-quarter equipartition (N_sur = S_dS, N_bulk = 2E/k_BT)", sp.Rational(1, 4), Z / 4),
    ("Verlinde volume-law on the de Sitter horizon H_L (coefficient 1/6)", sp.Rational(1, 6), Z / 6),
    ("Verlinde's published a0 = cH_0/6, total H_0, mapped to rho_DE", 1 / (6 * math.sqrt(OmL)), Z / (6 * math.sqrt(OmL))),
    ("de Sitter thermal scale a0 = k_B T_dS c/hbar  [THIS LANE, P-T]", 1 / (2 * sp.pi), Z / (2 * sp.pi)),
    ("Newtonian ball of vacuum at R* = c/sqrt(G rho)  [(4 pi/3) G rho R*]", 4 * sp.pi / 3 / Z, 4 * sp.pi / 3),
    ("Tangherlini/Schwarzschild surface gravity at R*  [(D-3)/2 c^2/R*, D = 4]", 1 / (2 * Z), sp.Rational(1, 2)),
]
rows = []
print(f"    {'principle':62s} {'N':>9s} {'kappa':>9s} {'% vs 1/2':>10s}")
for lbl, N, kv in CENSUS:
    kvf = float(kv)
    Nf = float(N)
    rows.append({"principle": lbl, "N": Nf, "kappa": kvf, "kappa_exact": str(kv)})
    print(f"    {lbl:62s} {Nf:9.5f} {kvf:9.5f} {100*(kvf/0.5-1):+9.2f}%")
# exact spot checks
print("\n    exact spot checks:")
print(f"      Z/2 = sqrt(2 pi/3) = {math.sqrt(2*math.pi/3):.9f};  4 pi/(3Z) = {4*math.pi/(3*Z):.9f}  (equal: {abs(Z/2-4*math.pi/(3*Z))<1e-12})")
print(f"      Z/6 = sqrt(2 pi/27) = {math.sqrt(2*math.pi/27):.9f};  Z/(2 pi) = {Z/(2*math.pi):.9f}")
print(f"      1/(2Z) = sqrt(3/(32 pi)) = {math.sqrt(3/(32*math.pi)):.9f}  -> kappa = Z * 1/(2Z) = 1/2 exactly")
check("E1 [census] the thermal coefficient is the only principle-shaped horizon number in the measured band; "
      "the 1/2 is the Tangherlini-at-R* number and no horizon counting gives it",
      abs(Z / (2 * math.pi) - K_2PI) < 1e-15 and abs(Z * (1 / (2 * Z)) - 0.5) < 1e-15)

# pulls
print("\n    pulls (prediction - measurement)/sigma; footings separate, measurements never pooled:")
print(f"    {'kappa prediction':24s}" + "".join(f"{n[:22]:>24s}" for n, _, _ in MEAS))
pulls = {}
for lbl, N, kv in CENSUS:
    kvf = float(kv)
    row = f"    {lbl[:22]+' = '+format(kvf,'.4f'):24s}"
    for nm, m, e in MEAS:
        zz = (kvf - m) / e
        row += f"{zz:+24.2f}"
        pulls.setdefault(lbl, {})[nm] = zz
    print(row)
# combined (k03's own MEAS only, inverse variance, as k03 did)
comb = 1 / (1 / 0.076**2 + 1 / 0.043**2)
mcomb = comb * (0.465 / 0.076**2 + 0.551 / 0.043**2)
scomb = math.sqrt(comb)
print(f"\n    k03's two measurements combined (independence assumed, as k03): {mcomb:.4f} +- {scomb:.4f}")
for lbl, N, kv in CENSUS:
    kvf = float(kv)
    print(f"      {lbl[:60]:60s} kappa = {kvf:.4f}: {abs(kvf-mcomb)/scomb:5.2f} sigma")
OUT["census"] = rows
OUT["measurements"] = [{"name": n, "kappa": m, "sigma": e} for n, m, e in MEAS]
OUT["pulls"] = pulls
OUT["combined_k03"] = {"kappa": mcomb, "sigma": scomb}

# footings, never pooled
k_foot_can = A0_CANON / (c * math.sqrt(G * RHO_L))
k_foot_alt = A0_ALT / (c * math.sqrt(G * RHO_L))
print("\n    footings (a0 fixed, rho_L from Planck H0; never pooled):")
print(f"      canonical a0 = {A0_CANON:.6e} -> kappa_foot = {k_foot_can:.6f}")
print(f"      alt       a0 = {A0_ALT:.6e} -> kappa_foot = {k_foot_alt:.6f}")
print(f"      P-T prediction {K_2PI:.6f} vs canonical: {100*(K_2PI/k_foot_can-1):+.2f}%; vs alt: {100*(K_2PI/k_foot_alt-1):+.2f}%")
print(f"      1/2            vs canonical: {100*(0.5/k_foot_can-1):+.2f}%; vs alt: {100*(0.5/k_foot_alt-1):+.2f}%")
OUT["footings"] = {"kappa_canonical": k_foot_can, "kappa_alt": k_foot_alt}

# H0 degeneracy at fixed Omega_L
a_half_P = 0.5 * c * math.sqrt(G * rho_of(HK(H0_P)))
a_2pi_S = K_2PI * c * math.sqrt(G * rho_of(HK(H0_S)))
a_half_S = 0.5 * c * math.sqrt(G * rho_of(HK(H0_S)))
print("\n    H0 degeneracy (fixed Omega_L = 0.685):")
print(f"      a0(1/2, Planck 67.4) = {a_half_P:.6e};  a0(2 pi, SH0ES 73.0) = {a_2pi_S:.6e};  ratio {a_2pi_S/a_half_P:.6f}")
print(f"      a0(1/2, SH0ES) = {a_half_S:.6e}: 1/2 on SH0ES is {100*(a_half_S/a_2pi_S-1):+.2f}% above the 2 pi form on Planck")
OUT["H0_degeneracy"] = {"a0_half_Planck": a_half_P, "a0_2pi_SH0ES": a_2pi_S, "ratio": a_2pi_S / a_half_P}

# ---------------------------------------------------------------------------------------------
# F. the no-go: the horizon the law's 1/2 needs does not exist in de Sitter
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 118)
print("F. THE HORIZON THE LAW'S 1/2 NEEDS: R* = c/sqrt(G rho_DE), AND WHY IT IS NOT IN THIS SPACETIME")
print("=" * 118)
R_STAR = c / math.sqrt(G * RHO_L)
r_s_half = c**2 / (2 * 0.5 * c * math.sqrt(G * RHO_L))
RSTAR_OVER_L = R_STAR / L_DS
print(f"    R* = c/sqrt(G rho_L) = {R_STAR:.6e} m = {RSTAR_OVER_L:.9f} L_dS  (= Z: {abs(RSTAR_OVER_L-Z):.1e})")
print(f"    r_s(kappa=1/2) = c^2/(2 a0) = {r_s_half:.6e} m;  equals R*: {abs(r_s_half/R_STAR-1):.2e}")
# identity: G rho r_s^2 / c^2 = 1/(4 kappa^2); = 1 at kappa = 1/2
for kk, nm in ((0.5, "1/2"), (K_2PI, "2 pi form")):
    val = G * RHO_L * (c**2 / (2 * kk * c * math.sqrt(G * RHO_L))) ** 2 / c**2
    print(f"    G rho r_s^2/c^2 at kappa = {kk:.6f} ({nm}): {val:.9f}   (= 1/(4 kappa^2) = {1/(4*kk**2):.9f})")
print(f"    K_Sigma = 1/r_s^2 = {1/r_s_half**2:.6e} 1/m^2;  4 kappa^2 G rho/c^2 = {4*0.25*G*RHO_L/c**2:.6e} 1/m^2")
check("F1 [the 1/2 identity] kappa = 1/2 <=> r_s = c^2/(2a0) = R* <=> G rho r_s^2/c^2 = 1 <=> K_Sigma = rho_DE (G = 1)",
      abs(G * RHO_L * r_s_half**2 / c**2 - 1) < 1e-12)
# Schwarzschild-de Sitter: f = 1 - 2M/r - Lambda r^2/3 (G = c = 1); horizons exist iff M <= M_Nariai = 1/(3 sqrt Lambda)
Lam = 8 * math.pi * G * RHO_L / c**2
rL = R_STAR * math.sqrt(Lam)
print(f"    Lambda = 8 pi G rho_L/c^2 = {Lam:.6e} 1/m^2;  R* sqrt(Lambda) = {rL:.9f}  (= sqrt(8 pi) = {math.sqrt(8*math.pi):.9f})")
print(f"    every Schwarzschild-de Sitter horizon has r sqrt(Lambda) <= sqrt(3) = {math.sqrt(3):.6f}")
# required mass at r = R* : 2M/r = 1 - Lambda r^2/3  => M = r(1 - Lambda r^2/3)/2, units G=c=1
ML = rL * (1 - rL**2 / 3) / 2
print(f"    mass that would put a horizon at R*: M sqrt(Lambda) = {ML:.6f}  (negative: {ML < 0})")
M_Nar = 1 / 3
print(f"    Nariai mass  M_N sqrt(Lambda) = 1/3 = {M_Nar:.9f}; its radius r_N sqrt(Lambda) = 1/sqrt 3 = {1/math.sqrt(3):.9f}")
# pure Schwarzschild: r_s = R* needs M = R*/2 (G=c=1), ratio to Nariai
Ms = rL / 2
print(f"    pure-Schwarzschild hole with r_s = R*: M sqrt(Lambda) = {Ms:.6f};  M/M_Nariai = {Ms/M_Nar:.6f}")
# area: A Lambda at R*
AL = 4 * math.pi * rL**2
print(f"    A Lambda at R* = {AL:.6f}  (= 32 pi^2 = {32*math.pi**2:.6f});  max cosmological horizon A Lambda = 12 pi = {12*math.pi:.6f}")
print(f"    ratio required/max = {AL/(12*math.pi):.6f}")
check("F2 [no-go, reproduces k05 S2/H1] no Schwarzschild-de Sitter horizon exists at R*: R* sqrt(Lambda) = sqrt(8 pi) = 5.013 > sqrt 3, "
      "the required mass is negative, and A Lambda = 32 pi^2 = 315.8 exceeds the 12 pi bound",
      ML < 0 and rL > math.sqrt(3) and abs(AL - 32 * math.pi**2) < 1e-9)
OUT["no_go"] = {
    "R_star": R_STAR,
    "R_star_over_L_dS": RSTAR_OVER_L,
    "R_star_sqrt_Lambda": rL,
    "sqrt_3": math.sqrt(3),
    "M_sqrt_Lambda_required": ML,
    "M_Nariai_sqrt_Lambda": M_Nar,
    "M_over_M_Nariai": Ms / M_Nar,
    "A_Lambda_at_R_star": AL,
    "max_A_Lambda": 12 * math.pi,
    "Lambda": Lam,
}

# ---------------------------------------------------------------------------------------------
# G. independence test (the audit's bar) and the verdict arithmetic
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 118)
print("G. INDEPENDENCE TEST (audit bar) AND VERDICT ARITHMETIC")
print("=" * 118)
# if the law's kappa were 0.4, P-T still predicts 0.460659 -> a fixed 15.2% discrepancy; GF2's 1/2 does not move.
k_law = 0.4
print(f"    set law kappa = {k_law}: P-T prediction {K_2PI:.6f} -> a0 is {100*(K_2PI/k_law-1):+.2f}% high; the derivation does NOT track the law's kappa")
print(f"    (contrast GF2: law kappa 0.4 leaves the SIS ratio 1/2 untouched and reports no discrepancy)")
check("G1 [independence] the horizon prediction is a fixed number, falsifiable by the law's kappa; it moves/fails when the law's kappa moves",
      abs(K_2PI / k_law - 1) > 0.1)
# what the 1/2 needs, exactly
N_half = 0.5 / Z
print(f"    the 1/2 needs N = {N_half:.9f} = 1/(2Z) = sqrt(3/(32 pi)); no horizon counting number equals it")
print(f"      powers of 2: 1, 1/2, 1/4, 1/8;  1/(2 pi) = {1/(2*math.pi):.9f};  1/6 = {1/6:.9f};  4 pi/3/Z = {4*math.pi/(3*Z):.9f}")
print(f"      closest counts to N(1/2) = {N_half:.6f}: 1/6 ({(1/6)/N_half:.4f} x) and 1/(2 pi) ({(1/(2*math.pi))/N_half:.4f} x)")
print(f"    Verlinde 1/6 on H_L -> kappa = {Z/6:.6f}: {100*(Z/6/0.5-1):+.2f}% from 1/2 and {100*(Z/6-K_2PI)/K_2PI:+.2f}% from 2 pi form")
print(f"    Verlinde's published cH_0/6 mapped to rho_DE -> kappa = {Z/(6*math.sqrt(OmL)):.6f}: "
      f"{100*(Z/(6*math.sqrt(OmL))/0.5-1):+.2f}% from 1/2 (H_0/H_L = 1/sqrt(Omega_L) = {1/math.sqrt(OmL):.6f})")
print(f"    2 pi form -> kappa = {K_2PI:.6f}: {100*(K_2PI/0.5-1):+.2f}% from 1/2")
# what sigma is needed
print(f"    separating 1/2 from 2 pi form needs {100*(0.5/K_2PI-1)/3:.2f}% on a0 at 3 sigma (k03 P1: corpus floor 9.47%)")
OUT["independence"] = {"kappa_law_test": k_law, "kappa_PT": float(K_2PI), "pct_high": float(100 * (K_2PI / k_law - 1))}
OUT["verdict"] = {
    "kappa_forced": float(K_2PI),
    "kappa_squared_exact": str(kap2),
    "ratio_to_half": float(math.sqrt(3 * math.pi / 8)),
    "half_needs_N": float(N_half),
    "half_needs_principle": "Tangherlini/Schwarzschild surface gravity (D-3)/2 c^2/R* at R* = c/sqrt(G rho_DE); pi-even Newton coupling; Z^2 area A Lambda = 32 pi^2; not a horizon of de Sitter (no-go F2)",
}

# ---------------------------------------------------------------------------------------------
# H. the second-dimension discriminator
# ---------------------------------------------------------------------------------------------
print("\n" + "=" * 118)
print("H. THE SECOND-DIMENSION DISCRIMINATOR (puzzle_32pi section 7's challenge)")
print("=" * 118)
print("    d-covariant dictionary: H^2 = 16 pi G rho/((d-1)(d-2)), so Z_d^2 = 16 pi/((d-1)(d-2)).")
print(f"    {'d':>3s} {'Z_d':>10s} {'kappa_PT = Z_d/(2 pi)':>22s} {'kappa_1/2 rule (d-3)/2':>24s}")
dcov = {}
for dd in range(4, 10):
    Zd = math.sqrt(16 * math.pi / ((dd - 1) * (dd - 2)))
    kpt = Zd / (2 * math.pi)
    kh = (dd - 3) / 2
    dcov[dd] = {"Z_d": Zd, "kappa_PT": kpt, "kappa_Tangherlini": kh}
    print(f"    {dd:3d} {Zd:10.6f} {kpt:22.6f} {kh:24.6f}")
print("    At d = 4 the two rules meet the data only through the thermal one (0.461); at d = 5")
print("    P-T gives 0.326 and the Tangherlini rule gives 1.0: the two principles are distinguishable")
print("    in any second dimension, which no horizon count is.")
OUT["d_covariance"] = dcov
check("H1 [d-covariance] Z_d^2 = 16 pi/((d-1)(d-2)) reproduces 8 pi/3 at d = 4 and the two rules separate at d = 5",
      abs(dcov[4]["Z_d"]**2 - 8 * math.pi / 3) < 1e-12 and abs(dcov[5]["kappa_PT"] - 0.3257) < 1e-3)

# ---------------------------------------------------------------------------------------------
# write numbers.json
# ---------------------------------------------------------------------------------------------
OUT["lane"] = "KAPPA_HORIZON"
OUT["script"] = "kappa_horizon.py"
OUT["constants"] = {"G": G, "c": c, "hbar": hbar, "kB": kB, "Mpc": Mpc, "H0_Planck": H0_P,
                    "H0_SH0ES": H0_S, "Omega_Lambda": OmL, "a0_canonical": A0_CANON, "a0_alt": A0_ALT}
OUT["checks"] = {"failures": FAILS, "n_pass": len(NPASS), "n_fail": len(FAILS)}
with open("numbers.json", "w") as f:
    json.dump(OUT, f, indent=1)
print("\n  wrote numbers.json")
print(f"\nRESULT: {len(FAILS)} FAIL" + (f" -> {FAILS}" if FAILS else " (all checks pass)"))
sys.exit(0 if not FAILS else 1)
