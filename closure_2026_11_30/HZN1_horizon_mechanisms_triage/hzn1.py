#!/usr/bin/env python3
"""HZN1: coefficient (G1) and a0(z) slope (G2) of published horizon / entropic / inertia mechanisms for a0,
on the record's cosmology. Criteria: CRITERIA.md (frozen before this script). numpy + sympy only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, math, sys
import numpy as np
import sympy as sp

G = 6.674e-11; C = 2.99792458e8; MPC = 3.0857e22
H0KMS = 67.4; OL = 0.685; OM = 1.0 - OL
H0 = H0KMS * 1e3 / MPC
RHO_C = 3 * H0 ** 2 / (8 * math.pi * G); RHO_DE = OL * RHO_C
HL = H0 * math.sqrt(OL)
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KMEAS, KSIG = 0.417, 0.095          # CFG493 combined, rho_DE definition
FLOOR = 0.0947                      # k03 P1 BTFR mass-budget floor
UNIT_DE = C * math.sqrt(G * RHO_DE); UNIT_CR = C * math.sqrt(G * RHO_C)
FAIL = []
def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}  ({detail})")
    if not ok: FAIL.append(name)

def E(z): return np.sqrt(OM * (1 + z) ** 3 + OL)

# --- future event horizon (proper length) at redshift z
def R_e_future(z):
    # R_e = a(t) * c * int_t^inf dt'/a = (1/(1+z)) * c * int_{a}^{inf} da'/(a'^2 H(a'))
    a = 1.0 / (1 + z)
    x = np.linspace(math.log(a), math.log(a) + 40.0, 400001)   # ln a'
    ap = np.exp(x); Ha = H0 * np.sqrt(OM * ap ** -3 + OL)
    f = C / (ap * Ha)          # da'/(a'^2 H) = d ln a' /(a' H)
    integral = np.trapz(f, x)
    integral += C / (ap[-1] * HL)   # tail in pure de Sitter: int c dlna/(a HL) = c/(a HL)
    return a * integral

# --- CSA1's MUSE weights, copied (csa1_late.py lines 121-125)
MZ = np.array([0.502, 0.824, 1.046, 1.274]); MA = np.array([1.99, 2.200, 2.572, 2.71]); ME = np.array([0.086, 0.105, 0.112, 0.136])
MT = np.array([0.0, 0.005, 0.005, 0.0]); MS = np.sqrt((ME / MA) ** 2 + (MT / MA) ** 2); MUSE, MSIG = 0.4262, 0.0806
MSA, MSASIG = -1.42, 0.74
def wslope(z, y, s):
    w = 1 / s ** 2; S, Sx, Sy, Sxx, Sxy = w.sum(), (w * z).sum(), (w * y).sum(), (w * z * z).sum(), (w * z * y).sum()
    return (S * Sxy - Sx * Sy) / (S * Sxx - Sx * Sx)
SCAL = {
    "flat (sqrt rho_DE, Lambda)": lambda z: np.zeros_like(z),
    "c H(z)": lambda z: np.log(E(z)),
    "1/R_e(z)": lambda z: -np.log(np.array([R_e_future(x) for x in np.atleast_1d(z)]) / R_e_future(0.0)),
}
def slope(name): return float(wslope(MZ, SCAL[name](MZ), MS))

print("=" * 100); print("HZN1 known answers"); print("=" * 100)
k_gh = math.sqrt(8 * math.pi / 3) / (2 * math.pi)
check("KA1 kappa_GH = sqrt(8pi/3)/(2pi) = 0.460659", abs(k_gh - 0.460659) < 1e-6, f"{k_gh:.7f}")
a_ch2pi = C * H0 / (2 * math.pi); a_ch2pi_b = C * (67.4 * 1000 / 3.0857e22) / (2 * math.pi)
check("KA2 a0 = c H0/(2pi) at H0 67.4", abs(a_ch2pi / a_ch2pi_b - 1) < 1e-12, f"{a_ch2pi:.5e} m/s^2")
a_can = 0.5 * UNIT_DE; a_alt = C * H0 / math.sqrt(32 * math.pi / 3)
check("KA3 canonical footing reproduced to 0.1%", abs(a_can / FOOT['canonical'] - 1) < 1e-3, f"{a_can:.5e} vs 9.3603e-11")
check("KA3 alt footing reproduced to 0.1%", abs(a_alt / FOOT['alt'] - 1) < 1e-3, f"{a_alt:.5e} vs 1.1312e-10")
s0 = slope("flat (sqrt rho_DE, Lambda)")
check("KA4 CSA1 Lambda row: slope 0, pull 5.29", abs(s0) < 1e-12 and abs((MUSE - s0) / MSIG - 5.29) < 0.01, f"pull {(MUSE - s0) / MSIG:.3f}")
re0 = R_e_future(0.0) / (C / H0)
ratios = {z: R_e_future(0.0) / R_e_future(z) for z in (0.5, 1.0, 2.0)}
ok5 = abs(re0 - 1.15) < 0.03 and all(abs(ratios[z] - t) < 0.03 for z, t in ((0.5, 1.09), (1.0, 1.20), (2.0, 1.47)))
check("KA5 event horizon: R_e(0) ~ 1.15 c/H0 and a0 ratios 1.09/1.20/1.47", ok5,
      f"R_e(0) = {re0:.4f} c/H0; ratios {ratios[0.5]:.3f} / {ratios[1.0]:.3f} / {ratios[2.0]:.3f}")
a_ceg = 1.05 * C * HL / 6
check("KA6 CEG a0~ within 10% of Hossenfelder-Mistele 0.96e-10", abs(a_ceg / 0.96e-10 - 1) < 0.10, f"{a_ceg:.4e}")

# sympy: the kappa identities used below
H, g, cc, OLs = sp.symbols("H G c Omega_L", positive=True)
rho_de = OLs * 3 * H ** 2 / (8 * sp.pi * g)
kap = lambda expr: sp.simplify(expr / (cc * sp.sqrt(g * rho_de)))
SYM = {"cH_L/2pi": kap(cc * H * sp.sqrt(OLs) / (2 * sp.pi)), "cH_L/6": kap(cc * H * sp.sqrt(OLs) / 6),
       "cH0/6": kap(cc * H / 6), "2cH_L": kap(2 * cc * H * sp.sqrt(OLs)), "cH0": kap(cc * H)}
for k_, v in SYM.items(): print(f"  sympy kappa_can[{k_}] = {sp.nsimplify(v)}  = {float(v.subs(OLs, OL)):.6f}")
check("sympy: kappa_can(cH_L/2pi) equals KA1", abs(float(SYM['cH_L/2pi']) - k_gh) < 1e-12, "")

print("=" * 100); print("G1 coefficients"); print("=" * 100)
THETA_MC = 2.7e26
MECH = {
    "H1a Verlinde 2016 as printed (cH0/6)": C * H0 / 6,
    "H1b Verlinde 2016 sec 8.2 (cH_L/6)": C * HL / 6,
    "H2 covariant EG + Verlinde-matching (1.05 cH_L/6)": 1.05 * C * HL / 6,
    "H3a Milgrom 1999 eqs 8-9 (2 cH_L)": 2 * C * HL,
    "H3b Milgrom 1999 eqs 10-11 (cH_L)": C * HL,
    "H4a Gibbons-Hawking reduced wavelength (cH_L/2pi)": C * HL / (2 * math.pi),
    "H4b coincidence (cH0/2pi)": C * H0 / (2 * math.pi),
    "H5 MiHsC record H0 (2c^2/Theta = cH0)": C * H0,
    "H5' MiHsC paper's Theta 2.7e26 m": 2 * C ** 2 / THETA_MC,
    "H6 Brodie 2026 (cH0/6)": C * H0 / 6,
}
lo, hi = KMEAS - 2 * KSIG, KMEAS + 2 * KSIG
G1 = {}
print(f"  measured kappa band (2 sigma): [{lo:.3f}, {hi:.3f}]")
for name, a in MECH.items():
    kc, ka = a / UNIT_DE, a / UNIT_CR
    rc, ra = a / FOOT["canonical"], a / FOOT["alt"]
    word = "PASSES" if lo <= kc <= hi else "FAILS"
    G1[name] = dict(a0=a, kappa_can=kc, kappa_alt=ka, ratio_can=rc, ratio_alt=ra, pull_meas=(kc - KMEAS) / KSIG,
                    canonical_word="MATCHES" if abs(rc - 1) <= FLOOR else "DIFFERS",
                    alt_word="MATCHES" if abs(ra - 1) <= FLOOR else "DIFFERS", G1=word)
    print(f"  {name:52s} a0 {a:.4e}  kappa_can {kc:.4f}  kappa_alt {ka:.4f}  /a0_can {rc:.3f} ({G1[name]['canonical_word']})"
          f"  /a0_alt {ra:.3f} ({G1[name]['alt_word']})  meas pull {G1[name]['pull_meas']:+.2f}  G1 {word}")

print("=" * 100); print("G2 a0(z) slopes on CSA1's MUSE weights"); print("=" * 100)
G2 = {}
for name in SCAL:
    s = slope(name); p = (MUSE - s) / MSIG
    G2[name] = dict(slope=s, muse_pull=p, word=("PASSES" if abs(p) <= 2 else "FAILS") + " [FRAGILE: MDZ1's brackets span both words]",
                    msa_pull_reported=(MSA - s) / MSASIG)
    print(f"  {name:28s} slope {s:+.4f}  MUSE pull {p:+.3f}  -> {G2[name]['word']}   (MSA1 pull {G2[name]['msa_pull_reported']:+.2f}, reported)")

print("=" * 100); print("wrong twins"); print("=" * 100)
d = abs(slope("c H(z)") - slope("flat (sqrt rho_DE, Lambda)"))
check("MT1 bites: H(z) in place of sqrt(rho_DE(z)) moves the slope by > 2 x 0.0806", d > 2 * MSIG, f"shift {d:.4f}")
k_mt2 = (C * HL) / UNIT_DE
check("MT2 bites: 2pi dropped moves kappa by > x6 from KA1", k_mt2 / k_gh > 6, f"{k_mt2:.4f} vs {k_gh:.4f}")
k_mt3 = (C * HL) / UNIT_DE; k_h3a = 2 * C * HL / UNIT_DE
check("MT3 bites: Milgrom factor 2 dropped halves kappa", abs(k_mt3 / k_h3a - 0.5) < 1e-12, f"{k_mt3:.4f} vs {k_h3a:.4f}")

out = dict(inputs=dict(H0=H0KMS, Omega_L=OL, footings=FOOT, kappa_meas=[KMEAS, KSIG], muse=[MUSE, MSIG], msa=[MSA, MSASIG]),
           G1=G1, G2=G2, event_horizon=dict(R_e0_over_cH0=re0, ratios={str(k): v for k, v in ratios.items()}),
           known_answer_and_twin_failures=FAIL)
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "hzn1.json", "w"), indent=1)
print("failures:", FAIL if FAIL else "none")
sys.exit(1 if FAIL else 0)
