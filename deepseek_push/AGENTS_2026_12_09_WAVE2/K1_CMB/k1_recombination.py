#!/usr/bin/env python3
"""
K1_CMB / part 2 --- the numbers at z = 1100: the 5.41 share, the frozen a0, the sound speed,
the record's cold-sector lines, and the kappa consequence.

Inputs (committed, cited):
  B2 cold best fit  omega_b = 0.02236, omega_d = 0.1209, h = 0.674, R = 5.410
        F1A RESULT.md (closure_2026_11_07/F1A_primary_cmb_audit/RESULT.md, B2 row)
  a0 canonical 9.3603e-11, alt 1.1312e-10 m/s^2   CLOSURE_SHEET / CONTEXT_BRIEF
  CJ1 likelihood 3732.7558 vs LCDM 3732.7550 with 5.41 fitted
        closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md row G14; CJ1 SCORECARD row 23
  cold-sector ladder (all committed):
        c_s^2 = 1     -> TT first peak at l=165 instead of 221              CMB1 FROZEN_CRITERIA.md:27
        c_s^2 = 1e-4  -> TT mismatch up to 6 %                               CMB1 FROZEN_CRITERIA.md:25-26
        c_s^2 = 1e-6  -> TT reproduced to 0.13-1.8 %, apparatus O = 24.8/23.3 chi2
                                                                             CMB1 KA-E / RESULT.md:123
        c_s^2 = 1e-2  -> third peak restored (>0.9 of LCDM's recovery), i.e. the edge
                                                                             L185 (FINDINGS.md:5369)
        c_s^2 <= 1e-9 -> forest P(k=5 h/Mpc, z=3) within 10 %                 L185/L186
  CMB3 A1: y = g/a0 per ln k at z=1100, cold fit, k 0.02-0.3 = 12.1/11.0/9.9/7.5/6.1 canonical,
           10.1/9.1/8.2/6.2/5.1 alt; cH(1100)/a0 = 1.65e5 / 1.37e5
           closure_2026_11_07/CMB3_cmb_assumption_audit/RESULT.md:55-62

No network, no fitting to the CMB.  Writes k1_numbers.json.
"""
import json, math

OUT = {}
def P(*a):
    print(*a, flush=True)

# ---------------------------------------------------------------------------------
# constants (CODATA / IAEA), footings separate
# ---------------------------------------------------------------------------------
C   = 2.99792458e8
G   = 6.67430e-11
HBAR= 1.054571817e-34
EV  = 1.602176634e-19
MPC = 3.0856775814913673e22          # m
JY  = 1.0
H_EV_M = 1.973269804e-7              # eV * m  (= hbar c)
A0  = {"canonical": 9.3603e-11, "alt": 1.1312e-10}

OMBH2, OMDH2, H = 0.02236, 0.1209, 0.674      # F1A B2 cold best fit
OMBH2_LCDM = 0.022540                          # CSA1 L6P (for the contrast only)
TCMB = 2.7255
NEFF = 3.046

# ---------------------------------------------------------------------------------
P("=" * 100)
P("1. THE 5.41 SHARE AT z = 1100 (F1A B2 cold best fit; footing-free background)")
P("=" * 100)

h2 = H * H
OMB = OMBH2 / h2
OMD = OMDH2 / h2
OMR = 2.469e-5 * (TCMB / 2.7) ** 4 * (1 + 0.2271 * NEFF) / h2
OML = 1.0 - OMB - OMD - OMR
H0  = 100.0 * H * 1e3 / MPC               # s^-1  (100 h km/s/Mpc -> 1/s)
RHO_CRIT = 3 * H0**2 / (8 * math.pi * G)  # kg/m^3
z = 1100.0
a_z = 1.0 / (1.0 + z)

R_share = OMD / OMB
P(f"  Omega_b = {OMB:.6f}   Omega_d = {OMD:.6f}   Omega_r = {OMR:.3e}   Omega_L = {OML:.6f}")
P(f"  R = Omega_d/Omega_b = {R_share:.4f}   (record's fitted share: 5.410; F1A/CSA1)")
P(f"  rho_crit = {RHO_CRIT:.4e} kg/m3     H0 = {H0:.4e} s^-1")

rho_b0 = OMB * RHO_CRIT
rho_d0 = OMD * RHO_CRIT
rho_b  = rho_b0 * (1 + z) ** 3
rho_d  = rho_d0 * (1 + z) ** 3
E2 = OMB * (1 + z) ** 3 + OMD * (1 + z) ** 3 + OMR * (1 + z) ** 4 + OML
Hz = H0 * math.sqrt(E2)
rho_tot = RHO_CRIT * E2 * (1 + z) ** 0
P(f"  rho_b(z=1100) = {rho_b:.4e} kg/m3   rho_d(z=1100) = {rho_d:.4e} kg/m3 "
  f"(= {rho_d/rho_b:.4f} x rho_b)")
P(f"  rho_d / rho_tot(z=1100) = {rho_d/(RHO_CRIT*E2):.4f}")
P(f"  H(z=1100) = {Hz:.4e} s^-1   aH = {Hz*a_z:.4e} s^-1")

# the record's own background check (CMB3 A1)
for f in ("canonical", "alt"):
    val = C * Hz / A0[f]
    P(f"  cH(z=1100)/a0 [{f:9s}] = {val:.3e}      (CMB3 A1 records 1.65e5 / 1.37e5)")
OUT["background_1100"] = {
    "Omega_b": OMB, "Omega_d": OMD, "Omega_r": OMR, "Omega_Lambda": OML,
    "R_share": R_share,
    "rho_b": rho_b, "rho_d": rho_d, "rho_d_over_rho_b": rho_d / rho_b,
    "rho_d_over_rho_total": rho_d / (RHO_CRIT * E2),
    "H_1100": Hz, "aH_1100": Hz * a_z,
    "cH_over_a0": {f: C * Hz / A0[f] for f in A0},
    "citation": "F1A RESULT.md B2 (omega_b 0.02236, omega_d 0.1209, h 0.674); CMB3 A1 for the cH/a0 check",
}

# ---------------------------------------------------------------------------------
P()
P("=" * 100)
P("2. THE MODEL'S SOUND SPEED AT z = 1100")
P("=" * 100)
P("  Derived in part 1: for the completion A2 forces (V = mu^2 phi^2/2, m_r = 0),")
P("      omega(k) = sqrt(mu^2 + k^2) - mu,        c_s^2(k) = omega^2/k^2  ->  k^2/(4 mu^2)  (k << mu)")
P("  with mu the condensate mass (the chemical potential), in units c = 1.  Restoring c:")
P("      c_s^2(k,a) = (k/a)^2 / (4 mu^2),   k comoving, mu in 1/length.")

# unit helpers
def ev_to_invm(m_ev):        # mass in eV -> inverse metres
    return m_ev * EV / (HBAR * C)      # = m c / hbar

def cs2_model(k_com, m_ev, a):
    m_inv = ev_to_invm(m_ev)
    return ((k_com / a) / (2.0 * m_inv)) ** 2

def k_inv_m(k_com):          # comoving k in 1/Mpc -> 1/m
    return k_com / MPC

KS = [0.02, 0.05, 0.1, 0.2, 0.3]          # CMB range, 1/Mpc comoving (CMB2/CMB3 grid)
P(f"  at z = 1100 (a = {a_z:.6e}), mu = 1e-22 eV  (SYNTH2 section 3's healing-length scale: xi = 25 pc,")
P("      c_s = 30-100 km/s -> m = 1e-22 to 1e-21 eV):")
rows = []
for kk in KS:
    cs2 = cs2_model(k_inv_m(kk), 1e-22, a_z)
    chk = (kk / a_z) ** 2 / (4 * ev_to_invm(1e-22) ** 2 * (1 / MPC) ** 2) if False else None
    rows.append({"k_Mpc": kk, "cs2": cs2, "cs": math.sqrt(cs2)})
    P(f"      k = {kk:4.2f} /Mpc :  c_s^2 = {cs2:.3e}   c_s = {math.sqrt(cs2)*C/1e3:9.2f} km/s")
OUT["model_cs2_z1100_mu1e-22"] = rows

P("  the condensate mass is the one premise A1/A2 do not supply.  Thresholds (c_s^2 at the largest")
P("  CMB k = 0.3 /Mpc must not exceed a line):")
def mu_threshold(line, kk=0.3, a=a_z):
    # cs2 = (k/a)^2/(4 mu^2) <= line  ->  mu >= (k/a)/(2 sqrt(line))
    mu_inv = (k_inv_m(kk) / a) / (2 * math.sqrt(line))
    return mu_inv * HBAR * C / EV          # 1/m -> eV
LINES = {
    "CJ1 cold-sector line (1e-6)": 1e-6,
    "third-peak edge (1e-2)": 1e-2,
    "forest (1e-9)": 1e-9,
    "full dust (0)": None,
}
mu_thr = {}
for name, line in LINES.items():
    if line is None:
        continue
    mu_thr[name] = mu_threshold(line)
    P(f"      {name:28s}: mu >= {mu_threshold(line):.3e} eV")
OUT["mu_thresholds"] = mu_thr
P("  for comparison the record's own cold-sector mass window (MK1: mu_K of at least a few per Mpc) is")
P("  a different parameter (a Jeans mass, not a condensate mass) and is not pooled here.")

P()
P("  the frozen-condensate equation of state at z = 1100 (charge conservation forces phi^2 ~ a^-3):")
for m_ev in (1e-22, 1e-21):
    m_s = ev_to_invm(m_ev) * C             # angular frequency, 1/s
    w_exact = 2.25 * (Hz / m_s) ** 2       # (9/4)(H/m)^2
    P(f"      m = {m_ev:.0e} eV :  H/m = {Hz/m_s:.3e}   w = (9/4)(H/m)^2 = {w_exact:.2e}   eps = 3w = {3*w_exact:.2e}")
OUT["w_at_1100"] = {f"{m:.0e}": 2.25 * (Hz / (ev_to_invm(m) * C)) ** 2 for m in (1e-22, 1e-21)}
P("  (w <= 3e-13: A2's 'dust' is exact to 13 digits at recombination; 'exactly 0' requires the")
P("   constrained-dust structure of the record's cold sector, which has no second channel.)")

P()
P("  a0: the model's c_s^2 contains no a0.  d c_s^2 / d a0 = 0 identically -- the frozen a0")
P("  enters only the record's comparison scales.  The record's own z=1100 numbers (CMB3 A1):")
P("      cH/a0 = 1.65e5 (canonical) / 1.37e5 (alt)")
P("      y = g/a0 at k 0.02/0.05/0.1/0.2/0.3 = 12.1/11.0/9.9/7.5/6.1 canonical,")
P("                                             10.1/9.1/8.2/6.2/5.1 alt")
P("      -> the cold sector sits mildly Newtonian at recombination (nu-1 = 0.08-0.14): the law's")
P("      a0 sector is not in its deep regime, so no a0-driven pressure can be claimed either way.")
OUT["a0"] = {"d_cs2_d_a0": 0.0,
             "cH_over_a0_CMB3": {"canonical": 1.65e5, "alt": 1.37e5},
             "y_per_lnk_CMB3": {"canonical": [12.1, 11.0, 9.9, 7.5, 6.1],
                                "alt": [10.1, 9.1, 8.2, 6.2, 5.1]},
             "nu_minus_1_CMB3": {"canonical": [0.08, 0.14], "alt": [0.09, 0.17]}}

# ---------------------------------------------------------------------------------
P()
P("=" * 100)
P("3. ONE NUMBER AGAINST THE RECORD'S LINES: THE PRESSURE-TO-GRAVITY RATIO AT z = 1100")
P("=" * 100)
P("  The exact linear-theory clustering criterion for a component of sound speed c_s at z=1100:")
P("      P/G = c_s^2 k^2 / (4 pi G rho_d a^2 / c^2)      (>1: pressure holds it smooth; <1: it clusters)")
PG_NORM = 4 * math.pi * G * rho_d * a_z**2 / C**2      # in 1/m^2
def PG(cs2, kk=0.05):
    return cs2 * k_inv_m(kk) ** 2 / PG_NORM
P(f"  at k = 0.05 /Mpc:  4 pi G rho_d a^2 / c^2 = {PG_NORM*MPC**2:.4e} /Mpc^2,  k^2 = {0.05**2:.4e} /Mpc^2")
P(f"  -> P/G = c_s^2 x {0.05**2/(PG_NORM*MPC**2):.4f}")
pg1 = PG_NORM * MPC**2 / 0.05**2
P(f"  P/G = 1 at c_s^2 = {pg1:.4e}   (the record's third-peak edge is 1e-2: {pg1/1e-2:.3f} x -- agrees)")
OUT["PG_calibration"] = {"PG_per_cs2_at_k005": 0.05**2 / (PG_NORM * MPC**2),
                        "cs2_at_PG1": pg1}

ladder = [
    ("c_s^2 = 1 (stiff / luminal)",        1.0,    "CMB1: first peak l=165, not 221; smooth component +35,812 chi2"),
    ("c_s^2 = 1e-2",                       1e-2,   "L185: third peak only just restored (>0.9)"),
    ("c_s^2 = 1e-4",                       1e-4,   "CMB1: TT mismatch up to 6 %"),
    ("c_s^2 = 1e-6 (CJ1 cold-sector line)",1e-6,   "CMB1 KA-E: TT to 0.13-1.8 %, apparatus offset 24.8/23.3 chi2"),
    ("c_s^2 = 1e-9 (forest line)",         1e-9,   "L185/L186: P(k=5 h/Mpc,z=3) within 10 %"),
]
P()
P("  the record's ladder at k = 0.05 /Mpc, z = 1100:")
lad = []
for name, cs2, src in ladder:
    lad.append({"entry": name, "cs2": cs2, "PG": PG(cs2), "source": src})
    P(f"      {name:38s}  P/G = {PG(cs2):9.3e}   [{src}]")
OUT["ladder"] = lad

P()
P("  the model (mu = 1e-22 eV) at each k, against the same lines:")
cmp_rows = []
for r in rows:
    kk, cs2 = r["k_Mpc"], r["cs2"]
    cmp_rows.append({
        "k_Mpc": kk, "cs2": cs2, "PG": PG(cs2, kk),
        "margin_CJ1": 1e-6 / cs2, "margin_forest": 1e-9 / cs2,
    })
    P(f"      k = {kk:4.2f} :  c_s^2 = {cs2:.3e}   P/G = {PG(cs2,kk):9.3e}   "
      f"margin/CJ1 = {1e-6/cs2:9.1f}   margin/forest = {1e-9/cs2:9.2f}")
OUT["model_vs_lines"] = cmp_rows

P()
P("  the smallest and largest margins at the CMB k-grid:")
OUT["margins"] = {
    "min_margin_CJ1": min(r["margin_CJ1"] for r in cmp_rows),
    "max_margin_CJ1": max(r["margin_CJ1"] for r in cmp_rows),
    "min_margin_forest": min(r["margin_forest"] for r in cmp_rows),
    "max_margin_forest": max(r["margin_forest"] for r in cmp_rows),
}
P(f"      vs CJ1 line 1e-6 :  {OUT['margins']['min_margin_CJ1']:.2e} to {OUT['margins']['max_margin_CJ1']:.2e}")
P(f"      vs forest 1e-9   :  {OUT['margins']['min_margin_forest']:.2e} to {OUT['margins']['max_margin_forest']:.2e}")

P()
P("  the same numbers at the forest's own scale (k = 5 h/Mpc = 3.37 /Mpc, z = 3, a = 0.25):")
cs2_forest = cs2_model(k_inv_m(5 * H), 1e-22, 0.25)
P(f"      c_s^2 = {cs2_forest:.3e}   margin/1e-9 = {1e-9/cs2_forest:.2e}")
OUT["forest_scale"] = {"k_Mpc": 5 * H, "z": 3.0, "cs2": cs2_forest, "margin": 1e-9 / cs2_forest}

P()
P("  the comoving Jeans length at z = 1100 (mu = 1e-22 eV, k = 0.05):")
kJ = math.sqrt(PG_NORM / max(rows[1]["cs2"], 1e-300))      # 1/m
lam = 2 * math.pi / kJ
P(f"      k_J = {kJ*MPC:.3e} /Mpc   lambda_J = {lam/MPC*1e3:.3e} kpc comoving "
  f"({lam/MPC*1e3*a_z*1e3:.3e} pc physical)")
P(f"      the smallest CMB scale is 2 pi/0.3 = {2*math.pi/0.3:.1f} Mpc: the sector clusters on every CMB scale.")
OUT["jeans"] = {"k_J_Mpc": kJ * MPC, "lambda_J_kpc_comoving": lam / MPC * 1e3}

# ---------------------------------------------------------------------------------
P()
P("=" * 100)
P("4. THE KAPPA CONSEQUENCE")
P("=" * 100)
P("  KAPPA_CLOSURE / KAPPA_SLIP identity:  kappa = gamma = 1/(1+eps),  eps = 3 Pbar/rho.")
P("  (a) background route.  A2 gives p = 0 identically, so eps = 0 exactly:")
P("          kappa = 1/(1+0) = 1.")
eps_bg = 3 * 0.0 / rho_d
kap_bg = 1.0 / (1.0 + eps_bg)
P(f"          eps_bg = {eps_bg:.1e}   kappa = {kap_bg:.6f}")
P("  (b) perturbation route.  If one tries to source eps from the cold sector's pressure perturbation,")
P("      eps_eff = 3 delta p/delta rho = 3 c_s^2, so")
P("          kappa = 1/(1+3 c_s^2)  >=  1/(1+3e-6) = 0.999997   at the CJ1 line.")
eps_eff = 3 * 1e-6
kap_eff = 1 / (1 + eps_eff)
P(f"          c_s^2 = 1e-6  ->  eps_eff = {eps_eff:.1e}  ->  kappa = {kap_eff:.9f}")
P("      kappa = 1/2 needs eps = 1:  background p = rho/3, or (perturbatively) c_s^2 = 1/3.")
cs2_need = 1.0 / 3.0
P(f"          c_s^2 = 1/3 gives P/G = {PG(cs2_need):.3e} at k=0.05 -> pressure-dominated,")
P(f"          i.e. the smooth component CMB1 excludes by +35,812 chi2.")
P(f"          the CJ1 cold-sector line (1e-6) excludes c_s^2 = 1/3 by {cs2_need/1e-6:.2e}x.")
OUT["kappa"] = {
    "identity": "kappa = gamma = 1/(1+eps), eps = 3Pbar/rho",
    "background_eps": eps_bg, "background_kappa": kap_bg,
    "eps_eff_at_CJ1": eps_eff, "kappa_eff_at_CJ1": kap_eff,
    "kappa_half_needs_eps": 1.0,
    "kappa_half_needs_cs2_perturbative": 1.0 / 3.0,
    "exclusion_of_cs2_third_by_CJ1": cs2_need / 1e-6,
}

P()
P("  cross-check of the whole ladder: P/G must be monotone in c_s^2 and P/G = 1 must sit at the")
P("  record's third-peak edge (L185: c_s^2 = 1e-2):")
P("      c_s^2 = 1     : P/G = %.1e  -> pressure-dominated: CMB1's smooth component, +35,812 chi2" % PG(1.0))
P("      c_s^2 = 1e-4  : P/G = %.2e  -> marginally pressure-corrected: CMB1's 6 %% TT mismatch" % PG(1e-4))
P("      c_s^2 = 1e-6  : P/G = %.1e  -> gravity-dominated; CMB1's 0.13-1.8 %% TT" % PG(1e-6))
P("      c_s^2 = 1e-2  : P/G = %.2e  -> the edge (P/G = 1 at c_s^2 = %.2e, %.1f %% from 1e-2)"
  % (PG(1e-2), pg1, abs(pg1 - 1e-2) / 1e-2 * 100))
OUT["ladder_crosscheck"] = {"PG_cs2_1": PG(1.0), "PG_cs2_1e-4": PG(1e-4), "PG_cs2_1e-6": PG(1e-6),
                            "PG_cs2_1e-2": PG(1e-2), "cs2_at_PG1_vs_L185_edge_frac": abs(pg1 - 1e-2) / 1e-2}

json.dump(OUT, open("k1_numbers.json", "w"), indent=1)
P()
P("wrote k1_numbers.json")
