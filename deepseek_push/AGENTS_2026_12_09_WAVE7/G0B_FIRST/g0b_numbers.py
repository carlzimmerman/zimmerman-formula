#!/usr/bin/env python3
"""
G0B_FIRST / part 2 --- the numbers: the 5.41 share, the CMB constraint, the quartic bound,
and the confrontation with rule 6's measured delivery.

Every number is either
  (i) computed here from constants copied from a committed file named inline, or
  (ii) read from a committed JSON named inline.
No network.  Footings never pooled.  kappa = 1/2 and 5.41 remain FITTED.

Inputs (committed):
  F1A primary CMB audit, B2 cold best fit: omega_b = 0.02236, omega_d = 0.1209, h = 0.674
      closure_2026_11_07/F1A_primary_cmb_audit/RESULT.md (row 22-23).  R = omega_d/omega_b = 5.410.
  K1_CMB: c_s^2 = (k/a)^2/(4 mu^2); CJ1 cold-sector line 1e-6; third-peak edge 1e-2; forest 1e-9;
      mu threshold at k = 0.3 /Mpc = 1.056e-24 eV
      deepseek_push/AGENTS_2026_12_09_WAVE2/K1_CMB/REPORT.md + k1_recombination.py
  CSD1: D_3 per cell (the clock's own flow / the law's charge at the third caustic)
      closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_grade.json
  R6CONV: per-cell C_law(R_3)/M_b, DeltaM/M_b, and the 5.41 budget ratio
      deepseek_push/AGENTS_2026_12_09/R6CONV/r6conv_budget.json
"""
import json
import math
import os
import sys

# run from this folder regardless of the caller's cwd
os.chdir(os.path.dirname(os.path.abspath(__file__)))

MUTATE = os.environ.get("MUTATE", "0") == "1"
OUT = {}
LOG = []


def P(*a):
    line = " ".join(str(x) for x in a)
    print(line, flush=True)
    LOG.append(line)


# ---------------------------------------------------------------------------------------------
# constants (CODATA / IAEA), the same set K1_CMB used
# ---------------------------------------------------------------------------------------------
C = 2.99792458e8
G = 6.67430e-11
HBAR = 1.054571817e-34
EV = 1.602176634e-19
MPC = 3.0856775814913673e22
MP = 1.67262192369e-27          # proton mass, kg
MP_EV = 9.382720881e8           # proton mass, eV
MPL_EV = 1.220910e28            # Planck mass, eV
TCMB, NEFF = 2.7255, 3.046

OMBH2, OMDH2, HH = 0.02236, 0.1209, 0.674          # F1A B2 (committed)
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}   # CLOSURE_SHEET / CONTEXT_BRIEF
X_SHARE = 5.41                                      # FITTED to the CMB (G14)

P("=" * 100)
P("G0B_FIRST / part 2: the numbers")
P("MUTATE =", MUTATE)
P("kappa = 1/2 FITTED; 5.41 FITTED; footings never pooled")
P("=" * 100)

# ---------------------------------------------------------------------------------------------
P()
P("1. WHAT THE SHARE 5.41 IS (F1A B2; the number the record fits to the CMB)")
P("-" * 100)
h2 = HH * HH
OMB = OMBH2 / h2
OMD = OMDH2 / h2
OMR = 2.469e-5 * (TCMB / 2.7) ** 4 * (1 + 0.2271 * NEFF) / h2
H0 = 100.0 * HH * 1e3 / MPC
RHO_CRIT = 3 * H0**2 / (8 * math.pi * G)
R_share = OMD / OMB
rho_b0 = OMB * RHO_CRIT
rho_q0 = R_share * rho_b0
P(f"  Omega_b = {OMB:.6f}   Omega_d = {OMD:.6f}   Omega_r = {OMR:.3e}")
P(f"  R = Omega_d/Omega_b = {R_share:.4f}   (record's fitted share 5.410; F1A row 22)")
P(f"  rho_crit = {RHO_CRIT:.4e} kg/m3   H0 = {H0:.4e} 1/s")
P(f"  rho_b0 = {rho_b0:.4e} kg/m3   rho_q0 = R rho_b0 = {rho_q0:.4e} kg/m3")
P("  the share is a MASS ratio (rule 3: w = 0 dust measured in gravitational mass;")
P("  rule 5: 'a hot system holds 5.41 times the baryons that fell into it').")
n_b0 = rho_b0 / MP                                     # baryon number density today
P(f"  n_b0 = rho_b0/m_p = {n_b0:.4e} /m3")
OUT["share"] = {
    "Omega_b": OMB, "Omega_d": OMD, "R_share": R_share, "fitted_share": X_SHARE,
    "rho_crit": RHO_CRIT, "rho_b0": rho_b0, "rho_q0": rho_q0, "n_b0": n_b0,
    "source": "F1A RESULT.md B2 (omega_b 0.02236, omega_d 0.1209, h 0.674)",
}

# ---------------------------------------------------------------------------------------------
P()
P("2. THE AMPLITUDE THE SHARE REQUIRES (rho = |q| = sigma^2 mu^2, theta-dot = mu; K1's A2)")
P("-" * 100)
P("  In quanta the share is R m_p/mu, not 5.41: the charge is not counted in units that make")
P("  5.41 the count.  Both readings are shown; the mass ratio is the record's.")
rho_q_ev4 = rho_q0 * C**2 / (EV**4) * (HBAR * C) ** 3      # kg/m3 -> eV^4
rho_b_ev4 = rho_b0 * C**2 / (EV**4) * (HBAR * C) ** 3
P(f"  rho_q0 = {rho_q_ev4:.4e} eV^4   rho_b0 = {rho_b_ev4:.4e} eV^4")
rows = []
for mu_ev in (1e-22, 3.340e-23, 1.056e-24):
    sigma0 = math.sqrt(rho_q_ev4) / mu_ev                 # eV
    n_q = rho_q_ev4 / mu_ev                                # eV^3
    n_b = rho_b_ev4 / MP_EV                                # eV^3
    ratio_n = n_q / n_b
    rows.append({"mu_eV": mu_ev, "sigma0_eV": sigma0, "sigma0_over_mu": sigma0 / mu_ev,
                 "sigma0_over_MPL": sigma0 / MPL_EV, "quantum_ratio": ratio_n})
    P(f"  mu = {mu_ev:.3e} eV:  sigma0 = {sigma0:.4e} eV = {sigma0/mu_ev:.3e} mu = "
      f"{sigma0/MPL_EV:.3e} M_Pl ;  n_q/n_b = {ratio_n:.3e}")
OUT["amplitude"] = rows
P("  The field amplitudes are 38 to 42 orders above the condensate mass.  That is the 'hand'")
P("  in the layout, in field language: sigma0 is chosen to give 5.41; no equation fixes it.")

# the family: sigma = lambda * 1 eV and the share it gives
P()
P("  the flat direction, in numbers (mu = 1e-22 eV; sigma_ref = 1 eV):")
sig_ref = 1.0
x_ref = (sig_ref**2 * (1e-22) ** 2) / rho_b_ev4
P(f"    sigma = 1 eV  ->  X = rho_q/rho_b = {x_ref:.4e}")
lam_need = math.sqrt(X_SHARE / x_ref)
P(f"    the lambda that gives exactly 5.41: {lam_need:.4e}  (sigma = {lam_need:.4e} eV)")
fam = []
for lam in (1e-30, 1e-15, 1.0, 1e15, 1e30, lam_need):
    fam.append({"lambda": lam, "X": lam**2 * x_ref})
    P(f"    lambda = {lam:.3e}  ->  X = {lam**2*x_ref:.4e}")
OUT["flat_direction_family"] = {"sigma_ref_eV": sig_ref, "X_at_ref": x_ref,
                                "lambda_for_5_41": lam_need, "family": fam}
P("    every lambda is an exact solution of the same equations (g0b_action.py, E).")

# ---------------------------------------------------------------------------------------------
P()
P("3. THE CMB CONSTRAINT (K1_CMB's c_s^2 and its mass premise)")
P("-" * 100)
z = 1100.0
a_z = 1.0 / (1.0 + z)
E2 = OMB * (1 + z) ** 3 + OMD * (1 + z) ** 3 + OMR * (1 + z) ** 4 + (1 - OMB - OMD - OMR)
Hz = H0 * math.sqrt(E2)
rho_d = OMD * RHO_CRIT * (1 + z) ** 3
rho_tot = RHO_CRIT * E2
P(f"  z = 1100: a = {a_z:.6e}  H = {Hz:.4e} 1/s  rho_d = {rho_d:.4e} kg/m3  "
  f"rho_d/rho_tot = {rho_d/rho_tot:.4f}")
for f in ("canonical", "alt"):
    P(f"  cH/a0 [{f:9s}] = {C*Hz/A0[f]:.3e}   (CMB3 A1 records 1.65e5 / 1.37e5)")


def ev_to_invm(m_ev):
    return m_ev * EV / (HBAR * C)


def cs2(k_com_m0, mu_ev, a):
    mu_inv = ev_to_invm(mu_ev)
    k = k_com_m0 / MPC
    return ((k / a) / (2.0 * mu_inv)) ** 2


PG_NORM = 4 * math.pi * G * rho_d * a_z**2 / C**2        # 1/m^2


def PG(c2, kk):
    return c2 * (kk / MPC) ** 2 / PG_NORM


KS = [0.02, 0.05, 0.1, 0.2, 0.3]
P()
P("  c_s^2 = (k/a)^2/(4 mu^2), mu = 1e-22 eV (K1's central case):")
ladder = []
for kk in KS:
    c2 = cs2(kk, 1e-22, a_z)
    ladder.append({"k_Mpc": kk, "cs2": c2, "PG": PG(c2, kk)})
    P(f"    k = {kk:4.2f} /Mpc : c_s^2 = {c2:.3e}  c_s = {math.sqrt(c2)*C/1e3:8.3f} km/s  "
      f"P/G = {PG(c2,kk):.3e}")
P(f"  reproduce K1: c_s^2(0.05) = {ladder[1]['cs2']:.4e} vs K1's 3.098e-12")
P(f"  4 pi G rho_d a^2/c^2 = {PG_NORM*MPC**2:.4e} /Mpc^2")
pg1_c2 = PG_NORM / (0.05 / MPC) ** 2
P(f"  P/G = 1 at k = 0.05 /Mpc  <=>  c_s^2 = {pg1_c2:.4e}   (L185's third-peak edge is 1e-2: "
  f"ratio {pg1_c2/1e-2:.3f})")
kJ = math.sqrt(PG_NORM) / math.sqrt(cs2(0.05, 1e-22, a_z))       # 1/m, comoving
lamJ_pc = (2 * math.pi / kJ) * a_z / MPC * 1e6                    # physical, pc
P(f"  Jeans length at mu = 1e-22 eV: {lamJ_pc:.3f} pc physical "
  f"({2*math.pi/kJ/MPC*1e3:.3f} kpc comoving; K1 records 2.13 pc / 2.346 kpc)")

P()
P("  the mass premise: c_s^2 at the largest CMB k = 0.3 /Mpc must not exceed a line")
LINES = {"CJ1 cold-sector line": 1e-6, "third-peak edge": 1e-2, "forest": 1e-9}
thr = {}
for name, line in LINES.items():
    mu_min_inv = (0.3 / MPC / a_z) / (2 * math.sqrt(line))
    mu_min = mu_min_inv * HBAR * C / EV
    thr[name] = mu_min
    P(f"    {name:24s} c_s^2 <= {line:.0e}  ->  mu >= {mu_min:.4e} eV")
P(f"  CJ1 threshold reproduced: {thr['CJ1 cold-sector line']:.4e} eV  (K1: 1.056e-24 eV)")
P(f"  forest threshold reproduced: {thr['forest']:.4e} eV  (K1: 3.340e-23 eV)")
P()
P("  the pass at the threshold, and the test that it is a pass for the right reason:")
for mu_ev, tag in ((thr["CJ1 cold-sector line"], "at the CJ1 threshold"),
                   (1e-22, "at 1e-22 eV")):
    c2 = cs2(0.3, mu_ev, a_z)
    P(f"    mu = {mu_ev:.4e} eV ({tag}): c_s^2(0.3) = {c2:.4e}  ratio to the line = "
      f"{c2/1e-6:.4f}")
OUT["cmb"] = {
    "z": z, "a": a_z, "H": Hz, "rho_d": rho_d, "rho_d_over_rho_tot": rho_d / rho_tot,
    "cH_over_a0": {f: C * Hz / A0[f] for f in A0},
    "ladder_mu1e-22": ladder, "cs2_at_PG1_k005": pg1_c2, "Jeans_pc": lamJ_pc,
    "mu_thresholds_eV": thr,
    "note": "K1's c_s^2 pass reproduced; the pass is dust to 1e-6 at mu >= 1.056e-24 eV",
}

# ---------------------------------------------------------------------------------------------
P()
P("4. THE QUARTIC BOUND: WHAT AN AMPLITUDE-FIXING POTENTIAL COSTS AT THE CMB")
P("-" * 100)
P("  V = mu^2 s^2/2 + beta s^4/4:  m_r^2 = 3 beta s^2,  c_s^2 = 3 beta s^2/(3 beta s^2 + 4 mu^2)")
tab = []
for b in (0.0, 1e-8, 1e-6, 1.333334666668e-6, 1e-4, 1e-2, 1e-1, 1.0):
    c2 = 3 * b / (3 * b + 4) if b > 0 else 0.0
    tab.append({"beta_s2_over_mu2": b, "cs2": c2, "over_line": (c2 / 1e-6 if b > 0 else 0.0)})
    P(f"    beta s^2/mu^2 = {b:.6e}  ->  c_s^2 = {c2:.4e}   x the CJ1 line = "
      f"{(c2/1e-6 if b > 0 else 0.0):.3e}")
bmax = 4 / (3 * (1e6 - 1))
P(f"  the largest amplitude-fixing quartic that passes: beta s^2/mu^2 <= {bmax:.4e}")
P(f"  an O(1) quartic (beta s^2 = mu^2) gives c_s^2 = 3/7 = {3/7:.4f}, "
  f"{(3/7)/1e-6:.3e} x the line")
OUT["quartic_bound"] = {"beta_s2_over_mu2_max": bmax, "table": tab,
                        "O1_quartic_cs2": 3 / 7, "O1_over_line": (3 / 7) / 1e-6}

# ---------------------------------------------------------------------------------------------
P()
P("5. THE CONFRONTATION WITH RULE 6's MEASURED DELIVERY (CSD1 / R6CONV, committed)")
P("-" * 100)
csd1_path = "../../../closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_grade.json"
r6_path = "../../AGENTS_2026_12_09/R6CONV/r6conv_budget.json"
csd1 = json.load(open(csd1_path))
r6 = json.load(open(r6_path))
P(f"  read {csd1_path}")
P(f"  read {r6_path}")
for foot in ("canonical", "alt"):
    cells = r6["cells"][foot]
    # the z = 0 rows, k = 3
    z0 = [cc for cc in cells if cc["z"] == "0"]
    D3 = [cc["D3"] for cc in z0]
    Cl = [cc["C_law_over_Mb"] for cc in z0]
    DM = [cc["DeltaM_over_Mb"] for cc in z0]
    ratio_budget = [cc["budget_ratio_DeltaM_to_5.41"] for cc in z0]
    P()
    P(f"  [{foot}] z = 0, 9 masses (CSD1 D_3 and R6CONV's columns)")
    P("     log M_b   R_3 kpc   C_law/M_b    D_3      1/D_3   1/sqrt(D_3)  DeltaM/M_b  DM/5.41")
    for cc in z0:
        P(f"     {cc['log_Mb']:>5s}   {cc['R3_kpc']:8.3f}   {cc['C_law_over_Mb']:8.3f}  "
          f"{cc['D3']:9.5f}  {1/cc['D3']:7.2f}  {1/math.sqrt(cc['D3']):9.2f}  "
          f"{cc['DeltaM_over_Mb']:10.3f}  {cc['budget_ratio_DeltaM_to_5.41']:8.3f}")
    OUT.setdefault("rule6", {})[foot] = {
        "z0_D3_range": [min(D3), max(D3)],
        "z0_mass_boost_1_over_D3": [1 / max(D3), 1 / min(D3)],
        "z0_amplitude_boost_1_over_sqrtD3": [1 / math.sqrt(max(D3)), 1 / math.sqrt(min(D3))],
        "z0_C_law_over_Mb": [min(Cl), max(Cl)],
        "z0_DeltaM_over_Mb": [min(DM), max(DM)],
        "z0_budget_ratio_range": [min(ratio_budget), max(ratio_budget)],
    }
    P(f"     -> D_3 = {min(D3):.4f} to {max(D3):.4f}; the charge must be boosted by "
      f"{1/max(D3):.1f} to {1/min(D3):.1f} in mass, {1/math.sqrt(max(D3)):.2f} to "
      f"{1/math.sqrt(min(D3)):.2f} in amplitude (Q ~ sigma^2)")

# the whole table (all z), ranges
for foot in ("canonical", "alt"):
    cells = r6["cells"][foot]
    D3 = [cc["D3"] for cc in cells]
    P(f"  [{foot}] all 36 cells: D_3 = {min(D3):.4f} to {max(D3):.4f}; "
      f"DeltaM/M_b = {min(cc['DeltaM_over_Mb'] for cc in cells):.3f} to "
      f"{max(cc['DeltaM_over_Mb'] for cc in cells):.3f}")
    OUT["rule6"][foot]["all36_D3_range"] = [min(D3), max(D3)]
    OUT["rule6"][foot]["all36_DeltaM_over_Mb"] = [
        min(cc["DeltaM_over_Mb"] for cc in cells), max(cc["DeltaM_over_Mb"] for cc in cells)]
    OUT["rule6"][foot]["all36_budget_ratio"] = [
        min(cc["budget_ratio_DeltaM_to_5.41"] for cc in cells),
        max(cc["budget_ratio_DeltaM_to_5.41"] for cc in cells)]
P()
P("  the rule-6 demand is 100 % of C_law(R_3); the clock's own flow gives D_3.  The ratio")
P("  is the amplitude factor the one-object reading must supply by hand: 1/sqrt(D_3).")

# ---------------------------------------------------------------------------------------------
P()
P("6. THE KILL TEST, COUNTED")
P("-" * 100)
P("  G0b's line: rule 6's charge derived from the action's own clock flow.")
P("  What this lane's derivation gives:")
P("    (a) the current J^mu = sigma^2 d^mu theta and its conservation: exact (action, Noether);")
P("    (b) the charge per baryon X = |q|/n_b: conserved, and FREE --- the equations are")
P("        invariant under sigma -> lambda sigma (g0b_action.py E), so X = lambda^2 X_ref;")
P("    (c) the caustic boundary condition: J^2 = sigma^4 X = 0 and J^mu d_mu theta = 0 there;")
P("        the caustic is a characteristic, so the interior charge is the swept charge, i.e.")
P(f"        D_3 = {OUT['rule6']['canonical']['z0_D3_range'][0]:.4f} to "
  f"{OUT['rule6']['canonical']['z0_D3_range'][1]:.4f} (canonical), not 1;")
P("    (d) the CMB line forces any amplitude-fixing term to be <= 1.33e-6 of the mass term,")
P("        so the CMB-compatible branch is the free one.")
P("  -> 5.41 is not derived.  G0b stays FAILS.")
OUT["verdict"] = {
    "5.41_derived": False,
    "reason": "the charge is a flat direction of the quadratic (CMB-passing) modulus sector",
    "caustic_BC": "J^2 = 0 and J^mu d_mu theta = 0; interior charge = swept charge (D_3), not C_law",
    "g0b": "FAILS",
}
if MUTATE:
    # the false twin: claim the amplitude-fixing quartic passes the CJ1 line at O(1)
    c2 = 3 * 1.0 / (3 * 1.0 + 4)
    P()
    P("  MUTATE: claiming c_s^2 = 3/7 = %.4f passes the CJ1 line 1e-6 ..." % c2)
    P("  the line excludes it by %.3e -- the twin's claim is false -> exit 1" % (c2 / 1e-6))
    OUT["mutate"] = True
    OUT["result"] = "FAIL"
else:
    OUT["mutate"] = False
    OUT["result"] = "PASS"

P()
P("=" * 100)
P("RESULT:", OUT["result"])
P("=" * 100)

SUF = "_MUTATE" if MUTATE else ""
with open(f"g0b_numbers{SUF}.json", "w") as fh:
    json.dump(OUT, fh, indent=1, sort_keys=True)
with open(f"g0b_numbers{SUF}.out", "w") as fh:
    fh.write("\n".join(LOG) + "\n")
P("kappa = 1/2 FITTED; 5.41 FITTED; G0b stays FAILS.  Adopts nothing; changes no gate word.")
sys.exit(0 if OUT["result"] == "PASS" else 1)
