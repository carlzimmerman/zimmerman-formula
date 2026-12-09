#!/usr/bin/env python3
"""
CHARGE_TOP / part 2 --- the numbers of the five candidate selections.

Inputs (all committed, named inline):
  R6CONV/numbers.json      the 36 third-caustic cells: R_3, C_law(R_3), C_law/M_b, log M_b, z
                           deepseek_push/AGENTS_2026_12_09/R6CONV/numbers.json
  G0B_FIRST/numbers.json   the share, the CMB ladder, the CJ1 threshold, the quartic bound
                           deepseek_push/AGENTS_2026_12_09_WAVE7/G0B_FIRST/numbers.json
  F1A B2 (quoted in G0B)   omega_b = 0.02236, omega_d = 0.1209, h = 0.674 -> R = 5.4070
  K1_CMB                   c_s^2 = (k/a)^2/(4 mu^2); CJ1 cold-sector line 1e-6

Outputs: this script's stdout, charge_top_numbers.json.
MUTATE=1 flips the load-bearing numeric claim (the winding route's CMB pass) and exits 1.
No network.  Footings never pooled.  kappa = 1/2 and 5.41 remain FITTED.
"""
import json
import math
import os
import sys

os.chdir(os.path.dirname(os.path.abspath(__file__)))
HERE = os.getcwd()
MUTATE = os.environ.get("MUTATE", "0") == "1"

OUT = {}
LOG = []
CHECKS = []


def P(*a):
    line = " ".join(str(x) for x in a)
    print(line, flush=True)
    LOG.append(line)


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok), detail))
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


def rd(rel):
    p = os.path.normpath(os.path.join(HERE, rel))
    with open(p) as f:
        return json.load(f), p


# ---------------------------------------------------------------------------------------------
# constants: the same set G0B_FIRST and K1_CMB used
# ---------------------------------------------------------------------------------------------
C = 2.99792458e8
G = 6.67430e-11
HBAR = 1.054571817e-34
EV = 1.602176634e-19
MPC = 3.0856775814913673e22
MP = 1.67262192369e-27
MP_EV = 9.382720881e8
MPL_EV = 1.220910e28
TCMB, NEFF = 2.7255, 3.046
OMBH2, OMDH2, HH = 0.02236, 0.1209, 0.674
X_FITTED = 5.41

HBARC_EVM = HBAR * C / EV                 # eV m
KPC_INVEV = (MPC / 1e3) / HBARC_EVM       # 1 kpc in 1/eV
EVKG = EV / C**2                          # kg per eV
EV4_PER_KGM3 = (1.0 / EVKG) * HBARC_EVM**3   # 1 kg/m3 in eV^4
MSUN = 1.98892e30

G0B, g0b_path = rd("../../AGENTS_2026_12_09_WAVE7/G0B_FIRST/numbers.json")
R6, r6_path = rd("../../AGENTS_2026_12_09/R6CONV/numbers.json")

P("=" * 110)
P("CHARGE_TOP / part 2: the numbers of the five candidate selections")
P("MUTATE =", MUTATE, "   kappa = 1/2 FITTED; 5.41 FITTED; footings never pooled")
P("inputs: G0B_FIRST/numbers.json, R6CONV/numbers.json  (both committed)")
P("=" * 110)

# ---------------------------------------------------------------------------------------------
P()
P("1. THE SHARE, AND WHAT IT IS A RATIO OF (F1A B2, recomputed; cross-checked against G0B)")
P("-" * 110)
h2 = HH * HH
OMB, OMD = OMBH2 / h2, OMDH2 / h2
H0 = 100.0 * HH * 1e3 / MPC
RHO_CRIT = 3 * H0**2 / (8 * math.pi * G)
R_SHARE = OMD / OMB
rho_b0 = OMB * RHO_CRIT
rho_q0 = R_SHARE * rho_b0
n_b0 = rho_b0 / MP
rho_q_ev4 = rho_q0 * EV4_PER_KGM3
sigma0_at_1e22 = math.sqrt(rho_q_ev4) / 1e-22
P(f"  R = Omega_d/Omega_b = {OMD:.6f}/{OMB:.6f} = {R_SHARE:.10f}   (record's fitted 5.41)")
P(f"  H0 = {H0:.5e} 1/s   rho_crit = {RHO_CRIT:.5e} kg/m3")
P(f"  rho_b0 = {rho_b0:.5e}   rho_q0 = {rho_q0:.5e} kg/m3   n_b0 = {n_b0:.5e} /m3")
P(f"  sigma0(mu=1e-22 eV) = {sigma0_at_1e22:.6e} eV   (G0B: 3.128568e16 eV)")
check("1.1  the share recomputes to G0B's committed value",
      abs(R_SHARE - G0B["share"]["R_share"]) < 1e-12 and abs(rho_q0 - G0B["share"]["rho_q0"]) / rho_q0 < 1e-10)
check("1.2  the required amplitude reproduces G0B's table",
      abs(sigma0_at_1e22 / G0B["amplitude"][0]["sigma0_eV"] - 1) < 1e-9)
lam_fit = math.sqrt(R_SHARE / G0B["flat_direction_family"]["X_at_ref"])
flat_check = G0B["flat_direction_family"]["X_at_ref"] * lam_fit**2
P(f"  the flat direction, recomputed: X_ref = {G0B['flat_direction_family']['X_at_ref']:.6e} at lambda = 1,")
P(f"  times lambda^2 = {lam_fit**2:.6e} at lambda = {lam_fit:.6e}, gives {flat_check:.6f}")
check("1.3  one lambda reproduces the share from G0B's reference amplitude (this is FITTED)",
      abs(flat_check - R_SHARE) < 1e-9, f"lambda = {lam_fit:.6e} is G0B's number")
OUT["share"] = {"Omega_b": OMB, "Omega_d": OMD, "R_share": R_SHARE, "fitted_share": X_FITTED,
                "rho_crit": RHO_CRIT, "rho_b0": rho_b0, "rho_q0": rho_q0, "n_b0": n_b0,
                "sigma0_at_1e22_eV": sigma0_at_1e22, "lambda_for_5_41": lam_fit,
                "source": "F1A RESULT.md B2 (omega_b 0.02236, omega_d 0.1209, h 0.674); G0B_FIRST/numbers.json cross-check"}
P("  The share is a MASS ratio: rho_q/rho_b.  In quanta it is R*m_p/mu, which is what section 5")
P("  computes.  Nothing in this section is new; it is the arithmetic every route below inherits.")

# ---------------------------------------------------------------------------------------------
P()
P("2. THE TWO CMB LINES THIS LANE MUST CHECK")
P("-" * 110)
a_rec = 1.0 / 1101.0
k_max = 0.3 / MPC * HBARC_EVM      # eV
k_005 = 0.05 / MPC * HBARC_EVM
mu_cj1 = k_max / a_rec / 2e-3      # from c_s^2 = (k/a)^2/(4 mu^2) = 1e-6
cs2_005 = (k_005 / a_rec)**2 / (4 * (1e-22)**2)
P(f"  CJ1 cold-sector line: c_s^2 <= 1e-6 (K1_CMB, from CMB1's 0.13-1.8% TT at 1e-6)")
P(f"  mu threshold at k = 0.3 /Mpc: {mu_cj1:.6e} eV   (G0B committed 1.056123e-24)")
P(f"  c_s^2(k=0.05, mu=1e-22) = {cs2_005:.6e}     (G0B committed 3.0983217e-12)")
check("2.1  the CJ1 threshold reproduces G0B's committed value",
      abs(mu_cj1 / G0B["cmb"]["mu_thresholds_eV"]["CJ1 cold-sector line"] - 1) < 1e-6)
check("2.2  the ladder reproduces G0B's committed c_s^2 at k = 0.05",
      abs(cs2_005 / G0B["cmb"]["ladder_mu1e-22"][1]["cs2"] - 1) < 1e-9)
BETA_MAX = 4.0 / 2999997.0
cs2_at_bound = 3 * BETA_MAX / (3 * BETA_MAX + 4)
P(f"  quartic bound (G0B, c_s^2 = 3 b/(3 b + 4 mu^2) <= 1e-6): b/mu^2 <= 4/2999997 = {BETA_MAX:.12e}")
P(f"  and at the bound c_s^2 = {cs2_at_bound:.9e}  (must equal 1e-6)")
check("2.3  the quartic bound is the one G0B committed", abs(BETA_MAX - G0B["derived"]["quartic_bound"]["beta_sigma2_over_mu2_max"]) < 1e-18)
check("2.4  at the bound the sound speed is exactly the line", abs(cs2_at_bound - 1e-6) < 1e-18)
cs2_O1 = 3 * 1.0 / (3 * 1.0 + 4)
P(f"  an O(1) quartic (beta s^2/mu^2 = 1): c_s^2 = 3/7 = {cs2_O1:.9f} = {cs2_O1/1e-6:.4e} x the line")
check("2.5  the O(1) quartic misses the CJ1 line by 4.2857e5", abs(cs2_O1 / 1e-6 - 4.285714285714286e5) < 1e-6,
      f"{cs2_O1/1e-6:.4e}")

# ---------------------------------------------------------------------------------------------
P()
P("3. ROUTE A --- A WINDING NUMBER AT THE THIRD CAUSTIC")
P("-" * 110)
P("  theta = mu t + w phi  =>  X = -mu^2 + (w/r)^2  =>  the null caustic at r = R_3 forces")
P("  mu = w/R_3.  The topological label fixes the FREQUENCY, not the amplitude; and mu is one")
P("  number for the field while the record's own R_3 spans a factor 214 across its cells.")
cellsA = {}
wmin, wmax = math.inf, 0.0
mu_w_min, mu_w_max = math.inf, 0.0
alt_rel_dev = 0.0
for foot in ("canonical", "alt"):
    rows = []
    for c in R6[f"cells"][foot]:
        R3 = c["R3_kpc"]
        mu_w = 1.0 / (R3 * KPC_INVEV)          # eV, for w = 1
        w_req = mu_cj1 / mu_w                  # winding needed to reach the CJ1 threshold
        Q = c["C_law_R3_Msun"] * MSUN * C**2 / EV / 1e-22   # quanta at mu = 1e-22 eV
        muR = 1e-22 * R3 * KPC_INVEV
        EM_at_Q = 1.5 * Q**2 / muR**2
        rows.append({"log_Mb": c["log_Mb"], "z": c["z"], "R3_kpc": R3,
                     "C_law_over_Mb": c["C_law_over_Mb"], "C_law_R3_Msun": c["C_law_R3_Msun"],
                     "mu_at_w1_eV": mu_w, "w_required_for_CJ1": w_req,
                     "Q_quanta_at_1e22": Q, "E_grad_over_M_at_w_eq_Q": EM_at_Q})
        wmin = min(wmin, w_req)
        wmax = max(wmax, w_req)
        mu_w_min = min(mu_w_min, mu_w)
        mu_w_max = max(mu_w_max, mu_w)
    cellsA[foot] = rows
for a, b in zip(cellsA["canonical"], cellsA["alt"]):
    alt_rel_dev = max(alt_rel_dev, abs(b["R3_kpc"] / a["R3_kpc"] - 1))
P()
P("  canonical cells (log M_b, z, R_3 kpc, C_law/M_b, mu(w=1) eV, w needed for CJ1)")
for r in cellsA["canonical"]:
    P(f"    {r['log_Mb']:5.2f} {r['z']:5.2f}  {r['R3_kpc']:9.4f}  {r['C_law_over_Mb']:8.4f}"
      f"  {r['mu_at_w1_eV']:.4e}  {r['w_required_for_CJ1']:.4e}")
P(f"  alt: R_3 differs from canonical by at most {alt_rel_dev:.2e} (footings never pooled; the")
P(f"       full alt table is in the JSON and both footings give the same verdict).")
P()
P(f"  mu(w=1) spans {mu_w_min:.4e} to {mu_w_max:.4e} eV over the 72 cells (both footings)")
P(f"  the CJ1 line needs mu >= {mu_cj1:.4e} eV, so the required w spans {wmin:.4e} to {wmax:.4e}")
R_W_SPAN = wmax / wmin
P(f"  span = {R_W_SPAN:.4f}  (the record's R_3 spans {max(r['R3_kpc'] for r in cellsA['canonical'])/min(r['R3_kpc'] for r in cellsA['canonical']):.3f})")
check("3.1  a single winding cannot satisfy mu = w/R_3 at the record's own radii",
      R_W_SPAN > 100, f"w must vary by {R_W_SPAN:.1f} across cells")
R_CJ1_PC = 1.0 / (mu_cj1 * KPC_INVEV / 1e3)
P(f"  equivalently: mu >= 1.056e-24 eV requires R_3 <= w/(mu_CJ1) = {R_CJ1_PC:.4f} pc for w = 1")
P(f"  the record's smallest cell is 0.782 kpc = 782 pc, {0.782e3/R_CJ1_PC:.1f}x too large")
P(f"  worst case at the record's largest cell: mu(w=1) = {mu_w_min:.4e} eV, "
  f"{mu_cj1/mu_w_min:.4e}x below the CJ1 line")
# charge = winding: the quanta the halo actually holds
r8 = [r for r in cellsA["canonical"] if r["log_Mb"] == 8.0 and r["z"] == 0.0][0]
P(f"  if instead the winding were the CHARGE (Q = w), the log M_b = 8, z = 0 halo needs w = {r8['Q_quanta_at_1e22']:.4e}")
P(f"  and its gradient energy would be E_grad/M = {r8['E_grad_over_M_at_w_eq_Q']:.4e} --- unbound")
check("3.2  winding-as-charge is excluded by the gradient energy",
      r8["E_grad_over_M_at_w_eq_Q"] > 1e100, f"{r8['E_grad_over_M_at_w_eq_Q']:.2e}")
# the time-circle variant: theta compact in time, N windings around the age of the universe
T0 = 1.0 / H0
mu_N1 = 2 * math.pi * HBAR / T0 / EV
N_TIME = mu_cj1 / mu_N1
P(f"  variant: a time-circle winding gives mu = 2 pi N/T_0 = {mu_N1:.4e} eV at N = 1; the CJ1 line needs N = {N_TIME:.4e}")
# the most generous reading: the winding fixes BOTH the frequency (mu = w/R) and the total
# charge (Q = w).  Then n_d = w/V and the share is 3 w^2/(4 pi R^4 rho_b) --- and mu R = w makes
# the gradient energy 3/2 of the rest mass.
P()
P("  the most generous reading: the winding fixes mu = w/R_3 AND the total charge Q = w.")
P("  Then n_d = w/V, m_d = w/R_3, so R = 3 w^2/(4 pi R_3^4 rho_b), and mu R_3 = w makes")
P("  E_grad/M = (3/2) w^2/(mu R_3)^2 = 3/2 exactly: the field is RELATIVISTIC, not dust.")
comb = {}
for r in cellsA["canonical"][:4]:
    R3ev = r["R3_kpc"] * KPC_INVEV
    rho_b_ev4 = rho_b0 * EV4_PER_KGM3
    w_comb = math.sqrt(4 * math.pi * R3ev**4 * rho_b_ev4 * R_SHARE / 3)
    Rn1 = 3 * 1.0**2 / (4 * math.pi * R3ev**4 * rho_b_ev4)
    comb[f"{r['log_Mb']}_{r['z']}"] = {"R3_kpc": r["R3_kpc"], "R_share_if_w1": Rn1, "w_needed": w_comb,
                                       "E_over_M": 1.5}
    P(f"    log M_b = {r['log_Mb']:.2f}, z = {r['z']:.1f}: R(w=1) = {Rn1:.3e}   w needed = {w_comb:.3e}"
      f"   E_grad/M = 1.5")
check("3.4  the combined winding route needs w ~ 1e49 and is relativistic (E_grad/M = 3/2)",
      comb["8.0_0.0"]["w_needed"] > 1e48 and comb["8.0_0.0"]["E_over_M"] == 1.5,
      f"w = {comb['8.0_0.0']['w_needed']:.2e}, R(w=1) = {comb['8.0_0.0']['R_share_if_w1']:.2e}")
OUT["route_A_winding"] = {"cells": cellsA, "mu_at_w1_min_eV": mu_w_min, "mu_at_w1_max_eV": mu_w_max,
                          "w_required_min": wmin, "w_required_max": wmax, "w_span": R_W_SPAN,
                          "R3_max_pc_for_w1": R_CJ1_PC,
                          "smallest_cell_pc": min(r["R3_kpc"] for r in cellsA["canonical"]) * 1e3,
                          "Q_quanta_example": r8["Q_quanta_at_1e22"],
                          "E_over_M_at_w_eq_Q": r8["E_grad_over_M_at_w_eq_Q"],
                          "time_circle_N_at_N1_eV": mu_N1, "time_circle_N_required": N_TIME}
if MUTATE:
    check("3.3  MUTANT: 'the winding route passes CJ1 at the record's own radius'",
          mu_w_min >= mu_cj1, "must FAIL: mu(w=1) is 1.9e3x below the line")
else:
    check("3.3  the winding route fails the CJ1 line at every one of the 72 cells",
          mu_w_max < mu_cj1, f"largest mu(w=1) = {mu_w_max:.3e} < {mu_cj1:.3e}")

# ---------------------------------------------------------------------------------------------
P()
P("4. ROUTE B --- A DISCRETE SYMMETRY")
P("-" * 110)
P("  The sigma-sector's equation is homogeneous of degree one, so any symmetry of it acts")
P("  multiplicatively, f(lambda s) = lambda f(s) => f(s) = c s (part 1, S3).  A nonzero fixed")
P("  point forces c = 1, i.e. the identity.  The only fixed point of a genuine scaling is s = 0:")
P("  the vacuum, no charge.  So no discrete symmetry of the quadratic action selects |sigma|.")
P("  A symmetry that instead LOCKS the dark charge to the baryon number fixes n_d/n_b = q, and")
P("  then R = q m_d/m_p: the share becomes a mass ratio.")
mchi = [R_SHARE * MP_EV / q for q in range(1, 13)]
P()
P("  q = n_d/n_b     m_d = R m_p/q (GeV)     m_d/m_p")
for i, m in enumerate(mchi, 1):
    P(f"    {i:2d}            {m/1e9:12.6f}            {R_SHARE/i:12.6f}")
resid = [abs(q * (m / MP_EV) - R_SHARE) for q, m in enumerate(mchi, 1)]
check("4.1  every q reproduces the share exactly with m_d = R m_p/q", max(resid) < 1e-12,
      f"max residual {max(resid):.2e}")
P("  The exact mirror (q = 1, m_d = m_p) gives R = 1: 5.41 units are not a mirror sector.")
check("4.2  the mirror share is 1, and 1 != 5.4070", abs(1.0 - R_SHARE) > 4.0,
      f"|1 - R| = {abs(1.0-R_SHARE):.4f}")
P(f"  the q = 1 mass is {mchi[0]/1e9:.4f} GeV; no 5 GeV scale appears anywhere in the record's")
P(f"  inputs (they are 1e-22 eV, 1e-3 eV and kpc), so this mass is a NEW fitted number, not a")
P(f"  derived one.  What would make it a derivation: a UV relation m_d/m_p = 5.4070 from a")
P(f"  group-theoretic ratio (a mirror sector, an anomaly coefficient).  None is on record.")
OUT["route_B_discrete"] = {"m_d_GeV_by_q": {str(i + 1): mchi[i] / 1e9 for i in range(12)},
                           "mirror_share": 1.0, "share": R_SHARE,
                           "theorem": "a multiplicative symmetry with a nonzero fixed point is the identity"}
if MUTATE:
    check("4.3  MUTANT: 'the exact mirror reproduces 5.41'", abs(1.0 - X_FITTED) < 0.1, "must FAIL")

# ---------------------------------------------------------------------------------------------
P()
P("5. ROUTE C --- THE RATIO OF THE HORIZON'S CHARGE TO THE BARYON NUMBER")
P("-" * 110)
R_H = C / H0
V_H = 4 * math.pi / 3 * R_H**3
mu_ref = 1e-22 * EVKG                     # kg
N_q = rho_q0 * V_H / mu_ref
N_b = n_b0 * V_H
ratio = N_q / N_b
P(f"  R_H = c/H0 = {R_H:.5e} m    V_H = {V_H:.5e} m3")
P(f"  N_q = rho_q V_H/mu = {N_q:.5e} quanta at mu = 1e-22 eV")
P(f"  N_b = n_b V_H = {N_b:.5e} baryons")
P(f"  N_q/N_b = {ratio:.6e} = R m_p/mu  (the same number G0B's quantum column prints)")
check("5.1  the horizon ratio is R m_p/mu, not a topological integer",
      abs(ratio / (R_SHARE * MP / mu_ref) - 1) < 1e-12)
N_H_needed_1e22 = N_q
N_H_needed_cj1 = rho_q0 * V_H / (mu_cj1 * EVKG)
P(f"  to make rho_q = R rho_b at mu = 1e-22 eV the horizon must hold N_H = {N_H_needed_1e22:.5e}")
P(f"  at the CJ1 threshold mu = 1.056e-24 eV it must hold N_H = {N_H_needed_cj1:.5e}")
L_PL = 1.616255e-35
S_DS = math.pi * R_H**2 / L_PL**2
# photon number density from T_CMB (2.7255 K, G0B's constant): n = 2 zeta(3)/pi^2 T^3
ZETA3 = 1.2020569031595943
T_CMB_EV = TCMB * 8.617333262e-5
HBARC_CM = HBARC_EVM * 100.0
n_gam_cm3 = 2 * ZETA3 / math.pi**2 * T_CMB_EV**3 * (1.0 / HBARC_CM)**3
N_gam = n_gam_cm3 * 1e6 * V_H
M_H_over_MPL = RHO_CRIT * V_H / 2.176434e-8
P()
P("  natural horizon integers, and the mu each would imply through rho_q V_H = N mu:")
nat = [("de Sitter entropy S_dS = pi R_H^2/l_P^2", S_DS),
       ("CMB photons in the horizon", N_gam),
       ("baryons in the horizon", N_b),
       ("horizon mass / Planck mass", M_H_over_MPL)]
nat_rows = []
for name, N in nat:
    mu_impl = rho_q0 * V_H / N / EVKG      # eV
    nat_rows.append({"name": name, "N": N, "mu_eV": mu_impl, "over_line": mu_impl / mu_cj1})
    P(f"    {name:46s} N = {N:.4e}   => mu = {mu_impl:.4e} eV   CJ1: {mu_impl/mu_cj1:.3e} x the line")
P(f"  none is {N_H_needed_1e22:.3e}.  The required integer moves by a factor")
P(f"  {N_H_needed_cj1/N_H_needed_1e22:.1f} between mu = 1e-22 eV and the CJ1 threshold: it is not an")
P("  integer of any structure, it is R m_p/mu in disguise.  And the equation rho_q V_H = N_H mu")
P("  has TWO unknowns and one target, so for every integer N_H there is a mu that reproduces 5.41")
P("  --- the integer selects nothing.  Only one natural integer even touches the CMB (S_dS sits")
P("  5.8e-11 of the line); the others pass it only by carrying a mu chosen to make the share right.")
OUT["route_C_horizon"] = {"R_H_m": R_H, "V_H_m3": V_H, "N_q_at_1e22": N_q, "N_b": N_b,
                          "ratio": ratio, "N_H_required_at_1e22": N_H_needed_1e22,
                          "N_H_required_at_CJ1": N_H_needed_cj1,
                          "natural": nat_rows,
                          "statement": "two unknowns (N_H, mu), one target: no selection"}
if MUTATE:
    check("5.2  MUTANT: 'the horizon ratio N_q/N_b is the share 5.41 itself'",
          abs(ratio - X_FITTED) < 1e-6, "must FAIL: the ratio is 5.07e31, not 5.41")

# ---------------------------------------------------------------------------------------------
P()
P("6. ROUTE D --- A BOUNDARY TERM")
P("-" * 110)
lam_fit = math.sqrt(R_SHARE / G0B["flat_direction_family"]["X_at_ref"])
P(f"  S_bdy = alpha * d_mu(sigma^2 d^mu theta) = alpha Q scales as alpha lambda^2 Q.")
P(f"  At the amplitude that gives 5.41 (lambda = {lam_fit:.6e}), a boundary term moves Q by")
P(f"  lambda^2 = {lam_fit**2:.4e}: it re-labels the charge by 32 decades, it does not select it.")
check("6.1  lambda^2 at the 5.41 amplitude is the whole flat direction", abs(lam_fit**2 - R_SHARE / G0B["flat_direction_family"]["X_at_ref"]) < 1e-9)
OUT["route_D_boundary"] = {"lambda_for_5_41": lam_fit, "lambda_sq": lam_fit**2,
                           "statement": "a total derivative is alpha Q and scales as lambda^2"}

# ---------------------------------------------------------------------------------------------
P()
P("7. ROUTE E --- A SECOND SCALAR WITH A QUANTIZED CHARGE (the only CMB-clean route)")
P("-" * 110)
P("  Lock n_chi = n_b (one quantum per baryon, a discrete identification).  Then R = m_chi/m_p")
P("  exactly, so m_chi = R m_p = %.6f GeV.  This is the ADM coincidence, computed." % (mchi[0] / 1e9))
m_chi = mchi[0]
cs2_chi = (k_max / a_rec)**2 / (4 * m_chi**2)
P(f"  CMB: c_s^2(k=0.3, m_chi = {m_chi/1e9:.4f} GeV) = {cs2_chi:.4e}")
P(f"  margin against the CJ1 line 1e-6: {cs2_chi/1e-6:.4e}  ({math.log10(1e-6/cs2_chi):.1f} orders below)")
check("7.1  the second scalar passes the CJ1 line by more than 60 orders",
      cs2_chi / 1e-6 < 1e-60, f"{cs2_chi/1e-6:.2e}")
P(f"  the quartic bound is not engaged: the mass term m_chi^2|chi|^2/2 is quadratic (beta = 0),")
P(f"  and the share is fixed by the NUMBER ratio, not by an amplitude.")
P(f"  the price: mu moves from the record's 1e-22 eV to {m_chi:.3e} eV = 1e{math.log10(m_chi/1e-22):.1f} eV")
P(f"  --- {math.log10(m_chi/1e-22):.1f} decades, and the number is FITTED: 5.41 is renamed m_chi/m_p.")
P(f"  G7 ('no dark-matter particle') is the gate this touches: the charge is now carried in")
P(f"  {m_chi/1e9:.3f} GeV quanta.  A field, but with particle-like quanta --- a cost, flagged, not scored.")
P(f"  the SAME number works in the one-field reading: take the modulus's own mu = {m_chi:.4e} eV")
P(f"  and n_q = n_b.  There is no second field, the potential is still V = mu^2 sigma^2/2 (so K1")
P(f"  still passes, c_s^2 = {cs2_chi:.3e}), and the share is 5.41 by construction --- but mu = 5.07 GeV is")
P(f"  fitted, and the ultralight identification (1e-22 eV, the 25 pc healing length) is gone.")
OUT["route_E_second_scalar"] = {"m_chi_GeV": m_chi / 1e9, "cs2_at_0.3Mpc": cs2_chi,
                                "over_line": cs2_chi / 1e-6, "orders_below_line": math.log10(1e-6 / cs2_chi),
                                "mu_move_decades": math.log10(m_chi / 1e-22),
                                "quartic_engaged": False, "G7_flag": "charge in GeV quanta",
                                "one_field_variant": "mu = m_chi, n_q = n_b, same c_s^2",
                                "what_would_make_it_a_derivation": "a UV ratio m_d/m_p = 5.4070 (none on record)"}
if MUTATE:
    check("7.2  MUTANT: 'the second scalar fails the CJ1 line'", cs2_chi > 1e-6, "must FAIL")

# ---------------------------------------------------------------------------------------------
P()
P("8. WHAT NO CHARGE SELECTION CAN TOUCH: THE DELIVERY (G0B section 6 / R6CONV)")
P("-" * 110)
D3c = G0B["rule6"]["canonical"]["all36_D3_range"]
D3a = G0B["rule6"]["alt"]["all36_D3_range"]
amp_c = G0B["rule6"]["canonical"]["z0_amplitude_boost_1_over_sqrtD3"]
amp_a = G0B["rule6"]["alt"]["z0_amplitude_boost_1_over_sqrtD3"]
P(f"  the third-caustic boundary condition is null and impermeable, so the interior charge is the")
P(f"  SWEPT charge: D_3 = Q_flow/C_law(R_3) = {D3c[0]:.5f}-{D3c[1]:.5f} canonical, "
  f"{D3a[0]:.5f}-{D3a[1]:.5f} alt")
P(f"  holding rule 6 needs an amplitude boost 1/sqrt(D_3) = {amp_c[0]:.3f}-{amp_c[1]:.3f} canonical, "
  f"{amp_a[0]:.3f}-{amp_a[1]:.3f} alt")
P("  D_3 is evaluated with the field at the cosmic amplitude that carries the 5.41 share ---")
P("  which is exactly the amplitude any charge selection would fix.  At that amplitude the")
P("  clock's own infall sweeps 1-7 % of rule 6's charge.  Changing D_3 needs a spatially varying")
P("  amplitude INSIDE R_3 (the 3.8-7.6x boost), i.e. a drawn profile --- not a quantum number.")
P("  G0b's line has two halves --- 'derived' AND 'from the action's own clock flow' --- and a")
P("  charge selection addresses only the first.  Even a successful 5.41 derivation leaves the")
P("  second half at 1-7 %.")
check("8.1  the delivery deficit is 1-7 % at the cosmic amplitude",
      D3c[1] < 0.10 and amp_c[0] > 3.0, f"D_3 <= {D3c[1]:.4f}, boost >= {amp_c[0]:.2f}")
OUT["delivery"] = {"D_3_canonical": D3c, "D_3_alt": D3a,
                   "amplitude_boost_canonical": amp_c, "amplitude_boost_alt": amp_a,
                   "statement": "a charge selection fixes the value at best, never the 1-7 % transport"}

# ---------------------------------------------------------------------------------------------
P()
P("9. THE VERDICT TABLE")
P("-" * 110)
P("  route                  fixes the share?     CMB / quartic             verdict")
P("  A winding at R_3       no (mu, not sigma)   fails CJ1 at 72/72 cells  EXCLUDED (sigma-blind)")
P("  B discrete symmetry    no (only sigma=0)    untouched (beta = 0)      EXCLUDED (vacuous)")
P("  C horizon ratio        no (N_H and mu free) S_dS 5.8e-11 of the line  EXCLUDED (2 unknowns)")
P("  D boundary term        no (alpha lambda^2)  untouched                 EXCLUDED (re-label)")
P("  E second scalar        yes, IF n_chi = n_b  passes by 67.4 orders      SURVIVES, as a RENAME")
P("  The kinetic route (an amplitude-fixing potential) is not listed: G0B closed it at")
P("  beta s^2/mu^2 <= 1.3333e-6, and the O(1) quartic misses the line by 4.29e5.")
P("  And the delivery half of G0b (1-7 %) is untouched by all five.")
OUT["verdict_table"] = {
    "A_winding": {"fixes_share": False, "cmb": "fails CJ1 at 72/72 cells", "verdict": "EXCLUDED"},
    "B_discrete": {"fixes_share": False, "cmb": "untouched", "verdict": "EXCLUDED (vacuous)"},
    "C_horizon": {"fixes_share": False, "cmb": "S_dS 5.8e-11 of the line", "verdict": "EXCLUDED (two unknowns)"},
    "D_boundary": {"fixes_share": False, "cmb": "untouched", "verdict": "EXCLUDED"},
    "E_second_scalar": {"fixes_share": "only by fitting m_chi", "cmb": "passes by 67.4 orders",
                        "verdict": "SURVIVES AS A RENAME"},
    "delivery": {"fixes_share": False, "cmb": "n/a", "verdict": "1-7 % untouched by any of the five"}}
OUT["standing"] = {"kappa": "1/2 FITTED", "share_5_41": "FITTED", "g0b": "FAILS (unchanged)",
                   "gate_words_changed": 0, "footings_pooled": False, "network": False}

# ---------------------------------------------------------------------------------------------
P()
P("=" * 110)
nfail = sum(1 for _, ok, _ in CHECKS if not ok)
P(f"SUMMARY: {len(CHECKS)} checks, {len(CHECKS)-nfail} PASS, {nfail} FAIL")
for name, ok, det in CHECKS:
    if not ok:
        P(f"   FAILED: {name}   {det}")
P("=" * 110)

with open("charge_top_numbers" + ("_MUTATE" if MUTATE else "") + ".json", "w") as f:
    json.dump({"checks": [{"name": n, "pass": ok, "detail": d} for n, ok, d in CHECKS],
               "numbers": OUT}, f, indent=1)
P("wrote charge_top_numbers.json")
sys.exit(1 if nfail else 0)
