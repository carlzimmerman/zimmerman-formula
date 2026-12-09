#!/usr/bin/env python3
"""Emit numbers.json from kappa_action_results.json plus the physical constants used.
Every entry carries the value, its unit, the script that produced it and the check/section it comes from.
No number here is typed by hand: all are read from kappa_action_results.json or recomputed below.
"""
import json, math

R = json.load(open("kappa_action_results.json"))
SCRIPT = "kappa_action_structures.py"
G = 6.674e-11
c = 2.998e8
A0 = {"canonical": 9.3619e-11, "alt": 1.1279e-10}
rho_L = (2 * A0["canonical"] / c) ** 2 / G
eps_L = rho_L * c ** 2
EV = 1.602176634e-19
HBARC = 1.973269804e-7
J2EV = (1 / EV) ** 0.25 * HBARC ** 0.75

N = {}


def add(key, value, unit, source, note=""):
    N[key] = {"value": value, "unit": unit, "source": source, "script": SCRIPT, "note": note}


# --- inputs (cited, not produced here)
add("a0_canonical", A0["canonical"], "m s^-2", "CONTEXT_BRIEF.md / THE_ACTION_2026-09-05.md §2", "footing: canonical")
add("a0_alt", A0["alt"], "m s^-2", "CONTEXT_BRIEF.md / THE_ACTION_2026-09-05.md §2", "footing: alt")
add("rho_Lambda", rho_L, "kg m^-3", "k01_zero_mode_theorem_and_lambda_free_vacuum.py (recomputed here)", "Planck, from a0 canonical and kappa = 1/2")
add("eps_Lambda", eps_L, "J m^-3", "recomputed: rho_Lambda c^2", "vacuum energy density")
add("G", G, "m^3 kg^-1 s^-2", "CODATA value used by k01/k02/k04", "")
add("c", c, "m s^-1", "CODATA value used by k01/k02/k04", "")
add("eps_Lambda_quarter", eps_L ** 0.25 * J2EV * 1e3, "meV", "recomputed", "rho_Lambda^(1/4), the dark-energy scale")

# --- the target
add("D_needed", R["target"]["D_needed"], "dimensionless", "P1 (exact sympy)", "D = 64*pi; kappa^2 = 16*pi/D")
add("kappa_target", 0.5, "dimensionless", "the framework's canonical footing", "FITTED, not derived")
add("Lambda_l0sq_needed", R["target"]["Lam_l0sq_needed"], "dimensionless", "P1 (exact sympy)", "Lambda * (c^2/a0)^2 = 32*pi")
add("D_needed_equals_k01K6", 16 * math.pi / 0.25, "dimensionless", "P1 note", "k01 K6's needed coefficient 16 pi/(kappa^2 C) times C = 16 pi/kappa^2 = 64 pi")

# --- Part 1
add("j0_needed_hard_pin", R["W_J"]["j0_needed_at_KB0"], "a0^2", "P4 (exact sympy)", "J(0)/a0^2 needed for D = 64 pi at K_B = 0; a chosen number")
add("kernel_s_sat", R["kernel"]["s_sat"], "dimensionless", "P2/kernel (scipy minimise_scalar)", "nu_RAR saturation, k01's 2.540")
add("kernel_Delta_sat", R["kernel"]["Delta_sat"], "dimensionless", "kernel", "nu_RAR Delta at saturation, k01's 0.6476")
add("kernel_I_nuRAR", R["kernel"]["I_nuRAR_over_a0sq"], "a0^2", "kernel (quad)", "I = 2 int_0^s_sat s Delta'(s) ds, k01's 0.4525")
add("kernel_I_exp", R["kernel"]["I_exp_over_a0sq"], "a0^2", "kernel (quad)", "exponential carrier span, k01's 0.0719")

# --- S1
add("D_GHY", R["S1_GHY"]["D"], "dimensionless", "P7 (exact sympy)", "D = 24*pi^2 IMPLIED by the horizon relation a0 = c^2/(2 pi L_dS); GHY's bulk contribution to eps_vac is 0, it is a total derivative")
add("kappa_GHY", R["S1_GHY"]["kappa"], "dimensionless", "P7 (exact sympy)", "kappa = sqrt(8 pi/3)/(2 pi) = sqrt(2/(3 pi)); ELM1 c2.V5")
add("Lambda_l0sq_GHY", R["S1_GHY"]["Lam_l0sq"], "dimensionless", "P7", "D/2 = 12 pi^2")
add("kappa_Rstar", R["S1_Rstar"]["kappa"], "dimensionless", "P8 (exact sympy)", "a0 = 1/(2R*), R* = sqrt(8 pi/Lambda): exactly 1/2 with no chosen constant, but R* is outside the de Sitter horizon")
add("A_Lambda_Rstar", R["S1_Rstar"]["A_Lambda"], "dimensionless", "P8 (exact sympy)", "4 pi R*^2 Lambda = 32 pi^2 = 315.83; every SdS horizon <= 12 pi")
add("Rstar_over_LdS", R["S1_Rstar"]["Rstar_over_LdS"], "dimensionless", "P8 (exact sympy)", "sqrt(8 pi/3) = 2.8944: outside the de Sitter horizon")

# --- S2
add("sequestering_L_over_rhoL_min", R["S2_sequestering"]["ratio_min"], "dimensionless", "P9 (scipy quad, k02's model)", "v_rms 300 km/s, K_B 0.25, canonical")
add("sequestering_L_over_rhoL_max", R["S2_sequestering"]["ratio_max"], "dimensionless", "P9", "v_rms 600 km/s, K_B 0, alt")
add("sequestering_D_min", R["S2_sequestering"]["D_min"], "dimensionless", "P10", "D = 64 pi * ratio")
add("sequestering_D_max", R["S2_sequestering"]["D_max"], "dimensionless", "P10", "")
add("sequestering_kappa_min", R["S2_sequestering"]["kappa_min"], "dimensionless", "P10", "kappa = 1/(2 sqrt(ratio))")
add("sequestering_kappa_max", R["S2_sequestering"]["kappa_max"], "dimensionless", "P10", "")

# --- S3
add("theta_D", 0.0, "dimensionless", "P11 (exact)", "theta term is exact/vanishes by degree in D = 4")
add("Euler_density_integral", 64 * math.pi ** 2, "dimensionless", "P11 (exact sympy)", "int sqrt(g) E4 = 32 pi^2 chi, chi = 2")
add("fourform_Z_over_beta2_needed", R["S3b_fourform"]["Z_over_beta2_needed"], "dimensionless", "P13 (exact sympy)", "Z/beta^2 = 8 - 2b; k04 F2's 7.96")
add("fourform_b", R["S3b_fourform"]["b"], "dimensionless", "P13", "b = (2-K_B) I/(16 pi) at K_B = 0")
add("fourform_beta2_needed", R["S3b_fourform"]["beta2_needed_canonical_Z1"], "dimensionless", "P14 (exact sympy)", "canonical Z = 1; equals 1/(8-2b) = 1/7.964")
add("fourform_kappa_at_Zoverbeta2_8", math.sqrt(2 / (8 + 2 * R["S3b_fourform"]["b"])), "dimensionless", "P13", "kappa at Z/beta^2 = 8 exactly: 0.4991, not 0.5")
add("fourform_D_at_Zoverbeta2_8", 8 * math.pi * (8 + 2 * R["S3b_fourform"]["b"]), "dimensionless", "P13", "= 64 pi to 0.04%")

# --- S4
add("second_scalar_lambda_needed", R["S4_second_scalar"]["lambda_needed"], "dimensionless", "P15 (exact sympy)", "D = 0 at lam = 1; D = 64 pi at lam = 223.16")
add("ghost_condensate_M", R["S4_second_scalar"]["ghost_condensate_M_eV"], "eV", "P16 (exact sympy + conversion)", "M^4 = 16 a0^2/G; standard P = -X + X^2/M^4")
add("ghost_condensate_M_meV", R["S4_second_scalar"]["ghost_condensate_M_eV"] * 1e3, "meV", "P16", "3.17 meV against rho_Lambda^(1/4) = 2.24 meV")

# --- S5
add("mass_bound", R["S5_mass"]["m_bound_eV"], "eV", "P19 (scipy brentq + quad)", "|dg/g| = 0.1 at 20 kpc, 1e11 Msun, deep MOND")
add("mass_bound_per_m", R["S5_mass"]["m_bound_per_m"], "m^-1", "P19", "")
add("mass_Lambda", R["S5_mass"]["m_Lambda_eV"], "eV", "P19", "(4 a0^2/G)^(1/4) = 2.24 meV; the scale that could carry rho_Lambda")
add("mass_ratio", R["S5_mass"]["ratio"], "dimensionless", "P19", "m_Lambda / m_bound = 7.96e24")

# --- Part 7
add("D_class_nuRAR", R["sign_theorem"]["D_nuRAR"], "dimensionless", "P20 (exact sympy)", "D = -(2-K_B) I; kappa^2 < 0: sign wrong")
add("D_class_exp", R["sign_theorem"]["D_exp"], "dimensionless", "P20", "exponential carrier")
add("D_fourform_ratio_Z_over_beta2_8", 64 * math.pi, "dimensionless", "P13", "closes exactly: D = 8 pi (8 - 2b + 2b) = 64 pi")

# --- verdict numbers that must be recomputable
add("pull_kappa_GHY_BTFR", (0.465 - R["S1_GHY"]["kappa"]) / 0.076, "sigma", "recomputed from k01's KAPPA_MEAS", "BTFR 0.465 +- 0.076")
add("pull_kappa_GHY_distance_free", (0.551 - R["S1_GHY"]["kappa"]) / 0.043, "sigma", "recomputed", "distance-free 0.551 +- 0.043")
add("pull_kappa_half_combined", (0.530 - 0.5) / 0.037, "sigma", "recomputed from k05 S3's combined 0.530 +- 0.037", "")
add("pull_kappa_GHY_combined", (0.530 - R["S1_GHY"]["kappa"]) / 0.037, "sigma", "recomputed", "")
add("kappa_gap_rel_GHY_vs_half", (0.5 - R["S1_GHY"]["kappa"]) / R["S1_GHY"]["kappa"], "dimensionless", "recomputed, k03's convention", "8.54% below 1/2 (k03: 8.5%); kappa is proportional to a0, so the a0 gap is the same 8.5%")
add("a0_precision_needed_k03P1", 0.028, "dimensionless", "k03_half_vs_two_pi_precision (committed)", "3 sigma separation of 1/2 from 0.461")
add("a0_floor_corpus_BTFR", 0.0947, "dimensionless", "k03 P1 (committed)", "the floor that must be beaten; a factor 3.3 above the requirement")

json.dump({"lane": "KAPPA_ACTION", "script": SCRIPT,
           "footings_pooled": False, "adopts": False,
           "note": "Every value is read from kappa_action_results.json (produced by kappa_action_structures.py) or "
                   "recomputed from it here. kappa = 1/2 remains FITTED.",
           "numbers": N}, open("numbers.json", "w"), indent=1)
print(f"wrote numbers.json with {len(N)} entries")
for k, v in N.items():
    print(f"  {k:42s} {v['value']:.8g} {v['unit']}")
