#!/usr/bin/env python3
"""Assemble numbers.json from the four lane scripts' JSON outputs plus the headline chain.

Every entry carries its unit and the script (or committed path) that produced it.
Run:  python3 make_numbers.py
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tf_common as K

load = lambda n: json.load(open(os.path.join(HERE, n)))

stress = load("tf_stress.json")
channel = load("tf_channel.json")
lens = load("tf_lensing.json")
charge = load("tf_charge.json")

entries = []


def add(name, value, unit, script, note=""):
    entries.append(dict(name=name, value=value, unit=unit, script=script, note=note))


# ---------------------------------------------------------------- headline chain
add("eps_bound_coefficient", stress["eps_bound_coefficient"], "dimensionless",
    "tf_stress.py", "eps = Pi_s/(rho c^2) <= (v_max/c)^2; attained by two equal counter-streams")
add("eps_two_stream_w", 1.0 / 3.0, "dimensionless", "tf_stress.py",
    "w_eos = p/(rho c^2) = eps/3 for two dust streams (p = Pi_s/3)")
add("two_stream_rank", stress["two_stream_rank"], "rank", "tf_stress.py",
    "rank of (rho1,rho2,w) -> (rho, Pi_s); 1 when w = 0")
add("complex_field_rank_charged", stress["one_complex_field_rank_charged"], "rank",
    "tf_stress.py", "one amplitude f(r) in a static spherical charged condensate")
add("complex_field_currents", charge["complex_field_currents"], "count", "tf_charge.py",
    "one global U(1) Noether current")
add("static_complex_charge", charge["static_complex_charge"], "units of 2 mu f^2", "tf_charge.py",
    "a static complex field has d_t chi = 0 -> J^0 = 0")
add("two_fluid_currents", charge["two_fluids_currents"], "count", "tf_charge.py",
    "two independent continuity equations -> two conserved currents (rule 2 fails)")

add("kappa_formula", channel["kappa_best_case"], "dimensionless", "tf_channel.py",
    "kappa = 1/(1+2 eps) in the framework's own best case cp_A = cp_B = 1")
add("eps_for_kappa_half", channel["eps_for_kappa_half"], "dimensionless", "tf_channel.py",
    "kappa = 1/2 requires eps = 1/2 (an O(1) anisotropic stress)")
for v in (150, 300, 1000):
    add(f"required_cpB_at_v_{v}_kms", channel[f"required_cpB_v_{v}"], "dimensionless",
        "tf_channel.py", "channel-B coefficient needed to reach kappa = 1/2 while staying cold")

for row in channel["exclusion_table"]:
    add(f"kappa_pred_{row['system']}", row["kappa_pred"], "dimensionless", "tf_channel.py",
        f"eps = {row['eps']:.3e} at v = {row['v_kms']:.0f} km/s")
add("sigma_twofluid_vs_measured_kappa", channel["sigma_cluster_vs_measured"], "sigma",
    "tf_channel.py", "cluster value 1-2.2e-5 against kappa = 0.5000 +- 0.0015 (PD10 B2)")
add("sef2_u_for_kappa_half", channel["sef2_u_for_kappa_half"], "dimensionless", "tf_channel.py",
    "SEF2's member: kappa = 2u - u^2; kappa = 1/2 requires u = 1 - 1/sqrt(2) = 0.292893 (a fitted input)")

add("slip_over_phi_coefficient", lens["slip_over_phi"], "dimensionless", "tf_lensing.py",
    "(Phi-Psi)/Phi = 2 eps for a static Fourier mode")
add("Mlens_shift_coefficient", lens["Mdyn_shift_coefficient"], "dimensionless", "tf_lensing.py",
    "M_lens/M_dyn - 1 = +- eps")
add("static_consistency", lens["static_consistency"], "relation", "tf_lensing.py",
    "a positive two-stream anisotropic stress has no static spherical equilibrium")

add("framework_lensing_bound_310kpc", 6.5e-5, "dimensionless", "tf_common.py (committed)",
    "V3W W3, PREDICTIONS_2026_11_07.md: |M_lens/M_dyn-1| <= 6.5e-5 at 310 kpc, canonical")
add("framework_bound_violation_eps_half", 0.5 / 6.5e-5, "factor", "derived",
    "0.5 / 6.5e-5 = 7692; 6410 on alt (x1.2)")
add("framework_bound_status_cold", lens["framework_bound_eps_1e-06"]["within"], "bool",
    "tf_lensing.py", "eps = 1e-6 is 65x inside the 310 kpc line")
add("framework_bound_status_eps_half", lens["framework_bound_eps_5e-01"]["within"], "bool",
    "tf_lensing.py", "eps = 0.5 is outside every radius line")

for tag in ("canonical_excess", "canonical_deficit", "alt_excess", "alt_deficit"):
    d = lens[f"D1_eps_5e-01_{tag}"]
    add(f"D1_sigma_eps_half_{tag}", d["sigma"], "sigma", "tf_lensing.py",
        f"A_pred = {d['A_pred']}, A_obs = {d['A_obs']}")
add("D1_line", 2.0, "sigma", "tf_common.py (committed)",
    "FAIL iff D1 is more than 2 sigma_tot from 1 (PREDICTIONS_2026_11_07.md)")

add("kids_rail_dchi2_eps_half_estimate", lens["kids_rail_eps_5e-01"]["dchi2_est"], "chi^2",
    "tf_lensing.py", "scaling estimate from MGMI1's 0.015 dex/point -> +8.84; line is 4")
add("kids_rail_dex_eps_half", lens["kids_rail_eps_5e-01"]["dex"], "dex", "tf_lensing.py",
    "log10(1-0.5) = 0.301 dex")
add("kids_rail_line", 4.0, "chi^2", "tf_common.py (committed)",
    "Delta chi^2 <= 4 (MGMI1 L3)")

add("gw170817_predicted", lens["gw170817"]["predicted"], "(c_GW-c)/c", "tf_lensing.py",
    "c_T = c exactly for a metric-coupled dust sector")
add("gw170817_bound_lower", lens["gw170817"]["lower"], "(c_GW-c)/c", "tf_common.py (committed)",
    "LVC+Fermi+INTEGRAL 2017, ApJL 848 L13; DOOR11_LITERATURE_2026-09-29.md")
add("gw170817_bound_upper", lens["gw170817"]["upper"], "(c_GW-c)/c", "tf_common.py (committed)",
    "same")
add("alpha1_predicted_new", lens["alpha1"]["predicted_new_contribution"], "dimensionless",
    "tf_lensing.py", "no vector condensate, no new preferred-frame coupling")
add("alpha1_bound", lens["alpha1"]["bound"], "dimensionless", "tf_common.py (committed)",
    "|alpha_1| < 1e-4 (L14_PARAMETER_SPACE.md)")

add("X_share", charge["X_share"], "charge per baryon", "tf_common.py (committed)",
    "FITTED to the CMB; FORM_B_SIX_RULES.md")
add("split_is_new_parameter", charge["split_is_new_parameter"], "bool", "tf_charge.py",
    "a two-component split of the one charge is not fixed by any rule")

# ---------------------------------------------------------------- committed inputs used
committed = []
for key in ("kappa_fitted", "X_share", "cp_measured", "cp_sigma", "kappa_slope",
            "btfr_kappa", "btfr_sigma", "dfree_kappa", "dfree_sigma",
            "D1_A_canonical", "D1_err_canonical", "D1_A_alt", "D1_err_alt", "D1_fail_sigma",
            "lensing_bound_canonical", "lensing_bound_alt_factor",
            "kids_rail_dchi2_canonical", "kids_rail_dchi2_alt", "kids_rail_line",
            "kids_rail_dex_per_point", "L68_median_slip", "L68_Mdyn_Mlens",
            "gw170817_lower", "gw170817_upper", "alpha1_bound", "sef2_relation"):
    val, path, note = K.RECORD[key]
    committed.append(dict(name=key, value=(val if not isinstance(val, tuple) else list(val)),
                          unit="as stated", source=path, note=note))

out = dict(
    lane="KAPPA_TWOFLUID",
    word="FAILS: kappa = 1 - O(v^2/c^2), not 1/2",
    summary=("A two-fluid cold sector does raise the source rank to 2 (two dust streams with a "
             "relative velocity) but its anisotropic stress is bounded by eps <= (v/c)^2, so the "
             "second channel's per-channel engagement is 2 eps <= 2(v/c)^2 and kappa = "
             "1/(1+2 eps) = 1 - O(1e-5), not 1/2. The charge rules out the alternative: one "
             "complex field carries one current but rank 1 (one amplitude), and two independent "
             "fluids carry two currents (rule 2). Reaching kappa = 1/2 needs eps = 1/2, an O(1) "
             "stress that is not cold dust (w = 1/6) and has no static radial equilibrium with "
             "positive density; it gives an O(1) lensing slip: 7692x the framework's own 6.5e-5 "
             "bound and Delta chi^2 ~ 3.6e3 on the KiDS lensing-RAR rail. GW170817 and alpha_1 "
             "pass; they are not the killers."),
    kappa_value_twofluid=1.0,
    kappa_value_measured=dict(value=0.5, sigma=0.0015,
                              source="deepseek_push/PD10_zero_mode_measured.py (SPARC deep slope)"),
    entries=entries,
    committed_inputs=committed,
)
json.dump(out, open(os.path.join(HERE, "numbers.json"), "w"), indent=1)
print(f"wrote numbers.json: {len(entries)} entries, {len(committed)} committed inputs")
for e in entries[:6]:
    print(" ", e["name"], e["value"], e["unit"])
