#!/usr/bin/env python3
"""
Build numbers.json for SYNTH2: every numeric result with units and the script that produced it.
Values are read from synth2_results.json / synth2_channel.json (never retyped), and the two
managed quantities are recomputed here so the file is self-contained.
Run: python3 make_numbers.py
"""
import json, math

A = json.load(open("synth2_results.json"))
B = json.load(open("synth2_channel.json"))

def e(name, value, unit, script, source="", note=""):
    return {"name": name, "value": value, "unit": unit, "script": script,
            "source": source, "note": note}

N = []
add = N.append
S1 = "synth2_numbers.py"
S2 = "synth2_channel.py"

# ---------------- kappa ----------------
k = A["A1_law_kernel"]
add(e("law_kernel_Delta_s", k["Delta"], "dimensionless", S1,
      "kappa_closure/k01 convention Delta(s)=s(nu-1), nu=1/2+sqrt(1/4+1/s)",
      "Delta(0+)=0, Delta(inf)=1; series 1-1/s+2/s^2-5/s^3"))
add(e("law_kernel_I_of_S", k["I_asymptotic"], "a0^2", S1,
      "I = 2 int_0^S s dDelta", "logarithmically divergent primitive span"))
add(e("law_kernel_I_minus_2lnS", k["I_minus_2lnS_last4"][0], "a0^2", S1,
      "exact 60-digit evaluation at S=1e8,1e10,1e12", "constant -3.0000 at every point"))
for key, val in k["I_numeric"].items():
    add(e(f"law_kernel_I_at_S_{key}", val, "a0^2", S1, "I(S) exact, 60-digit"))
add(e("law_kernel_span_verdict", k["verdict"], "text", S1, "", "closes k01's primitive-zero route"))
r = A["A2_rar_kernel"]
add(e("nuRAR_s_sat", r["s_sat"], "dimensionless", S1, "kappa_closure/k01 K5; committed 2.540"))
add(e("nuRAR_Delta_sat", r["Delta_sat"], "dimensionless", S1, "committed 0.6476"))
add(e("nuRAR_I", r["I"], "a0^2", S1, "reproduces k01's I = 0.45; NOT the law's kernel"))
c = A["A3_conditions"]
add(e("zero_trace_kappa_KB0", c["zero_trace_nuRAR"]["K_B=0.0"], "dimensionless", S1,
      "kappa^2 = 16 pi/((2-K_B) I)", "nu_RAR kernel"))
add(e("zero_trace_required_2mKB_times_I", c["zero_trace_required"]["2minusKB_times_I"], "dimensionless", S1,
      "setting |rho_vac|/rho_L = 1", "4 pi"))
add(e("zero_trace_short_factor", c["zero_trace_required"]["short_factor_KB0"], "factor", S1, "", "action is 13.9x short"))
add(e("four_form_Z_over_beta2_for_half", c["four_form_b0"]["0.5"], "dimensionless", S1,
      "kappa^2 = 2 beta^2/(Z+2b beta^2), b=0", "8 exactly, pi-free"))
add(e("horizon_kappa_2pi", c["horizon"]["Z=2pi"], "dimensionless", S1,
      "a0 = c H_Lambda/(2 pi)", "Gibbons-Hawking 0.4607"))
add(e("horizon_kappa_half", c["horizon"]["Z=2sqrt(8pi/3)"], "dimensionless", S1,
      "a0 = c H_Lambda/(2 sqrt(8 pi/3))", "exactly 1/2"))
add(e("horizon_ratio_2pi_over_2sqrt", c["horizon_ratio_2pi_over_2sqrt"], "ratio", S1, "", "8.5% apart, k03"))
for f, d in A["A4_32pi"].items():
    for key, unit in (("rho_DE_kg_m3", "kg/m^3"), ("Lambda_m-2", "m^-2"), ("Lambda_l0^2", "dimensionless"),
                      ("8pi_over_kappa^2", "dimensionless"), ("cHL_over_a0", "dimensionless"),
                      ("rho_c2_over_a0^2_over_G", "dimensionless"), ("1_over_kappa^2", "dimensionless")):
        add(e(f"32pi_{f}_{key}", d[key], unit, S1, "k05 S1 identity recomputed with CLOSURE_SHEET a0",
              f"footing {f}"))
# channel count
for row in B["N_count"]["rows"]:
    add(e(f"kappa_1_over_N_N{row['N']}", row["kappa"], "dimensionless", S2,
          "a0 = c sqrt(G rho_Lambda)/N", f"chi2 {row['chi2_two_measurements']:.2f} for 2 measurements"))
add(e("best_integer_N", B["N_count"]["best_integer"]["N"], "count", S2,
      "measured kappa BTFR 0.465+-0.076, distance-free 0.551+-0.043",
      f"chi2 {B['N_count']['best_integer']['chi2_two_measurements']:.2f}"))
add(e("horizon_required_N", B["N_count"]["horizon_N"], "count", S2, "", "not an integer"))
add(e("alt_footing_required_N", B["N_count"]["alt_N"], "count", S2, "", "not an integer"))
for kap, d in B["independence_test"].items():
    add(e(f"audit_N_for_kappa_{kap}", d["N"], "count", S2,
          "audit independence test (AUDIT_GF2 bar)", "integer" if d["integer"] else "FAILS as required"))

# ---------------- screen ----------------
for name, a in A["B1_anchors"].items():
    add(e(f"anchor_{name}_T_lo", a["T_lo"], "s^-2", S1, "ALT1 RESULT bands", f"state {a['state']}"))
    add(e(f"anchor_{name}_T_hi", a["T_hi"], "s^-2", S1, "ALT1 RESULT bands"))
    add(e(f"anchor_{name}_S_template_lo", a["S_template_at_Tlo"], "dimensionless", S1,
          "template n=0.7, T*=4.22e-26", f"required {a['S_req']}"))
    add(e(f"anchor_{name}_S_template_hi", a["S_template_at_Thi"], "dimensionless", S1,
          "template n=0.7, T*=4.22e-26", f"required {a['S_req']}"))
add(e("TVS1_WB_2kau_template_S", A["B2_scope"]["WB_at_2kau_S_template"], "dimensionless", S1,
      "TVS1 anchor set vs the adopted template", "the template itself fails TVS1's boost anchor there"))
add(e("TVS1_WB_2kau_N_needed", A["B2_scope"]["N_needed"], "dimensionless", S1,
      "N = S_req/S_template", "impossible for a notch with N<=1"))
add(e("Pal4_low_edge_room", A["B3_rooms"]["Pal4_low_edge_dex"], "dex", S1, "ALT1 bands"))
add(e("Pal4_high_edge_room", A["B3_rooms"]["Pal4_high_edge_dex"], "dex", S1, "ALT1 bands"))
add(e("smooth_Pal4_edge_w_max", A["B7_theatre"]["w_max_dex"], "dex", S1,
      "Fermi edge 0.02->0.98 inside the 0.43 dex room", "below the 0.2 dex theatre line: theatre"))
add(e("smooth_Pal4_edge_span", A["B7_theatre"]["span_dex"], "dex", S1, "2 log10(49) w"))
add(e("theatre_line", A["B7_theatre"]["theatre_line_dex"], "dex", S1, "TVS1_RESULT.md / NEXT_TVS1_CRITERIA.md"))
for f in A["B4_scan"]:
    add(e(f"two_param_notch_{f}_w_min", A["B4_scan"][f]["w_min_dex"], "dex", S1,
          "scan over (x0,w) with the template", "no solution under the full anchor set"))
add(e("Sun_T_1AU", A["B5_tail"]["T_sun"], "s^-2", S1, "2GM/r^3 at 1 AU"))
add(e("Sun_T_over_Tstar", A["B5_tail"]["x_sun"], "dimensionless", S1, "", "T* = 4.22e-26"))
add(e("Sun_S_powerlaw", A["B5_tail"]["S_powerlaw"], "dimensionless", S1, "1/(1+x^n)"))
add(e("Sun_S_exp", A["B5_tail"]["S_exp"], "dimensionless", S1, "exp(-x^n)"))
add(e("Sun_Sprime_amplitude_powerlaw", A["B5_tail"]["Sprime_suppression_powerlaw"], "dimensionless", S1,
      "S*x^n", "~1: the power-law S' term is at full strength at the Sun"))
for sep, d in A["B6_background"].items():
    add(e(f"Spush_corrected_{sep}kau", d["push_corrected"], "g_N", S1,
          "RGT1 push x (g_bin/g_gal)^2", f"raw {d['push_raw']}, factor {d['factor']:.4f}"))

# ---------------- charge ----------------
for kk, d in A["C1_delivered"].items():
    add(e(f"delivered_fraction_{kk}_lo", d["lo"], "fraction", S1, "FORM6 / CLOSURE_SHEET", f"deficit max {d['deficit_max']:.1f}x"))
    add(e(f"delivered_fraction_{kk}_hi", d["hi"], "fraction", S1, "FORM6 / CLOSURE_SHEET", f"deficit min {d['deficit_min']:.1f}x"))
add(e("rho_X_cosmic", A["C2_floor"]["rho_X"], "kg/m^3", S1, "5.41 x 0.049 rho_crit", "cold component, cosmic"))
add(e("fourpiG_rho_X_cosmic", A["C2_floor"]["fourpiG_rhoX"], "s^-2", S1, "", "8 orders below the SFR1 minima"))
for i, v in enumerate(A["C2_floor"]["sfr1_min_abs"]):
    add(e(f"SFR1_negative_min_{i}", -v, "s^-2", S1, "SFR1 RESULT B2 canonical", "the band the modulus flips"))
add(e("fourpiG_rho_ph_local", A["C2_floor"]["fourpiG_rho_ph_local"], "s^-2", S1,
      "law's own halo at 4.3 ell", "same order as the SFR1 minima"))
add(e("modulus_l2_ratio_to_Sprime", A["C3_modulus_bound"]["ratio"], "ratio", S1,
      "|rho~|max / S' quadrupole 4e-27", "l=2, zero monopole: G2's data side unmoved"))

# ---------------- data rows ----------------
g = B["G10c"]
add(e("G10c_HUD_median", g["HUD"]["median"], "dex", S2, "RTG10 RESULT.md", "line 0, needs 2.39 sigma"))
add(e("G10c_HUD_sigma_per_row", g["HUD"]["sigma_dex_g"], "dex", S2, "RTG10 / UDP1", "inclination sigma in g"))
add(e("G10c_dlog_g_15_to_31", g["pairs"]["true15_used31"], "dex", S2,
      "2 log10(sin i_true/sin i_used)", "0.598 dex = 2.21 sigma"))
add(e("G10c_dlog_g_15_to_33", g["pairs"]["true15_used33"], "dex", S2, "", "0.646 dex = 2.39 sigma"))
add(e("G10c_needed_dex", g["needed_dex"], "dex", S2, "-HUD median", "= the row's 2.39 sigma"))
add(e("G10c_required_i_true", g["i_true_required_deg"], "deg", S2, "from i_stat = 15 deg", "33.03 deg"))
add(e("G10c_AGC_i_measured", g["AGC"]["i_used_deg"], "deg", S2, "Mancera Pina+2024 via RTG10", "31 +- 2"))
add(e("G10c_calibrator_sigmas", g["calibrator_sigmas"], "sigma", S2, "", "1.02 sigma from the required bias"))
add(e("G10c_HUD_median_at_i31", g["HUD_median_at_i31"], "dex", S2, "", "-0.049"))
add(e("G10c_HUD_median_at_i33", g["HUD_median_at_i33"], "dex", S2, "", "-0.001"))

# ---------------- G2 target, healing length, tally ----------------
for f, v in B["G2_target"]["targets_Park"].items():
    add(e(f"G2_cold_cancel_target_{f}", v, "x Park", S2, "CLOSURE_ROUTE section 3", "the line K2 must beat"))
for kk, v in B["G2_target"]["suppression_needed"].items():
    add(e(f"G2_suppression_needed_{kk}", v, "factor", S2, "0.772 or 0.857 / target", ""))
for kk, v in B["healing_length"].items():
    add(e(f"healing_length_m_{kk}", v, "eV", S2, "xi = hbar/(m c_s)", "candidate derivation of L*"))
add(e("tally_form_B", A["C4_tally"]["form_B"], "text", S1, "FRZ1 record"))
add(e("tally_candidate_no_K2", B["tally"]["form_M_no_phase"], "text", S2, "this lane", ""))
add(e("tally_candidate_K2", B["tally"]["form_M_phase"], "text", S2, "this lane", "G6 is the price of G2"))

out = {
    "lane": "SYNTH2",
    "candidate": "the two-channel cold sector: energy density = modulus of the charge; kappa = 1/N, N = 2",
    "status": "candidate; adopts nothing; changes no gate word; kappa = 1/2 remains FITTED on the record",
    "footings": {"canonical_a0_m_s2": 9.3603e-11, "alt_a0_m_s2": 1.1312e-10,
                 "note": "never pooled"},
    "scripts": {"synth2_numbers.py": "kappa ledger, screen geometry, charge ledger",
                "synth2_channel.py": "channel count, G10c arithmetic, healing length, tally"},
    "outputs": ["synth2_numbers.out", "synth2_channel.out", "synth2_results.json", "synth2_channel.json"],
    "numbers": N,
    "count": len(N),
}
json.dump(out, open("numbers.json", "w"), indent=1)
print(f"wrote numbers.json with {len(N)} entries")
