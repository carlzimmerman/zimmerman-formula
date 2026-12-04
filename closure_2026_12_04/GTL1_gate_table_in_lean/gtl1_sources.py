#!/usr/bin/env python3
"""GTL1: read every number, frozen line and gate word from the pinned commit; write gtl1_facts.json.

Each fact: id, value (decimal string, exact), unit, footing, path, line, excerpt (verbatim substring of the line at the
pinned commit, at most 20 words, contains the value string after the Unicode minus is written '-'), sha256 of the file
at the pin. Gate words are read from TABLE.md's word column at the pin.

    python3 gtl1_sources.py            # writes gtl1_facts.json; exit 0 iff every fact checks
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import re
import subprocess
import sys

PIN = "21899674e4cb3ccc25f0b362cec5f1cc739ea429"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()

P = {
    "TAB": "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md",
    "EVJ": "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/evidence.json",
    "CHK": "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/check_evidence.py",
    "ARA3": "closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md",
    "ARA2": "closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md",
    "FBR": "closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md",
    "FBRC": "closure_2026_12_03/FBR1_form_b_rows_at_p9/FROZEN_CRITERIA.md",
    "FBRH2": "closure_2026_12_03/FBR1_form_b_rows_at_p9/G8B_H2_AT_P9.md",
    "FBRG0": "closure_2026_12_03/FBR1_form_b_rows_at_p9/G0B_AT_P9.md",
    "HFG": "closure_2026_12_04/HFG1_host_free_g11a_own_errors/RESULT.md",
    "MWD": "closure_2026_12_03/MWD1_milky_way_decision_design/RESULT.md",
    "OWN": "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02m_ALL_GATES_NAME_AND_SEARCH.md",
    "C6": "covariant_push_2026_10_22/C6_literal_cassini/README.md",
    "V3X": "rebuild_2026_10_22/V3X_v3s_close_undecided/README.md",
    "AX1": "rebuild_2026_10_22/AX1_action_for_law/v3s/README.md",
    "CF": "closure_2026_11_06/CLOSURE_FINAL.md",
    "V3W": "rebuild_2026_10_22/V3W_v3s_weak_spots/README.md",
    "V3WC": "rebuild_2026_10_22/V3W_v3s_weak_spots/FROZEN_CRITERIA.md",
    "C8": "covariant_push_2026_10_22/C8_instantaneous/README.md",
    "V3SF": "covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md",
    "D10": "doors_push_2026_10_22/D10_native_Lstar/README.md",
    "FT": "closure_2026_11_07/FINAL_THEORY_2026_11_07.md",
    "OD": "closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md",
    "OTA": "closure_2026_11_14/OTA1_outer_share_to_turnaround/RESULT.md",
    "OTAC": "closure_2026_11_14/OTA1_outer_share_to_turnaround/FROZEN_CRITERIA.md",
    "FN1": "finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md",
    "RGK": "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/RESULT.md",
    "BCS": "closure_2026_11_15/BCS1_bounded_closure_statement/BOUNDED_CLOSURE_STATEMENT.md",
    "DR4RES1": "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean",
    "DR4RES1M": "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_MUTATE.lean",
    "FBL1": "closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.lean",
    "FBL1M": "closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_MUTATE.lean",
    "KFP1RUN": "closure_2026_12_03/KFP1_kappa_half_formula_chain/lean_run.txt",
    "ARA2LEAN": "closure_2026_12_03/ARA2_bare_law_relativistic_action/lean/ARA2_arith.lean",
}

# (id, value, unit, footing, file key, line, excerpt). footing: canonical / alt / both.
F = [
    # G1: S3 quadrupole
    ("line.g1.park", "5.2e-27", "s^-2", "both", "ARA3", 39, "<= 5.2e-27 s^-2 (Park 2026, two sigma) on both footings"),
    ("line.g1.gext", "1.778e-10", "m/s^2", "both", "ARA3", 39, "at g_ext = 1.778e-10 m/s^2"),
    ("g1.c.q2max", "1.86e-34", "s^-2", "canonical", "C6", 40, "| 24 pc | 1.04–1.86e-34 | 0.93–1.58e-34 |"),
    ("g1.a.q2max", "1.58e-34", "s^-2", "alt", "C6", 40, "| 24 pc | 1.04–1.86e-34 | 0.93–1.58e-34 |"),
    ("g1.park_ratio", "3.6e-8", "ratio", "both", "C6", 40, "| 2.1e-8 | 3.6e-8 |"),
    ("g1.c.rich", "1.60865e-34", "s^-2", "canonical", "V3X", 60, "| 1.60865e-34 (−0.70 %) | 1.60875e-34 |"),
    ("g1.c.routeF", "1.60875e-34", "s^-2", "canonical", "V3X", 60, "| 1.60865e-34 (−0.70 %) | 1.60875e-34 |"),
    ("g1.a.rich", "1.36859e-34", "s^-2", "alt", "V3X", 61, "| 1.36859e-34 (−0.74 %) | 1.36898e-34 |"),
    ("g1.a.routeF", "1.36898e-34", "s^-2", "alt", "V3X", 61, "| 1.36859e-34 (−0.74 %) | 1.36898e-34 |"),
    ("g1.ax1.max", "1.9e-34", "s^-2", "both", "AX1", 10, "max Q2 1.9e-34 s⁻², margin ≥ 4.8e7 (Hees), ≥ 2.8e7 (Park)"),
    ("g1.ax1.park_margin", "2.8e7", "ratio", "both", "AX1", 10, "max Q2 1.9e-34 s⁻², margin ≥ 4.8e7 (Hees), ≥ 2.8e7 (Park)"),
    ("g1.cassini_ms", "0.063", "ratio to line", "both", "CF", 65, "Cassini [1.6e-7, 0.063]"),
    # G2: b' wide binaries
    ("line.g2.c.lo", "1.1614", "gamma_v", "canonical", "ARA3", 40, "(1.1614-1.1814 canonical, 1.1917-1.2267 alt)"),
    ("line.g2.c.hi", "1.1814", "gamma_v", "canonical", "ARA3", 40, "(1.1614-1.1814 canonical, 1.1917-1.2267 alt)"),
    ("line.g2.a.lo", "1.1917", "gamma_v", "alt", "ARA3", 40, "(1.1614-1.1814 canonical, 1.1917-1.2267 alt)"),
    ("line.g2.a.hi", "1.2267", "gamma_v", "alt", "ARA3", 40, "(1.1614-1.1814 canonical, 1.1917-1.2267 alt)"),
    ("g2.gv_minus_1", "8.1e-6", "gamma_v - 1", "both", "C6", 47, "γ_v − 1 = 8.1e-6 (24 pc)"),
    # G3: S1, S2
    ("line.s1.gamma", "2.3e-5", "|gamma - 1|", "both", "ARA2", 50, "are below 2.3e-5 and 1e-4 at 1 AU"),
    ("line.s1.beta", "1e-4", "|beta - 1|", "both", "ARA2", 50, "are below 2.3e-5 and 1e-4 at 1 AU"),
    ("line.s2.mars", "1.4e-15", "m/s^2", "both", "ARA2", 51, "below 1.4e-15 m/s^2 at Mars and 7.0e-15 m/s^2 at Saturn"),
    ("line.s2.saturn", "7.0e-15", "m/s^2", "both", "ARA2", 51, "below 1.4e-15 m/s^2 at Mars and 7.0e-15 m/s^2 at Saturn"),
    ("g3.c.gamma", "9.8e-14", "|gamma - 1|", "canonical", "V3W", 20, "remainder ≤ 9.8e-14 out to 10 AU"),
    ("g3.c.beta", "1.1e-12", "|beta - 1|", "canonical", "V3W", 20, "β = 1; remainder ≤ 1.1e-12 at Mercury"),
    ("g3.a.gamma", "1.3e-13", "|gamma - 1|", "alt", "V3W", 20, "Remainder ≤ 1.3e-13; β = 1, remainder ≤ 1.1e-12"),
    ("g3.a.beta", "1.1e-12", "|beta - 1|", "alt", "V3W", 20, "Remainder ≤ 1.3e-13; β = 1, remainder ≤ 1.1e-12"),
    ("g3.lstar_ref", "24", "pc", "both", "C6", 45, "At 24 pc that is Mars 0.173, Saturn 0.035 and"),
    ("g3.mars", "0.173", "ratio to bound", "both", "C6", 45, "At 24 pc that is Mars 0.173, Saturn 0.035 and"),
    ("g3.saturn", "0.035", "ratio to bound", "both", "C6", 45, "At 24 pc that is Mars 0.173, Saturn 0.035 and"),
    ("g3.mars_ms", "0.617", "ratio to bound", "both", "CF", 65, "G1 Mars [0, 0.617]"),
    ("g3.mars_at_floor_table", "0.21", "ratio to bound", "canonical", "TAB", 42,
     "Mars 0.173 of its bound at L* 24 pc (0.21 at 21.68 pc by L*^-2, arithmetic here)"),
    # G4
    ("line.g4.lo", "-3e-15", "dv/c", "both", "V3W", 23, "(GW170817 [−3e-15, 7e-16])"),
    ("line.g4.hi", "7e-16", "dv/c", "both", "V3W", 23, "(GW170817 [−3e-15, 7e-16])"),
    ("g4.c.dv", "5.1e-32", "|dv/c|", "canonical", "V3W", 23, "≤ 5.1e-32 at 100 Hz"),
    ("g4.a.dv", "6.2e-32", "|dv/c|", "alt", "V3W", 23, "**PASS.** ≤ 6.2e-32"),
    # G6
    ("line.g6.c.floor", "21.68", "pc", "canonical", "D10", 9, "L★_95 = 21.68 pc (canonical), 22.85 pc (alt)."),
    ("line.g6.a.floor", "22.85", "pc", "alt", "D10", 9, "L★_95 = 21.68 pc (canonical), 22.85 pc (alt)."),
    ("g6.c.lstar", "21.7", "pc", "canonical", "FT", 24, "L* >= 21.7 / 22.9 pc"),
    ("g6.a.lstar", "22.9", "pc", "alt", "FT", 24, "L* >= 21.7 / 22.9 pc"),
    # G9
    ("line.g9.alpha2", "2.4e-7", "|alpha2|", "both", "C8", 75, "which is 1.7e-7 of |α₂| < 2.4e-7."),
    ("g9.tilt_ratio", "1.7e-7", "ratio to bound", "both", "C8", 75, "which is 1.7e-7 of |α₂| < 2.4e-7."),
    ("g9.tilt", "4.1e-14", "alpha2-equivalent", "both", "C8", 75, "(r/L★)² = 4.1e-14 at 1 AU (L★ = 24 pc)"),
    ("g9.resid", "3.6e-10", "alpha residual", "both", "V3SF", 60, "α₁ = α₂ = 0 at PPN order for every β; residuals ≤ 3.6e-10"),
    # G10a
    ("line.g10a", "0.0660", "dex rms", "both", "OD", 25, "pass, rms 0.0563 / 0.0558 against a line of 0.0660"),
    ("g10a.c.rms", "0.0563", "dex rms", "canonical", "OD", 25, "pass, rms 0.0563 / 0.0558 against a line of 0.0660"),
    ("g10a.a.rms", "0.0558", "dex rms", "alt", "OD", 25, "pass, rms 0.0563 / 0.0558 against a line of 0.0660"),
    # G10b
    ("line.g10b", "0.15", "tilt", "both", "CF", 25, "FAIL canonical (+0.170 vs 0.15; bootstrap sd 0.127), PASS alt (+0.090)"),
    ("g10b.c.tilt", "0.170", "tilt", "canonical", "CF", 25, "FAIL canonical (+0.170 vs 0.15; bootstrap sd 0.127), PASS alt (+0.090)"),
    ("g10b.c.sd", "0.127", "tilt", "canonical", "CF", 25, "FAIL canonical (+0.170 vs 0.15; bootstrap sd 0.127), PASS alt (+0.090)"),
    ("g10b.a.tilt", "0.090", "tilt", "alt", "CF", 25, "FAIL canonical (+0.170 vs 0.15; bootstrap sd 0.127), PASS alt (+0.090)"),
    # G10d
    ("line.g10d", "0.15", "dex", "both", "CF", 40, "G7 line 0.15 dex"),
    ("g10d.c", "0.210", "dex", "canonical", "CF", 40, "D (Kroupa) +0.210 canonical / +0.189 alt"),
    ("g10d.a", "0.189", "dex", "alt", "CF", 40, "D (Kroupa) +0.210 canonical / +0.189 alt"),
    # G11a (FBR1 at P9, after the audit's fix) and HFG1 beside
    ("line.g11a.group", "2", "sigma", "both", "FBRC", 43, "every radius group's amplitude A is within 2 sigma of 1 AND the chi^2 p-value is >= 0.01"),
    ("line.g11a.p", "0.01", "p-value", "both", "FBRC", 43, "every radius group's amplitude A is within 2 sigma of 1 AND the chi^2 p-value is >= 0.01"),
    ("g11a.c.g05", "0.142", "dex", "canonical", "FBR", 104, "**+0.142 (+6.2 sigma)** / **-0.316 (-8.6 sigma)** | 319"),
    ("g11a.c.g05_sig", "6.2", "sigma", "canonical", "FBR", 104, "**+0.142 (+6.2 sigma)** / **-0.316 (-8.6 sigma)** | 319"),
    ("g11a.c.g13", "-0.316", "dex", "canonical", "FBR", 104, "**+0.142 (+6.2 sigma)** / **-0.316 (-8.6 sigma)** | 319"),
    ("g11a.c.g13_sig", "-8.6", "sigma", "canonical", "FBR", 104, "**+0.142 (+6.2 sigma)** / **-0.316 (-8.6 sigma)** | 319"),
    ("g11a.c.chi2", "319", "chi^2", "canonical", "FBR", 104, "**+0.142 (+6.2 sigma)** / **-0.316 (-8.6 sigma)** | 319"),
    ("g11a.a.g05", "0.139", "dex", "alt", "FBR", 105, "**+0.139 (+6.0 sigma)** / **-0.317 (-8.6 sigma)** | 317"),
    ("g11a.a.g05_sig", "6.0", "sigma", "alt", "FBR", 105, "**+0.139 (+6.0 sigma)** / **-0.317 (-8.6 sigma)** | 317"),
    ("g11a.a.g13", "-0.317", "dex", "alt", "FBR", 105, "**+0.139 (+6.0 sigma)** / **-0.317 (-8.6 sigma)** | 317"),
    ("g11a.a.g13_sig", "-8.6", "sigma", "alt", "FBR", 105, "**+0.139 (+6.0 sigma)** / **-0.317 (-8.6 sigma)** | 317"),
    ("g11a.a.chi2", "317", "chi^2", "alt", "FBR", 105, "**+0.139 (+6.0 sigma)** / **-0.317 (-8.6 sigma)** | 317"),
    ("g11a.dof", "48", "dof", "both", "FBR", 102, "| chi^2 / 48 |"),
    ("hfg1.c.p", "0.0013", "p-value", "canonical", "HFG", 34, "**83.0, p 0.0013** | FAILS |"),
    ("hfg1.a.p", "0.0027", "p-value", "alt", "HFG", 35, "**79.7, p 0.0027** | FAILS |"),
    # G11c
    ("line.g11c", "2", "sigma_tot", "both", "V3WC", 95, "PASS iff |A − 1| ≤ 2σ_tot on D1 **and** D2 is not more than 2σ_tot from 1"),
    ("g11c.c.A", "1.129", "amplitude", "canonical", "V3W", 22, "KiDS isolated: A = 1.129 ± 0.206 (+0.6σ). GH1 matched hosts: A = 0.974 ± 0.248"),
    ("g11c.c.sA", "0.206", "amplitude", "canonical", "V3W", 22, "KiDS isolated: A = 1.129 ± 0.206 (+0.6σ). GH1 matched hosts: A = 0.974 ± 0.248"),
    ("g11c.c.D2", "0.974", "amplitude", "canonical", "V3W", 22, "KiDS isolated: A = 1.129 ± 0.206 (+0.6σ). GH1 matched hosts: A = 0.974 ± 0.248"),
    ("g11c.c.sD2", "0.248", "amplitude", "canonical", "V3W", 22, "KiDS isolated: A = 1.129 ± 0.206 (+0.6σ). GH1 matched hosts: A = 0.974 ± 0.248"),
    ("g11c.a.A", "1.035", "amplitude", "alt", "V3W", 22, "**PASS.** A = 1.035 ± 0.187 (+0.2σ); GH1: 0.890 ± 0.227"),
    ("g11c.a.sA", "0.187", "amplitude", "alt", "V3W", 22, "**PASS.** A = 1.035 ± 0.187 (+0.2σ); GH1: 0.890 ± 0.227"),
    ("g11c.a.D2", "0.890", "amplitude", "alt", "V3W", 22, "**PASS.** A = 1.035 ± 0.187 (+0.2σ); GH1: 0.890 ± 0.227"),
    ("g11c.a.sD2", "0.227", "amplitude", "alt", "V3W", 22, "**PASS.** A = 1.035 ± 0.187 (+0.2σ); GH1: 0.890 ± 0.227"),
    # G13a (OTA1 under ZN4's line; the base value as TABLE.md quotes it)
    ("line.g13a", "2", "Z", "both", "OTAC", 27, "A key passes when |Z| <= 2 in both h cells at that f* (ZN4's line)"),
    ("g13a.base", "4.41", "Z", "both", "OD", 34, "fail: ZN4 +4.41 with statistics only, about +3.0 to +3.5 with systematics"),
    ("g13a.sys_lo", "3.0", "Z", "both", "OD", 34, "fail: ZN4 +4.41 with statistics only, about +3.0 to +3.5 with systematics"),
    ("g13a.c.f1h1", "3.64", "Z", "canonical", "OTA", 14, "**+3.64 / +3.31 ; +3.64 / +3.31** | **+3.39 / +3.08 ; +3.39 / +3.07**"),
    ("g13a.c.f1h2", "3.31", "Z", "canonical", "OTA", 14, "**+3.64 / +3.31 ; +3.64 / +3.31** | **+3.39 / +3.08 ; +3.39 / +3.07**"),
    ("g13a.c.f2h1", "3.39", "Z", "canonical", "OTA", 14, "**+3.64 / +3.31 ; +3.64 / +3.31** | **+3.39 / +3.08 ; +3.39 / +3.07**"),
    ("g13a.c.f2h2", "3.08", "Z", "canonical", "OTA", 14, "**+3.64 / +3.31 ; +3.64 / +3.31** | **+3.39 / +3.08 ; +3.39 / +3.07**"),
    ("g13a.a.f1h1", "3.64", "Z", "alt", "OTA", 14, "**+3.64 / +3.31 ; +3.64 / +3.31** | **+3.39 / +3.08 ; +3.39 / +3.07**"),
    ("g13a.a.f1h2", "3.31", "Z", "alt", "OTA", 14, "**+3.64 / +3.31 ; +3.64 / +3.31** | **+3.39 / +3.08 ; +3.39 / +3.07**"),
    ("g13a.a.f2h1", "3.39", "Z", "alt", "OTA", 14, "**+3.64 / +3.31 ; +3.64 / +3.31** | **+3.39 / +3.08 ; +3.39 / +3.07**"),
    ("g13a.a.f2h2", "3.07", "Z", "alt", "OTA", 14, "**+3.64 / +3.31 ; +3.64 / +3.31** | **+3.39 / +3.08 ; +3.39 / +3.07**"),
    # G12 (TABLE.md's verbatim excerpt; numbers certified in DR4RES1) and MWD1 beside
    ("g12.c.chiF", "7.72", "chi^2", "canonical", "TAB", 62, "chi2 form B 7.72 against the best predicted halo 7.24 (canonical), 7.01 against 7.24 (alt)"),
    ("g12.c.chiH", "7.24", "chi^2", "canonical", "TAB", 62, "chi2 form B 7.72 against the best predicted halo 7.24 (canonical), 7.01 against 7.24 (alt)"),
    ("g12.a.chiF", "7.01", "chi^2", "alt", "TAB", 62, "chi2 form B 7.72 against the best predicted halo 7.24 (canonical), 7.01 against 7.24 (alt)"),
    ("g12.a.chiH", "7.24", "chi^2", "alt", "TAB", 62, "chi2 form B 7.72 against the best predicted halo 7.24 (canonical), 7.01 against 7.24 (alt)"),
    ("mwd1.c.delta", "-0.43", "chi^2", "canonical", "MWD", 21, "| 17.75 / 13.59 / **12.27** / 13.34 | -0.43 | LEVEL |"),
    ("mwd1.a.delta", "1.62", "chi^2", "alt", "MWD", 22, "| 17.75 / 13.59 / **12.27** / 13.34 | +1.62 | LEVEL |"),
    # G15 (TABLE.md's verbatim excerpt; label certified in DR4RES1)
    ("g15.c.gamma", "1.1375", "gamma-hat", "canonical", "TAB", 69, "canonical gamma-hat 1.1375, sigma_fit 0.0475, sigma_b 0.0629, +2.19 sigma from Newton"),
    ("g15.c.sigma_b", "0.0629", "gamma-hat", "canonical", "TAB", 69, "canonical gamma-hat 1.1375, sigma_fit 0.0475, sigma_b 0.0629, +2.19 sigma from Newton"),
    ("g15.a.gamma", "1.1575", "gamma-hat", "alt", "TAB", 69, "alt 1.1575, 0.0487, 0.0572, +2.75 sigma"),
    ("g15.a.sigma_b", "0.0572", "gamma-hat", "alt", "TAB", 69, "alt 1.1575, 0.0487, 0.0572, +2.75 sigma"),
    ("g15.c.edge", "1.1887", "gamma-hat", "canonical", "TAB", 69, "screened excluded if >= 1.1887; sub-Newton if <= 0.8113"),
    ("g15.a.edge", "1.1716", "gamma-hat", "alt", "TAB", 69, "screened excluded if >= 1.1716; sub-Newton if <= 0.8284"),
    # information numbers beside not-arithmetic rows
    ("g8b.ladder", "14.6", "percent", "both", "FN1", 23, "the l = 1-4 spectral ladder misses at 14.6 % against 5 %"),
    ("g8b.ladder_line", "5", "percent", "both", "FN1", 23, "the l = 1-4 spectral ladder misses at 14.6 % against 5 %"),
    ("g8b.p0_ladder", "2.3", "percent", "both", "FBR", 20, "The 20 -> 24 change is 2.3 % / 2.3 % (< 5 %)"),
    ("g11b.c.ratio", "0.487", "ratio", "canonical", "RGK", 39, "| canonical | early | primary | 0.487 +- 0.071 |"),
    ("g14.lcdm", "3732.7550", "likelihood", "both", "BCS", 123, "LCDM reads 3732.7550 and form B 3732.7558"),
    ("g14.formB", "3732.7558", "likelihood", "both", "BCS", 123, "LCDM reads 3732.7550 and form B 3732.7558"),
]

GATE_ROW = re.compile(r"(G\d+[a-d]?|R25|R21|R36|RKZ)")


def show(path):
    return subprocess.check_output(["git", "show", "%s:%s" % (PIN, path)], cwd=ROOT)


def norm(s):
    return s.replace("−", "-")


def table_words(text):
    """TABLE.md word column at the pin: [(id, footing, word, line)] (check_evidence.py's parse)."""
    out = []
    for i, ln in enumerate(text.split("\n"), 1):
        if not ln.startswith("| "):
            continue
        cells = [x.strip() for x in re.split(r"(?<!\\)\|", ln.strip().strip("|"))]
        if len(cells) < 4 or not GATE_ROW.fullmatch(cells[0].strip("*")):
            continue
        out.append((cells[0].strip("*"), cells[2], cells[3].strip("*"), i))
    return out


def main():
    shas, lines, fails = {}, {}, []
    for k, path in P.items():
        raw = show(path)
        shas[path] = hashlib.sha256(raw).hexdigest()
        lines[k] = raw.decode("utf-8").split("\n")
    facts = []
    seen = set()
    for (fid, val, unit, foot, key, ln, exc) in F:
        if fid in seen:
            fails.append("duplicate id %s" % fid)
        seen.add(fid)
        L = lines[key]
        src = L[ln - 1] if 1 <= ln <= len(L) else ""
        ok_exc = exc in src
        ok_len = len(exc.split()) <= 20
        ok_val = val.lstrip("-") in norm(exc)
        if not (ok_exc and ok_len and ok_val):
            fails.append("%s: excerpt on line %s %s, words %d, value in excerpt %s" % (fid, ln, ok_exc, len(exc.split()), ok_val))
        facts.append({"id": fid, "value": val, "unit": unit, "footing": foot, "path": P[key], "line": ln,
                      "excerpt": exc, "sha256": shas[P[key]]})
    words = []
    for (rid, foot, word, ln) in table_words("\n".join(lines["TAB"])):
        words.append({"row": rid, "footing": foot, "word": word, "path": P["TAB"], "line": ln,
                      "sha256": shas[P["TAB"]]})
    out = {"lane": "GTL1", "pinned_commit": PIN, "read_with": "git show <commit>:<path>", "files": shas,
           "facts": facts, "table_words": words,
           "note": "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."}
    with open(os.path.join(HERE, "gtl1_facts.json"), "w") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print("facts %d, table word rows %d, files %d" % (len(facts), len(words), len(shas)))
    for x in fails:
        print("FAIL", x)
    print("ALL FACTS CHECK" if not fails else "FACTS FAIL: %d" % len(fails))
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main())
