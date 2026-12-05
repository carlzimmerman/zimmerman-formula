#!/usr/bin/env python3
"""GTL4: read every number, frozen line and word this lane uses from the pinned commit; write gtl4_facts.json.

Each fact: id, value (a decimal string, or a word), unit, footing, path, line, excerpt (a verbatim substring of that
line at the pinned commit, at most 20 words, containing the value string once the Unicode minus is written '-'), and
the sha256 of the file at the pin.

    python3 -I gtl4_sources.py      # writes gtl4_facts.json; exit 0 iff every fact checks
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import subprocess
import sys

PIN = "21f11e37cc1f2eafba383932e4253f95ae4c9584"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()

P = {
    "TAB": "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md",
    "ARA3": "closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md",
    "ARA2": "closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md",
    "G0B": "closure_2026_12_03/FBR1_form_b_rows_at_p9/G0B_AT_P9.md",
    "A3": "closure_2026_12_03/FBR1_form_b_rows_at_p9/AMENDMENT_A3_G0B_AT_P9.md",
    "A4": "closure_2026_12_03/FBR1_form_b_rows_at_p9/AMENDMENT_A4_ROWS_12_13.md",
    "F6": "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md",
    "JCS": "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md",
    "AC18C": "action_search_2026_11_05/AC18_constraint_causality/FROZEN_CRITERIA.md",
    "AC18R": "action_search_2026_11_05/AC18_constraint_causality/README.md",
    "SV2": "closure_2026_11_06/SV2_causality/README.md",
    "OD8": "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md",
    "QX4C": "closure_2026_11_06/QX4_udg/FROZEN_CRITERIA.md",
    "QX4O": "closure_2026_11_06/QX4_udg/iter1.out",
    "SV4C": "closure_2026_11_06/SV4_udg/FROZEN_CRITERIA.md",
    "SV4C3": "closure_2026_11_06/SV4_udg/iter_3/FROZEN_CRITERIA.md",
    "SV4R": "closure_2026_11_06/SV4_udg/README.md",
    "CF": "closure_2026_11_06/CLOSURE_FINAL.md",
    "HIWC": "closure_2026_11_19/HIW1_udg_hi_width_red_team/FROZEN_CRITERIA.md",
    "HIWR": "closure_2026_11_19/HIW1_udg_hi_width_red_team/RESULT.md",
    "CDTC": "closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/CANDIDATES_FROZEN.md",
    "CDTR": "closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/RESULT.md",
    "KO2C": "closure_2026_11_09/KO2_kids_own_field_by_type/FROZEN_CRITERIA.md",
    "KO2R": "closure_2026_11_09/KO2_kids_own_field_by_type/RESULT.md",
    "RGKC": "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/FROZEN_CRITERIA.md",
    "RGKR": "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/RESULT.md",
    "RB1C": "closure_2026_11_09/RB1_form_b_hot_systems/FROZEN_CRITERIA.md",
    "RB1R": "closure_2026_11_09/RB1_form_b_hot_systems/RESULT.md",
    "RB1PY": "closure_2026_11_09/RB1_form_b_hot_systems/rb1.py",
    "SC": "closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md",
    "GO2C": "closure_2026_11_12/GO2_group_outskirts_desi_groups/FROZEN_CRITERIA.md",
    "GO2R": "closure_2026_11_12/GO2_group_outskirts_desi_groups/RESULT.md",
    "WLJ1C": "closure_2026_11_13/WLJ1_power_and_lensing_amplitude_with_split/FROZEN_CRITERIA.md",
    "WLJ2C": "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction/FROZEN_CRITERIA.md",
    "WLJ2R": "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md",
    "FRZ1C": "closure_2026_11_10/FRZ1_forest_redistribution_at_z/FROZEN_CRITERIA.md",
    "XJ1R": "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/RESULT.md",
    "RB2C": "closure_2026_11_09/RB2_form_b_hosted_rows/FROZEN_CRITERIA.md",
    "RB2O": "closure_2026_11_09/RB2_form_b_hosted_rows/rb2.out",
    "P4C": "rebuild_2026_10_22/P4_v3_galaxy_tiles/FROZEN_CRITERIA.md",
    "P4R": "rebuild_2026_10_22/P4_v3_galaxy_tiles/README.md",
    "V3SF": "covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md",
    "JCL1L": "closure_2026_11_28/JCL1_joint_closure_statement/JCL1.lean",
    "NOGO1L": "closure_2026_11_24/NOGO1_counted_once_halo_no_go/NOGO1.lean",
    "SV2CL": "fable_independent_2026/lean_2026/SV2_causality.lean",
    "SV2RL": "fable_independent_2026/lean_2026/SV2_repair.lean",
}

B, C, A = "both", "canonical", "alt"
# (id, value, unit, footing, file key, line, excerpt)
F = [
    # ---- G0b
    ("word.g0b", "FAILS", "word", B, "TAB", 39, "| G0b | rules 5 (hot branch) and 6 (the joint) | both | FAILS |"),
    ("line.g0", "derived, not assumed", "line", B, "ARA3", 38, "the action is written and its static weak-field limit is derived, not assumed"),
    ("g0b.rules", "Rules, not solutions", "word", B, "F6", 50, "Rules, not solutions: the hot branch (rule 5) and the joint (rule 6)."),
    ("g0b.jcl1", "NOT CONSTRUCTIBLE", "word", B, "JCS", 14, "it is NOT CONSTRUCTIBLE in form B's action family."),
    ("g0b.deliv.seed.lo", "1", "% of the charge", B, "F6", 55, "delivers 1 to 7 % of it (S-seed), and 2 to 12 %"),
    ("g0b.deliv.seed.hi", "7", "% of the charge", B, "F6", 55, "delivers 1 to 7 % of it (S-seed), and 2 to 12 %"),
    ("g0b.deliv.seeded.hi", "12", "% of the charge", B, "F6", 55, "delivers 1 to 7 % of it (S-seed), and 2 to 12 %"),
    ("g0b.word.fbr1", "FAILS AT P9 TOO", "word", B, "G0B", 3, "**Word: FAILS AT P9 TOO, both footings.**"),
    ("g0b.mark.r1", "INDEPENDENT OF mu_K", "mark", B, "G0B", 12, "**INDEPENDENT OF mu_K.**"),
    ("g0b.mark.r2", "HOLDS AT P9 BY CHECK", "mark", B, "G0B", 13, "**HOLDS AT P9 BY CHECK.**"),
    ("g0b.r2.c.kc", "38.59", "k_c r_M", C, "G0B", 13, "finds k_c r_M = 38.59 against mu_K r_M = 38.6 (canonical; 35.10 / 35.1 alt)"),
    ("g0b.r2.c.mu", "38.6", "mu_K r_M", C, "G0B", 13, "finds k_c r_M = 38.59 against mu_K r_M = 38.6 (canonical; 35.10 / 35.1 alt)"),
    ("g0b.r2.a.kc", "35.10", "k_c r_M", A, "G0B", 13, "finds k_c r_M = 38.59 against mu_K r_M = 38.6 (canonical; 35.10 / 35.1 alt)"),
    ("g0b.r2.a.mu", "35.1", "mu_K r_M", A, "G0B", 13, "finds k_c r_M = 38.59 against mu_K r_M = 38.6 (canonical; 35.10 / 35.1 alt)"),
    ("g0b.mark.r3", "NOT RECOMPUTED AT P9", "mark", B, "G0B", 14, "**NOT RECOMPUTED AT P9.**"),
    ("g0b.mark.r4", "INDEPENDENT OF mu_K", "mark", B, "G0B", 15, "**INDEPENDENT OF mu_K**"),
    ("g0b.door.h10", "Shut by result 3's price (NOT RECOMPUTED) **and** by result 2 (holds)", "reasons", B, "G0B", 16,
     "Shut by result 3's price (NOT RECOMPUTED) **and** by result 2 (holds)"),
    ("g0b.door.aek1", "Shut by the fold (INDEPENDENT", "reasons", B, "G0B", 17, "Shut by the fold (INDEPENDENT: the frame's dynamics, no mu_K)"),
    ("g0b.door.aek1b", "a property of the key, not of the background value", "reasons", B, "G0B", 17,
     "which is a property of the key, not of the background value."),
    ("line.a3.fails", "FAILS AT P9 TOO", "rule", B, "A3", 16,
     "**FAILS AT P9 TOO.** Every result that shuts a door is INDEPENDENT or HOLDS AT P9 BY CHECK, and no"),
    ("line.a3.sole", "sole reason", "rule", B, "A3", 17, "NOT-RECOMPUTED item is the sole reason a door is shut."),
    ("line.a3.reopened", "RE-OPENED AT P9", "rule", B, "A3", 18, "**RE-OPENED AT P9 (NOT DECIDED).** Some door is shut only by an item NOT RECOMPUTED at P9."),
    # ---- G8c, criterion A
    ("word.g8c", "FAILS", "word", B, "TAB", 50, "| G8c | H3 causality (instantaneous modes) | both | FAILS |"),
    ("line.ara2.h3", "Causality (instantaneous modes)", "line", B, "ARA2", 61, "| H3 | Causality (instantaneous modes) | PASSES or FAILS only if computed;"),
    ("od8.critA", "FAILS", "word", B, "OD8", 38, "Criterion A, the light cone, reads **FAILS** for form B and for every theory of its family;"),
    ("line.ac18.critA", "light-cone causality", "line", B, "AC18C", 20,
     "Criterion A (light-cone causality): no conserved baryonic source changes a gauge-invariant local"),
    ("line.ac18.a3", "0", "line", B, "AC18C", 74, "A3 (the verdict): FAIL (criterion A violated) if |delta v(x)| > 0 and |delta O(x)| > 0 at"),
    ("line.ac18.both", "both footings", "line", B, "AC18C", 75, "sampled observer outside the cone on both footings,"),
    ("line.ac18.floor", "1e6", "x floor", B, "AC18C", 76, "required > 1e6 x the double-precision floor of the evaluated"),
    ("ac18.x.c", "1.15", "x", C, "AC18C", 62, "x = 1.15 / 2.6."),
    ("ac18.x.a", "2.6", "x", A, "AC18C", 62, "x = 1.15 / 2.6."),
    ("ac18.c.r1.ctr", "0.30", "ct/r", C, "AC18R", 51, "| canonical | 1 s, 1e9 m | 0.30 | 3.6e-67 to 9.7e-67 | 6e-77 to 3e-76 |"),
    ("ac18.c.r1.dv", "3.6e-67", "m/s", C, "AC18R", 51, "| canonical | 1 s, 1e9 m | 0.30 | 3.6e-67 to 9.7e-67 | 6e-77 to 3e-76 |"),
    ("ac18.c.r1.dO", "6e-77", "dO/O", C, "AC18R", 51, "| canonical | 1 s, 1e9 m | 0.30 | 3.6e-67 to 9.7e-67 | 6e-77 to 3e-76 |"),
    ("ac18.c.r2.ctr", "0.03", "ct/r", C, "AC18R", 52, "| canonical | 1 s, 1e10 m | 0.03 | 3.5e-72 to 1.0e-71 | 3e-83 to 4e-82 |"),
    ("ac18.c.r2.dv", "3.5e-72", "m/s", C, "AC18R", 52, "| canonical | 1 s, 1e10 m | 0.03 | 3.5e-72 to 1.0e-71 | 3e-83 to 4e-82 |"),
    ("ac18.c.r2.dO", "3e-83", "dO/O", C, "AC18R", 52, "| canonical | 1 s, 1e10 m | 0.03 | 3.5e-72 to 1.0e-71 | 3e-83 to 4e-82 |"),
    ("ac18.a.r1.ctr", "0.30", "ct/r", A, "AC18R", 53, "| alt | 1 s, 1e9 m | 0.30 | 9.2e-67 to 7.8e-66 | 2e-76 to 4e-75 |"),
    ("ac18.a.r1.dv", "9.2e-67", "m/s", A, "AC18R", 53, "| alt | 1 s, 1e9 m | 0.30 | 9.2e-67 to 7.8e-66 | 2e-76 to 4e-75 |"),
    ("ac18.a.r1.dO", "2e-76", "dO/O", A, "AC18R", 53, "| alt | 1 s, 1e9 m | 0.30 | 9.2e-67 to 7.8e-66 | 2e-76 to 4e-75 |"),
    ("ac18.a.r2.ctr", "0.03", "ct/r", A, "AC18R", 54, "| alt | 1 s, 1e10 m | 0.03 | 8.9e-72 to 8.6e-71 | 3e-82 to 4e-81 |"),
    ("ac18.a.r2.dv", "8.9e-72", "m/s", A, "AC18R", 54, "| alt | 1 s, 1e10 m | 0.03 | 8.9e-72 to 8.6e-71 | 3e-82 to 4e-81 |"),
    ("ac18.a.r2.dO", "3e-82", "dO/O", A, "AC18R", 54, "| alt | 1 s, 1e10 m | 0.03 | 8.9e-72 to 8.6e-71 | 3e-82 to 4e-81 |"),
    ("ac18.floorratio", "4e15", "x floor", B, "AC18R", 56, "They sit 4e15 above the"),
    ("sv2.word", "NO REPAIR IN CLASS", "word", B, "SV2", 16, "| iter_2 | **NO REPAIR IN CLASS** |"),
    ("sv2.alpha.window", "2.8e-15", "alpha", B, "SV2", 83, "On the alpha = 2 beta line, alpha <= 2.8e-15."),
    ("sv2.alpha.big", "2.5e-5", "alpha", B, "SV2", 73, "<= 5.8e-5 / 1.6e-4 at alpha = 2.5e-5."),
    # ---- G10c
    ("word.g10c", "FAILS", "word", B, "TAB", 56, "| G10c | low-surface-brightness discs: AGC 114905, Malin 1, and 105 HI-rich UDGs (HUDs) | both | FAILS |"),
    ("cf.agc", "FAIL: NOT RESCUED", "word", B, "CF", 54, "| AGC 114905 | FAIL: NOT RESCUED by EFE, both footings."),
    ("cf.malin", "FAIL: no mechanism in the action", "word", B, "CF", 55, "| Malin 1 | FAIL: no mechanism in the action |"),
    ("line.qx4.rescued", "0.05", "p", B, "QX4C", 19, "RESCUED: chi2 p >= 0.05 at the published i0, D and M/L,"),
    ("line.qx4.notrescued", "0.05", "p", B, "QX4C", 23, "NOT RESCUED: no allowed input value reaches p >= 0.05."),
    ("line.sv4.notrescued", "0.05", "p", B, "SV4C", 29, "**NOT RESCUED**: no in-errors corner reaches p >= 0.05."),
    ("line.sv4.efe", "lower edge", "line", B, "SV4C3", 41, "NOT RESCUED (field excluded): g_bound < the window's lower edge."),
    ("line.sv4.efe.ne", "NOT EVALUABLE", "line", B, "SV4C3", 42, "if g_bound >= the lower edge, the label is NOT EVALUABLE (bound too loose)"),
    ("qx4.agc.c.p", "5.37e-149", "p", C, "QX4O", 16, "chi2 exact 699.8/5 p 5.37e-149"),
    ("qx4.agc.a.p", "3.15e-177", "p", A, "QX4O", 19, "chi2 exact 830.3/5 p 3.15e-177"),
    ("qx4.mal.c.p", "3.81e-11", "p", C, "QX4O", 25, "chi2 exact 54.7/4 p 3.81e-11"),
    ("qx4.mal.a.p", "1.10e-08", "p", A, "QX4O", 28, "chi2 exact 42.9/4 p 1.10e-08"),
    ("qx4.malA2.c.p", "1.40e-11", "p", C, "QX4O", 34, "chi2 exact 56.7/4 p 1.40e-11"),
    ("qx4.malA2.a.p", "7.13e-19", "p", A, "QX4O", 37, "chi2 exact 91.3/4 p 7.13e-19"),
    ("sv4.agc.c.p", "7e-22", "p", C, "SV4R", 17, "**NOT RESCUED**: chi2 108.8 / 143.8 (p 7e-22 / 3e-29)"),
    ("sv4.agc.a.p", "3e-29", "p", A, "SV4R", 17, "**NOT RESCUED**: chi2 108.8 / 143.8 (p 7e-22 / 3e-29)"),
    ("sv4.agc.c.bound", "0.018", "a0", C, "SV4R", 18, "(bound 0.018 / 0.015 a0 vs window edge 0.070 / 0.071)"),
    ("sv4.agc.a.bound", "0.015", "a0", A, "SV4R", 18, "(bound 0.018 / 0.015 a0 vs window edge 0.070 / 0.071)"),
    ("sv4.agc.c.edge", "0.070", "a0", C, "SV4R", 18, "(bound 0.018 / 0.015 a0 vs window edge 0.070 / 0.071)"),
    ("sv4.agc.a.edge", "0.071", "a0", A, "SV4R", 18, "(bound 0.018 / 0.015 a0 vs window edge 0.070 / 0.071)"),
    ("sv4.agc.c.mond", "0.14", "a0", C, "SV4R", 18, "MOND reading NOT EVALUABLE (bound 0.14 / 0.13 too loose;"),
    ("sv4.agc.a.mond", "0.13", "a0", A, "SV4R", 18, "MOND reading NOT EVALUABLE (bound 0.14 / 0.13 too loose;"),
    ("sv4.mal.c.chi2", "56.1", "chi2", C, "SV4R", 19, "**NOT RESCUED**: best of 24 corners chi2 56.1 / 71.4"),
    ("sv4.mal.a.chi2", "71.4", "chi2", A, "SV4R", 19, "**NOT RESCUED**: best of 24 corners chi2 56.1 / 71.4"),
    ("sv4.mal.dof", "4", "dof", B, "SV4R", 51, "(canonical, chi2 56.1/4)"),
    ("line.hiw1.low", "-0.10", "dex", B, "HIWC", 58, "95 % interval is still < -0.10 for H AND for F."),
    ("hiw1.h.c.hi", "-0.303", "dex", C, "HIWR", 24, "| most favourable corner | -0.419 [-0.530, -0.303] | -0.213 [-0.492, **-0.038**] |"),
    ("hiw1.f.c.hi", "-0.038", "dex", C, "HIWR", 24, "| most favourable corner | -0.419 [-0.530, -0.303] | -0.213 [-0.492, **-0.038**] |"),
    ("hiw1.word", "NO VERDICT", "word", B, "HIWR", 32, "**Word (both footings): NO VERDICT**"),
    ("line.cdt1.diag", "0.3", "dex", B, "CDTC", 74, "If they differ by > 0.3 dex at matched (M_b, R/r_M),"),
    ("cdt1.c.hud", "-0.64", "dex", C, "CDTR", 15, "the HUDs sit at -0.64"),
    ("cdt1.a.hud", "-0.68", "dex", A, "CDTR", 16, "(canonical) / -0.68 (alt), their matched SPARC rows at +0.005 / -0.03,"),
    ("cdt1.c.ctl", "+0.005", "dex", C, "CDTR", 16, "(canonical) / -0.68 (alt), their matched SPARC rows at +0.005 / -0.03,"),
    ("cdt1.a.ctl", "-0.03", "dex", A, "CDTR", 16, "(canonical) / -0.68 (alt), their matched SPARC rows at +0.005 / -0.03,"),
    ("cdt1.diff", "-0.64", "dex", C, "CDTR", 16, "a difference of -0.64 dex."),
    # ---- G11b
    ("word.g11b", "NOT DECIDED", "word", B, "TAB", 60, "| G11b | KiDS stacks with rule 6 (scorecard rows 12, 13) | both | NOT DECIDED |"),
    ("line.tab.map", "NO POWER -> NOT DECIDED", "rule", B, "TAB", 29, "UNTESTED ASSUMPTION, NO POWER -> NOT DECIDED; FAILS -> FAILS."),
    ("f6.r12", "NO POWER", "word", B, "F6", 205, "| 12, KiDS by type | NOT GRADED FOR THIS FORM | NO POWER |"),
    ("f6.r13", "NO POWER", "word", B, "F6", 206, "| 13, KiDS host-free lenses | NOT GRADED FOR THIS FORM | NO POWER |"),
    ("line.ko2.ka", "NO VERDICT", "rule", B, "KO2C", 162, "## Known answers (all must pass, else NO VERDICT)"),
    ("line.ko2.ka3b", "3", "jackknife sigma", B, "KO2C", 179, "every recovered amplitude within 3 jackknife sigma of the planted one."),
    ("ko2.pull", "3.11", "jackknife sigma", B, "KO2R", 55, "**KA-3b FAILS**: largest pull 3.11 in all four plants."),
    ("line.rgk1.nv", "NO VERDICT", "rule", B, "RGKC", 47, "**NO VERDICT** if a known answer"),
    ("line.rgk1.kan", "1e-3", "tolerance", B, "RGKC", 100, "ONE1 chain, |table - direct| <= 1e-3 |direct| + 1e-4 max|direct| (KA7's scale);"),
    ("rgk1.kan.out", "62", "of 300", C, "RGKR", 93, "Frozen tables 240 x 321: 62 of 300 outside, largest 6.0e-3 of max."),
    ("sc.r13.alt", "not completed on alt", "word", A, "SC", 168, "on canonical and not completed on alt,"),
    ("line.a4.d", "2", "s_tot", B, "A4", 20, "RGK1's rule: |d| <= 2 reads LAYOUT CONSISTENT, else LAYOUT MISSES"),
    ("rgk1.c.early.d", "+4.92", "s_tot", C, "RGKR", 39, "| canonical | early | primary | 0.487 +- 0.071 | 0.034, +6.40 | 0.139, +4.92 |"),
    ("rgk1.a.early.d", "+4.92", "s_tot", A, "RGKR", 43, "| alt | early | primary | 0.487 +- 0.071 | -0.001, +6.89 | 0.139, +4.92 |"),
    # ---- G13b
    ("word.g13b", "NOT DECIDED", "word", B, "TAB", 65, "| G13b | X-COP amount and radial shape (rows 14-16) | both | NOT DECIDED |"),
    ("line.rb1.g1", "1", "f_ret", B, "RB1C", 36, "a class **FAILS** if the lower end of its 95 % interval is above 1."),
    ("line.rb1.t2", "0.85", "f_ret", B, "RB1C", 58, "of its 95 % interval is below 0.85."),
    ("rb1.xcop.med", "1.095", "f_ret", B, "RB1R", 30, "**1.095 [0.885, 1.259]**"),
    ("rb1.xcop.lo", "0.885", "f_ret", B, "RB1R", 30, "**1.095 [0.885, 1.259]**"),
    ("rb1.xcop.hi", "1.259", "f_ret", B, "RB1R", 30, "**1.095 [0.885, 1.259]**"),
    ("rb1.samefoot", "identical numbers", "note", B, "RB1R", 18, "Gates 1, 2 and 4 contain no a0, and both footings give identical numbers there (checked)."),
    ("sc.r14", "PASSES TRIVIALLY", "word", B, "SC", 170, "| yes, one-sided | PASSES TRIVIALLY |"),
    ("sc.r15", "DEPENDS ON AN UNTESTED ASSUMPTION", "word", B, "SC", 171, "| fragile | DEPENDS ON AN UNTESTED ASSUMPTION |"),
    ("sc.r16", "PASSES TRIVIALLY", "word", B, "SC", 172, "| yes | PASSES TRIVIALLY |"),
    # ---- G13c
    ("word.g13c", "NOT DECIDED", "word", B, "TAB", 66, "| G13c | the Bullet (row 19) | both | NOT DECIDED |"),
    ("line.rb1.bullet", "DB1's ZL", "line", B, "RB1C", 96, "CONSISTENT iff DB1's row label is PASS (class not FAIL and |Z_M300| <= DB1's ZL for both clusters),"),
    ("line.rb1.tag", "STRIPPING-DEPENDENT", "rule", B, "RB1C", 97, "Tag [STRIPPING-DEPENDENT] if S0, S1/2 and S1 disagree."),
    ("line.rb1.zl", "2.0", "Z", B, "RB1PY", 257, "DB1_SIG = 0.15; ZL = 2.0"),
    ("rb1.s1.main", "-0.45", "Z", B, "RB1R", 72, "**-0.45 / +0.37**"),
    ("rb1.s1.sub", "+0.37", "Z", B, "RB1R", 72, "**-0.45 / +0.37**"),
    ("rb1.s1.class", "PASS", "word", B, "RB1R", 72, "**PASS** (class PASS)"),
    ("rb1.s12.main", "+0.02", "Z", B, "RB1R", 73, "+0.02 / -1.11"),
    ("rb1.s12.sub", "-1.11", "Z", B, "RB1R", 73, "+0.02 / -1.11"),
    ("rb1.s0.main", "+0.49", "Z", B, "RB1R", 74, "+0.49 / -2.58"),
    ("rb1.s0.sub", "-2.58", "Z", B, "RB1R", 74, "+0.49 / -2.58"),
    ("rb1.s0.class", "FAIL (TENSION)", "word", B, "RB1R", 74, "| 14 / 22 | FAIL (TENSION) |"),
    ("sc.r19", "DEPENDS ON AN UNTESTED ASSUMPTION", "word", B, "SC", 175, "| fragile | DEPENDS ON AN UNTESTED ASSUMPTION | no |"),
    # ---- G13d
    ("word.g13d", "NOT DECIDED", "word", B, "TAB", 67, "| G13d | groups (rows 17, 18) | both | NOT DECIDED |"),
    ("line.go2.rta", "5.55", "rho_m", B, "GO2C", 64, "NOT REACHED if delta(16) >= 5.55."),
    ("line.go2.jk", "27", "of 30", B, "GO2C", 74, "or r_ta NOT REACHED; or reached in fewer than 27 of 30 jackknife"),
    ("line.go2.sig", "0.20", "sigma f_ret", B, "GO2C", 75, "realisations; or sigma(f_ret(<r_ta)) > 0.20."),
    ("go2.delta16", "5.88", "rho_m", B, "GO2R", 14, "**5.88 ± 4.59 rho_m at 16 R500**"),
    ("go2.jk", "12", "of 30", B, "GO2R", 15, "r_ta is reached in only 12 of 30 jackknife realisations."),
    ("go2.sig.lo", "0.9", "sigma f_ret", B, "GO2R", 18, "sigma(f_ret(<r_ta)) is 0.9-1.8**, against the frozen gate of 0.20."),
    ("go2.samefoot", "identical numbers", "note", B, "GO2R", 5, "holds no a0 and both footings give identical numbers."),
    ("sc.r17", "NO POWER", "word", B, "SC", 173, "| no | NO POWER | yes (JNT2R) |"),
    ("sc.r18", "NO POWER", "word", B, "SC", 174, "| no | NO POWER | no |"),
    # ---- R25
    ("word.r25", "FAILS", "word", B, "TAB", 83, "| both | FAILS | fails with the exact junction |"),
    ("f6.r25", "FAILS", "word", B, "F6", 202, "| 25, weak-lensing amplitude | NO POWER | FAILS |"),
    ("line.wlj1.p4", "0.0027", "p", B, "WLJ1C", 78, "p < 0.0027 EXCLUDED AT 3 SIGMA\"."),
    ("line.wlj1.kl1", "2", "widths", B, "WLJ1C", 83, "GAP STAYS if g > 2,"),
    ("line.wlj1.row", "ROW FAILS WITH THE SPLIT", "rule", B, "WLJ1C", 127, "ROW FAILS WITH THE SPLIT if any gate of the row fails;"),
    ("line.wlj2.summary", "all five", "rule", B, "WLJ2C", 142, "the common word of Ec3, Ec2, E0.5, E0.75, E1 if all five share it;"),
    ("wlj2.header", "KL1 g Legacy / DES", "header", B, "WLJ2R", 72, "| P4 chi^2 (p) | KL1 g Legacy / DES |"),
    ("wlj2.word", "ROW FAILS WITH THE EXACT JUNCTION", "word", B, "WLJ2R", 20,
     "(WLJ1's gate rule) | ROW FAILS WITH THE EXACT JUNCTION | ROW FAILS WITH THE EXACT JUNCTION |"),
    ("wlj2.twl", "FAILS for every E case", "word", B, "WLJ2R", 28, "on both footings, so KL1 now reads FAILS for every E case."),
    ("r25.c.Ec3.p", "0.00215", "p", C, "WLJ2R", 77, "| Ec3 can | 5.20e-5 | 2.127 | 1.738 | 159.25 (0.00215) | 1.856 / 2.203 |"),
    ("r25.c.Ec3.g", "2.203", "widths", C, "WLJ2R", 77, "| Ec3 can | 5.20e-5 | 2.127 | 1.738 | 159.25 (0.00215) | 1.856 / 2.203 |"),
    ("r25.c.Ec2.p", "0.00243", "p", C, "WLJ2R", 78, "| Ec2 can | 3.72e-5 | 1.476 | 1.191 | 158.33 (0.00243) | 1.762 / 2.193 |"),
    ("r25.c.Ec2.g", "2.193", "widths", C, "WLJ2R", 78, "| Ec2 can | 3.72e-5 | 1.476 | 1.191 | 158.33 (0.00243) | 1.762 / 2.193 |"),
    ("r25.c.E05.p", "0.00242", "p", C, "WLJ2R", 79, "| E0.5 can | 3.82e-5 | 1.495 | 1.223 | 158.36 (0.00242) | 1.764 / 2.200 |"),
    ("r25.c.E05.g", "2.200", "widths", C, "WLJ2R", 79, "| E0.5 can | 3.82e-5 | 1.495 | 1.223 | 158.36 (0.00242) | 1.764 / 2.200 |"),
    ("r25.c.E075.p", "0.00267", "p", C, "WLJ2R", 80, "| E0.75 can | 2.34e-5 | 0.933 | 0.750 | 157.56 (0.00267) | 1.678 / 2.182 |"),
    ("r25.c.E075.g", "2.182", "widths", C, "WLJ2R", 80, "| E0.75 can | 2.34e-5 | 0.933 | 0.750 | 157.56 (0.00267) | 1.678 / 2.182 |"),
    ("r25.c.E1.p", "0.00304", "p", C, "WLJ2R", 81, "| E1 can | 2.13e-6 | 0.189 | 0.144 | 156.48 (0.00304) | 1.527 / 2.224 |"),
    ("r25.c.E1.g", "2.224", "widths", C, "WLJ2R", 81, "| E1 can | 2.13e-6 | 0.189 | 0.144 | 156.48 (0.00304) | 1.527 / 2.224 |"),
    ("r25.a.Ec3.p", "0.00129", "p", A, "WLJ2R", 86, "| Ec3 alt | 1.12e-4 | 4.854 | 3.456 | 162.91 (0.00129) | 2.233 / 2.210 |"),
    ("r25.a.Ec3.g", "2.210", "widths", A, "WLJ2R", 86, "| Ec3 alt | 1.12e-4 | 4.854 | 3.456 | 162.91 (0.00129) | 2.233 / 2.210 |"),
    ("r25.a.Ec2.p", "0.00190", "p", A, "WLJ2R", 87, "| Ec2 alt | 7.00e-5 | 2.807 | 1.973 | 160.15 (0.00190) | 1.975 / 2.202 |"),
    ("r25.a.Ec2.g", "2.202", "widths", A, "WLJ2R", 87, "| Ec2 alt | 7.00e-5 | 2.807 | 1.973 | 160.15 (0.00190) | 1.975 / 2.202 |"),
    ("r25.a.E05.p", "0.00167", "p", A, "WLJ2R", 88, "| E0.5 alt | 8.59e-5 | 3.513 | 2.521 | 161.11 (0.00167) | 2.068 / 2.195 |"),
    ("r25.a.E05.g", "2.195", "widths", A, "WLJ2R", 88, "| E0.5 alt | 8.59e-5 | 3.513 | 2.521 | 161.11 (0.00167) | 2.068 / 2.195 |"),
    ("r25.a.E075.p", "0.00228", "p", A, "WLJ2R", 89, "| E0.75 alt | 4.49e-5 | 1.813 | 1.273 | 158.78 (0.00228) | 1.835 / 2.178 |"),
    ("r25.a.E075.g", "2.178", "widths", A, "WLJ2R", 89, "| E0.75 alt | 4.49e-5 | 1.813 | 1.273 | 158.78 (0.00228) | 1.835 / 2.178 |"),
    ("r25.a.E1.p", "0.00289", "p", A, "WLJ2R", 90, "| E1 alt | 6.39e-6 | 0.492 | 0.331 | 156.92 (0.00289) | 1.633 / 2.197 |"),
    ("r25.a.E1.g", "2.197", "widths", A, "WLJ2R", 90, "| E1 alt | 6.39e-6 | 0.492 | 0.331 | 156.92 (0.00289) | 1.633 / 2.197 |"),
    # ---- R21 (alt)
    ("word.r21.a", "FAILS", "word", A, "TAB", 85, "| alt | FAILS | 6.37 on the older gate |"),
    ("line.frz1", "4", "Delta chi^2", B, "FRZ1C", 60, "**FOREST ROW HOLDS:** Delta chi^2 <= 4 in reading L. **FOREST ROW FAILS:** > 4."),
    ("xj1.ec3.a", "6.37", "Delta chi^2", A, "XJ1R", 79, "| Ec3 | 2.87 PASS | 6.37 FAIL |"),
    ("f6.r21", "6.37", "Delta chi^2", A, "F6", 72, "At matter level, the older gate: \"| Ec3 | 2.87 PASS | 6.37 FAIL |\""),
    # ---- R36
    ("word.r36", "FAILS", "word", B, "TAB", 86, "| R36 | DF2, DF4, NGC 147, IC 1613 (row 36) | both | FAILS |"),
    ("line.rb2.low", "0", "dex", B, "RB2C", 86, "DF2 / DF4: E_iso + 2 e < 0, e by U1's rule."),
    ("line.rb2.reach", "0", "dex", B, "RB2C", 89, "**TIDES CAN REACH** if at the strong edge B's residual + 2 (its uncertainty) >= 0;"),
    ("line.rb2.notreach", "TIDES CANNOT REACH", "rule", B, "RB2C", 90, "**TIDES CANNOT REACH** otherwise."),
    ("line.rb2.strong", "smallest distance", "rule", B, "RB2C", 29, "**Strong-tide edge (reported):** k = 3 at the smallest distance the record allows:"),
    ("line.rb2.fails", "TIDES CANNOT REACH on both footings", "rule", B, "RB2C", 101, "TIDES CANNOT REACH on both footings."),
    ("rb2.c.df2.E", "-0.743", "dex", C, "RB2O", 25, "DF2: E_iso -0.743 dex"),
    ("rb2.c.df2.EB", "-0.743", "dex", C, "RB2O", 25, "E_B -0.743 (sigma_pred 19.99; r_J/r12 3.48, d_proj 79.3 kpc)"),
    ("rb2.c.df2.e", "0.235", "dex", C, "RB2O", 25, "e 0.235 dex; LOW True; TIDES CANNOT REACH;"),
    ("rb2.c.df4.E", "-0.943", "dex", C, "RB2O", 26, "DF4: E_iso -0.943 dex"),
    ("rb2.c.df4.EB", "-0.943", "dex", C, "RB2O", 26, "E_B -0.943 (sigma_pred 18.65; r_J/r12 8.67, d_proj 165.3 kpc)"),
    ("rb2.c.df4.e", "0.345", "dex", C, "RB2O", 26, "e 0.345 dex; LOW True; TIDES CANNOT REACH;"),
    ("rb2.a.df2.E", "-0.781", "dex", A, "RB2O", 44, "DF2: E_iso -0.781 dex"),
    ("rb2.a.df2.EB", "-0.781", "dex", A, "RB2O", 44, "E_B -0.781 (sigma_pred 20.89; r_J/r12 3.49, d_proj 79.3 kpc)"),
    ("rb2.a.df2.e", "0.235", "dex", A, "RB2O", 44, "e 0.235 dex; LOW True; TIDES CANNOT REACH;"),
    ("rb2.a.df4.E", "-0.981", "dex", A, "RB2O", 45, "DF4: E_iso -0.981 dex"),
    ("rb2.a.df4.EB", "-0.981", "dex", A, "RB2O", 45, "E_B -0.981 (sigma_pred 19.49; r_J/r12 8.68, d_proj 165.3 kpc)"),
    ("rb2.a.df4.e", "0.345", "dex", A, "RB2O", 45, "e 0.345 dex; LOW True; TIDES CANNOT REACH;"),
    # ---- RKZ
    ("word.rkz", "FAILS", "word", B, "TAB", 87, "| both | FAILS | K_z(1.1 kpc) 92-97 against 66.4 +- 2.2 |"),
    ("v3sf.kz", "FAIL", "word", B, "V3SF", 49, "FAIL (generic to the μ-law family)"),
    ("f6.mw.law", "the Milky Way's rows to 82 kpc", "note", B, "F6", 67, "the Milky Way's rows to 82 kpc, the"),
    ("line.p4.kz", "χ²₀.₉₉(43)", "line", B, "P4C", 119, "χ²(K_z, 43 MAPs, σ ⊕ 5 %) ≤ χ²₀.₉₉(43) on B1, F0, each footing."),
    ("line.p4.q", "67.5", "chi2", B, "P4R", 82, "the line χ²₀.₉₉(43) = 67.5."),
    ("p4.c.chi2", "178.4", "chi2", C, "P4R", 81, "χ² over the 43 MAPs is 178.4 / 250.7, against"),
    ("p4.a.chi2", "250.7", "chi2", A, "P4R", 81, "χ² over the 43 MAPs is 178.4 / 250.7, against"),
    ("p4.c.kz", "92.3", "Msun/pc^2", C, "P4R", 81, "F0 gives K_z,1.1(R₀) = 92.3 / 96.9 M☉/pc² against 66.4 ± 2.2."),
    ("p4.a.kz", "96.9", "Msun/pc^2", A, "P4R", 81, "F0 gives K_z,1.1(R₀) = 92.3 / 96.9 M☉/pc² against 66.4 ± 2.2."),
    ("p4.kz.data", "66.4", "Msun/pc^2", B, "P4R", 81, "F0 gives K_z,1.1(R₀) = 92.3 / 96.9 M☉/pc² against 66.4 ± 2.2."),
]


def show(path):
    return subprocess.check_output(["git", "show", "%s:%s" % (PIN, path)], cwd=ROOT)


def main():
    cache, shas, out, bad = {}, {}, [], []
    for key, path in P.items():
        raw = show(path)
        cache[key] = raw.decode("utf-8").split("\n")
        shas[key] = hashlib.sha256(raw).hexdigest()
    seen = set()
    for (fid, val, unit, foot, key, ln, exc) in F:
        if fid in seen:
            bad.append("%s: duplicate id" % fid)
        seen.add(fid)
        line = cache[key][ln - 1]
        okx = exc in line
        oknum = val in exc.replace("−", "-")
        okw = len(exc.split()) <= 20
        if not (okx and oknum and okw):
            bad.append("%s: excerpt in line %s, value in excerpt %s, <=20 words %s | line: %s" % (fid, okx, oknum, okw, line[:200]))
        out.append({"id": fid, "value": val, "unit": unit, "footing": foot, "path": P[key], "line": ln,
                    "excerpt": exc, "sha256_at_pin": shas[key]})
    json.dump({"pin": PIN, "files": {P[k]: shas[k] for k in P}, "facts": out}, open(os.path.join(HERE, "gtl4_facts.json"), "w"), indent=1, ensure_ascii=False)
    print("GTL4 facts: %d, failures %d (pin %s)" % (len(out), len(bad), PIN[:10]))
    for b in bad:
        print("  BAD", b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
