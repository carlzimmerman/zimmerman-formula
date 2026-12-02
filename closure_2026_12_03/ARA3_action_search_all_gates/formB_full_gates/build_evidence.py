#!/usr/bin/env python3
"""Build evidence.json for formB_full_gates: form B against ARA3's frozen gate list G0-G15.

Every cell is (gate, sub-row, footing, word, role, path, line, excerpt). The excerpt is a verbatim substring of the
cited line of a git-tracked file at the pinned commit (read with `git show <commit>:<path>`), at most 20 words.
Run from anywhere inside the repository:  python3 build_evidence.py [commit]   (default: HEAD at run time).
check_evidence.py verifies every cell and that TABLE.md's word column equals the words below.

Words allowed: PASSES / FAILS / NOT DECIDED / NOT EVALUATED. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 stays ADOPTED. Adopts nothing.
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()

WORDS = ["PASSES", "FAILS", "NOT DECIDED", "NOT EVALUATED"]

# ---- paths (short names) ----------------------------------------------------------------------------------------
P = dict(
    CRIT="closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md",
    FAM="closure_2026_12_03/ARA3_action_search_all_gates/FAMILIES.md",
    CAL="closure_2026_12_03/ARA3_action_search_all_gates/ara3_calibrate.out",
    G6R="closure_2026_12_03/ARA3_action_search_all_gates/gateG6_outer_globulars/RESULT.md",
    INV="closure_2026_12_03/ARA1_arm_a_relativistic_inventory/INVENTORY.md",
    A2C="closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md",
    A2T="closure_2026_12_03/ARA2_bare_law_relativistic_action/constraint_table.json",
    OD9="closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md",
    F6="closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md",
    SC="closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md",
    BCS="closure_2026_11_15/BCS1_bounded_closure_statement/BOUNDED_CLOSURE_STATEMENT.md",
    FT="closure_2026_11_07/FINAL_THEORY_2026_11_07.md",
    CF="closure_2026_11_06/CLOSURE_FINAL.md",
    FN1="finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md",
    V3S="covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md",
    V3D="covariant_push_2026_10_22/THEORY_V3_DRAFT.md",
    V3F="covariant_push_2026_10_22/V3_FULL_PICTURE.md",
    C5="covariant_push_2026_10_22/C5_health/README.md",
    C6="covariant_push_2026_10_22/C6_literal_cassini/README.md",
    C8="covariant_push_2026_10_22/C8_instantaneous/README.md",
    AX1="rebuild_2026_10_22/AX1_action_for_law/README.md",
    AXV="rebuild_2026_10_22/AX1_action_for_law/v3s/README.md",
    V3W="rebuild_2026_10_22/V3W_v3s_weak_spots/README.md",
    V3X="rebuild_2026_10_22/V3X_v3s_close_undecided/README.md",
    D10="doors_push_2026_10_22/D10_native_Lstar/README.md",
    CQ2="cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md",
    SV2="closure_2026_11_06/SV2_causality/README.md",
    JCL="closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md",
    STD="STANDING.md",
    CDT="closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/RESULT.md",
    RGK="closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/RESULT.md",
    OM="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out",
    OMP="dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py",
    MW="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md",
    A5="closure_2026_12_03/ARA5_dr4_shape_test/RESULT.md",
    A6="closure_2026_12_03/ARA6_form_b_screen_moved/RESULT.md",
    NZ="closure_2026_12_03/DR4NZ1_noise_inflation/RESULT.md",
    HC="closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/RESULT.md",
    BT="closure_2026_12_03/DR4BT1_boost_or_contamination/RESULT.md",
    ODO="prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02o_KEEP_SWINGING_BOOST_QUESTION.md",
)

# ---- gate and sub-row words (the table's word column) ------------------------------------------------------------
# (id, gate, name, word_canonical, word_alt)
ROWS = [
    ("G0", "G0", "one covariant, local action (form B whole)", "FAILS", "FAILS"),
    ("G0a", "G0", "the law's action v3s + Pi^6 blend (rules 1-4)", "PASSES", "PASSES"),
    ("G0b", "G0", "rules 5 (hot branch) and 6 (the joint)", "FAILS", "FAILS"),
    ("G1", "G1", "S3 Solar-System quadrupole Q2", "PASSES", "PASSES"),
    ("G2", "G2", "b' wide binaries inside Arm A's registered band", "FAILS", "FAILS"),
    ("G3", "G3", "PPN gamma, beta (S1); planetary anomaly (S2)", "PASSES", "PASSES"),
    ("G4", "G4", "tensor speed c_T", "PASSES", "PASSES"),
    ("G5", "G5", "lensing structure (L1)", "PASSES", "PASSES"),
    ("G6", "G6", "outer globular clusters", "PASSES", "PASSES"),
    ("G7", "G7", "no dark-matter particle", "PASSES", "PASSES"),
    ("G8", "G8", "health H1, H2, H3", "FAILS", "FAILS"),
    ("G8a", "G8", "H1 no ghost", "PASSES", "PASSES"),
    ("G8b", "G8", "H2 no gradient instability", "NOT DECIDED", "NOT DECIDED"),
    ("G8c", "G8", "H3 causality (instantaneous modes)", "FAILS", "FAILS"),
    ("G9", "G9", "preferred-frame PPN alpha1, alpha2 (S4)", "PASSES", "PASSES"),
    ("G10", "G10", "rotation curves and the RAR (R)", "FAILS", "FAILS"),
    ("G10a", "G10", "SPARC grader", "PASSES", "PASSES"),
    ("G10b", "G10", "FG1 Upsilon-tilt row, exact field", "FAILS", "PASSES"),
    ("G10c", "G10", "low-surface-brightness discs (AGC 114905, Malin 1; HUDs)", "FAILS", "FAILS"),
    ("G10d", "G10", "X-ray ellipticals at 2-8 Re", "FAILS", "FAILS"),
    ("G11", "G11", "galaxy-galaxy lensing data (L2)", "FAILS", "FAILS"),
    ("G11a", "G11", "KiDS outer lensing, frozen grader for form B (before rule 6)", "FAILS", "FAILS"),
    ("G11b", "G11", "KiDS stacks re-graded with rule 6 (rows 12, 13)", "NOT DECIDED", "NOT DECIDED"),
    ("G11c", "G11", "KiDS isolated lensing = dynamics", "PASSES", "PASSES"),
    ("G12", "G12", "Gaia DR4 Milky Way curve (MWB1, LFL1)", "PASSES", "PASSES"),
    ("G13", "G13", "clusters (C)", "FAILS", "FAILS"),
    ("G13a", "G13", "outer cluster shear (row 20)", "FAILS", "FAILS"),
    ("G13b", "G13", "X-COP amount and shape (rows 14-16)", "NOT DECIDED", "NOT DECIDED"),
    ("G13c", "G13", "the Bullet (row 19)", "NOT DECIDED", "NOT DECIDED"),
    ("G13d", "G13", "groups (rows 17, 18)", "NOT DECIDED", "NOT DECIDED"),
    ("G14", "G14", "CMB era (B)", "PASSES", "PASSES"),
    ("G15", "G15", "registered Gaia DR4 wide-binary label (W)", "NOT DECIDED", "NOT DECIDED"),
    ("R25", "OUT", "row 25 weak-lensing amplitude (outside G0-G15)", "FAILS", "FAILS"),
    ("R21", "OUT", "row 21 forest at matter level, older gate (outside G0-G15)", "PASSES", "FAILS"),
    ("R36", "OUT", "row 36 DF2, DF4, NGC 147, IC 1613 (outside G0-G15)", "FAILS", "FAILS"),
    ("RKZ", "OUT", "Milky Way disc K_z (outside G0-G15; v3s row of 2026-10-24)", "FAILS", "FAILS"),
]

# ---- cells: (row id, footing, role, path key, line, excerpt) -------------------------------------------------------
# role: definition (the gate's own rule), word (the line that carries the word), number (the deciding number),
# caveat, settled (the record's statement that a fail is not fixable inside form B's family), posthoc (information).
C = [
    # G0
    ("G0", "both", "definition", "CRIT", 38, "the action is written and its static weak-field limit is derived, not assumed"),
    ("G0a", "both", "word", "FT", 15, "(v3s with the Pi^6 stiffness blend, adopted 2026-11-07)"),
    ("G0a", "both", "number", "FT", 27, "Its covariant field equations are derived and certified: sympy residuals <= 7e-40"),
    ("G0a", "both", "number", "V3W", 30, "is reduced exactly to 1D, and sympy derives the three exact"),
    ("G0b", "both", "word", "F6", 50, "Rules, not solutions: the hot branch (rule 5) and the joint (rule 6)."),
    ("G0b", "both", "number", "F6", 55, "The adopted layout is drawn, not delivered."),
    ("G0b", "both", "number", "F6", 55, "delivers 1 to 7 % of it (S-seed), and 2 to 12 %"),
    ("G0b", "both", "word", "STD", 103, "Form B is not a complete relativistic theory."),
    ("G0b", "both", "settled", "JCL", 14, "The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family."),
    ("G0b", "both", "settled", "JCL", 111, "Rule 6 stays NOT DERIVED, and by this statement it is not derivable inside this family, in the member sense."),
    ("G0b", "both", "settled", "STD", 92, "shows that, within Newtonian order and spherical symmetry, the law cannot be the"),
    ("G0b", "both", "caveat", "JCL", 95, "Member sense.** A term nobody has written is outside it."),
    # G1
    ("G1", "both", "definition", "CRIT", 39, "<= 5.2e-27 s^-2 (Park 2026, two sigma) on both footings at g_ext = 1.778e-10 m/s^2"),
    ("G1", "both", "definition", "CRIT", 39, "with an independent second calculation"),
    ("G1", "both", "number", "AXV", 10, "P: all 24 cells, max Q2 1.9e-34 s⁻², margin ≥ 4.8e7 (Hees), ≥ 2.8e7 (Park)"),
    ("G1", "both", "number", "C6", 40, "| 24 pc | 1.04–1.86e-34 | 0.93–1.58e-34 | 2.1e-8 | 3.6e-8 |"),
    ("G1", "canonical", "number", "V3X", 60, "| 1.60865e-34 (−0.70 %) | 1.60875e-34 |"),
    ("G1", "alt", "number", "V3X", 61, "| 1.36859e-34 (−0.74 %) | 1.36898e-34 |"),
    ("G1", "both", "caveat", "C6", 5, "One validation check, C2, is a frozen FAIL. It fails on float rounding,"),
    ("G1", "both", "number", "CF", 65, "Cassini [1.6e-7, 0.063]"),
    ("G1", "both", "word", "CAL", 8, "quoted: form B / v3s passes G1"),
    # G2
    ("G2", "both", "definition", "CRIT", 40, "inside Arm A's registered band (1.1614-1.1814 canonical, 1.1917-1.2267 alt)"),
    ("G2", "both", "word", "CQ2", 7, "The prediction: v3s wide binaries are screened and Newtonian"),
    ("G2", "both", "number", "C6", 47, "γ_v − 1 = 8.1e-6 (24 pc), 1.87e-6 (50 pc) and 5.8e-7 (90 pc)."),
    ("G2", "both", "word", "CAL", 9, "quoted: form B / v3s Newtonian at G2"),
    ("G2", "both", "settled", "A6", 3, "NO, on both footings, for both registered screens."),
    ("G2", "both", "settled", "A6", 4, "DR4 wants Lstar of about 0.09 pc (canonical 0.089, Delta chi2 <= 4 band"),
    ("G2", "both", "settled", "A6", 7, "about a factor 110 in Lstar (Mars anomaly 1.3e4 times its bound at Lstar-hat)."),
    ("G2", "both", "settled", "A6", 8, "miss by a factor 244 / 252 (33 / 49 on the loosest prior)."),
    ("G2", "canonical", "settled", "CAL", 4, "simple mu (form B law, unscreened)"),
    ("G2", "canonical", "settled", "CAL", 4, "|Q2| 3.114e-26    5.99x Park  -> FAILS"),
    ("G2", "alt", "settled", "CAL", 5, "|Q2| 3.480e-26    6.69x Park  -> FAILS"),
    ("G2", "both", "settled", "AX1", 1, "NO UNSCREENED ACTION GIVES THE LAW AND PASSES THE SOLAR SYSTEM."),
    ("G2", "both", "settled", "FAM", 62, "Family S at a post hoc shorter length: DEAD at G3 (planets) and G6 (outer globular"),
    ("G2", "both", "settled", "FAM", 56, "Family A (isotropic external-field response): DEAD at G2"),
    ("G2", "both", "settled", "FAM", 92, "Family N (khronon non-stationary response): DEAD at G2, Newtonian."),
    ("G2", "both", "settled", "FAM", 130, "Family E (second field screened around each mass): DEAD at G1 or G0, every member."),
    ("G2", "both", "settled", "FAM", 120, "**DEAD at G8, health, whatever the frame.**"),
    ("G2", "canonical", "settled", "CAL", 2, "|Q2| 3.189e-26    6.13x Park  -> FAILS"),
    ("G2", "both", "settled", "FAM", 15, "Family B (modified inertia): DEAD at G5, lensing consistent with dynamics"),
    ("G2", "both", "caveat", "FAM", 44, "The size of the excess to be explained is UNCERTAIN downward; no screen is tuned to"),
    ("G2", "both", "caveat", "FAM", 32, "this lane's frozen G2 is Arm A's registered band. A form fitted to the DR4 shape"),
    ("G2", "both", "posthoc", "A5", 28, "| M0 Newton | 0.9937 (0.016) | +3.03 | 27.7 (2.5e-4) | 1.044, 5.1 (0.53) |"),
    ("G2", "both", "posthoc", "NZ", 70, "| mass low (< 1.2535 Msun) | 3708 | +0.0769 +- 0.0138 |"),
    ("G2", "both", "posthoc", "NZ", 71, "| mass high | 3708 | +0.0140 +- 0.0124 |"),
    ("G2", "both", "posthoc", "HC", 35, "| top / bottom | 2472 / 2472 | +0.110 +- 0.018 | +0.010 +- 0.015 |"),
    ("G2", "both", "posthoc", "BT", 17, "**NO WORD (twin T2m failed)**; the rule alone gives `BOTH` | +2.87 | +4.56"),
    ("G2", "both", "posthoc", "HC", 14, "**MIXED.** H1 +2.44 sigma and H2 +4.24 sigma show the excess larger where companions predict it;"),
    ("G2", "both", "caveat", "ODO", 22, "Two data readings are carried side by side, with equal care, until the lead's data lanes report"),
    ("G2", "both", "caveat", "ODO", 26, "Neither is preferred in advance."),
    ("G2", "both", "posthoc", "FAM", 88, "The pooled 1.14-1.16 is not used as the amplitude a law of gravity must produce."),
    # G3
    ("G3", "both", "definition", "A2C", 51, "below 1.4e-15 m/s^2 at Mars and 7.0e-15 m/s^2 at Saturn"),
    ("G3", "canonical", "number", "V3W", 20, "γ − 1 = 0 at O(GM); remainder ≤ 9.8e-14 out to 10 AU"),
    ("G3", "canonical", "number", "V3W", 20, "β = 1; remainder ≤ 1.1e-12 at Mercury (LLR line 1e-4)"),
    ("G3", "alt", "number", "V3W", 20, "Remainder ≤ 1.3e-13; β = 1, remainder ≤ 1.1e-12"),
    ("G3", "both", "number", "C6", 45, "At 24 pc that is Mars 0.173, Saturn 0.035 and"),
    ("G3", "both", "number", "CF", 65, "G1 Mars [0, 0.617]"),
    ("G3", "both", "word", "FT", 37, "| PPN gamma, beta | = 1 to 1e-12 |"),
    # G4
    ("G4", "both", "definition", "CRIT", 42, "c_T = c within the GW170817 window, derived"),
    ("G4", "canonical", "number", "V3W", 23, "c_T = c exactly in the principal part;"),
    ("G4", "canonical", "number", "V3W", 23, "≤ 5.1e-32 at 100 Hz (GW170817 [−3e-15, 7e-16])"),
    ("G4", "alt", "number", "V3W", 23, "**PASS.** ≤ 6.2e-32"),
    ("G4", "both", "number", "CF", 68, "All 10 carries PROVED (c_T for generic F,"),
    ("G4", "both", "caveat", "INV", 113, "looked: no c_T row for form B as such (SCORECARD, PAPER72)"),
    # G5
    ("G5", "both", "definition", "CRIT", 43, "light and matter see one potential, derived"),
    ("G5", "both", "number", "V3W", 33, "So Ψ₁ = Φ₁ and **γ = 1 exactly at O(GM)**"),
    ("G5", "both", "number", "V3W", 22, "v3s predicts M_lens/M_dyn = 1 to ≤ 6.5e-5 (at 310 kpc)."),
    ("G5", "both", "number", "C8", 82, "equation gives no slip. So lensing and dynamics see the same instantaneous potential."),
    ("G5", "both", "number", "CF", 68, "slip <= 5.9e-15"),
    # G6
    ("G6", "both", "definition", "CRIT", 44, "the record's row (`doors_push_2026_10_22/D10_native_Lstar/`) recomputed for the family's law"),
    ("G6", "both", "number", "D10", 9, "L★_95 = 21.68 pc (canonical), 22.85 pc (alt)."),
    ("G6", "both", "word", "FT", 24, "gamma_L = K L*^2 / 2, L* >= 21.7 / 22.9 pc"),
    ("G6", "both", "word", "V3D", 89, "sets the L★ lower bound (Pal 4, Pal 14 dominate; Υ_V-limited)"),
    ("G6", "both", "number", "D10", 18, "**No finite L★ beats Newton**"),
    ("G6", "both", "caveat", "D10", 13, "the band **STRADDLES the 20 pc edge** on both footings."),
    ("G6", "both", "caveat", "G6R", 118, "Literature status (read at arXiv abstract or HTML pages through a summarising fetch; PROVISIONAL)"),
    # G7
    ("G7", "both", "word", "OD9", 11, "never a particle"),
    ("G7", "both", "word", "V3S", 8, "No dark-matter particle."),
    # G8
    ("G8", "both", "definition", "CRIT", 46, "| G8 | health H1, H2, H3 | as ARA2 rows H1-H3 |"),
    ("G8a", "both", "word", "C5", 7, "It has no ghost and no gradient instability on any background tested where the frozen-coefficient (WKB) expansion"),
    ("G8a", "both", "word", "V3W", 24, "**PASS** (linear WKB scope): no ghost, no gradient instability"),
    ("G8a", "both", "word", "V3X", 27, "**W4c (a)** quadratic action | **PASS.**"),
    ("G8b", "both", "definition", "A2C", 60, "elliptic / has positive gradient energy on Minkowski, FRW and the static MOND background"),
    ("G8b", "both", "word", "V3W", 25, "**UNDECIDED.** v3s's β = η = 0 form was never run on this background"),
    ("G8b", "both", "word", "V3X", 28, "**UNDECIDED (no instability found).**"),
    ("G8b", "both", "number", "FN1", 23, "the l = 1-4 spectral ladder misses at 14.6 % against 5 %"),
    ("G8b", "both", "caveat", "STD", 1485, "Well-posed across the switch local in time, curved 2D and spherical 3D tested, non-radial untested"),
    ("G8b", "both", "caveat", "C8", 41, "local well-posedness of the coupled system: GR's hyperbolic tensor sector + these leaf constraints + K(Q) dust"),
    ("G8c", "both", "definition", "A2C", 61, "| H3 | Causality (instantaneous modes) | PASSES or FAILS only if computed;"),
    ("G8c", "both", "word", "FN1", 24, "(C5's cone-causality criterion fails; carried, not graded)."),
    ("G8c", "both", "word", "C5", 19, "Its constraints propagate instantaneously. It passes criterion B"),
    ("G8c", "both", "word", "CF", 66, "Light-cone: FAIL."),
    ("G8c", "both", "number", "CF", 66, "about 1e-67 m/s at 3 light-seconds from 1000 kg at 1 m/s"),
    ("G8c", "both", "caveat", "CF", 66, "tau-ordering: PASS (one global time, no closed signal loops)."),
    ("G8c", "both", "word", "A2T", 90, "strict light-cone causality fails"),
    ("G8c", "both", "settled", "SV2", 16, "Neither alpha a^2 nor beta K_ij K^ij nor lambda K^2, at any healthy value, removes the instantaneous mode"),
    ("G8", "both", "caveat", "FAM", 129, "Form B's simple law meets it, which is what makes v3s healthy at rest"),
    # G9
    ("G9", "both", "definition", "CRIT", 47, "computed for the family's action, within published bounds"),
    ("G9", "both", "word", "AXV", 12, "P: α1 = α2 = 0 at β = 0, γ = 1"),
    ("G9", "both", "word", "V3S", 60, "PASS: α₁ = α₂ = 0 at PPN order for every β; residuals ≤ 3.6e-10"),
    ("G9", "both", "word", "C8", 73, "so A22's α₁ = α₂ = 0 at PPN order stands."),
    ("G9", "both", "number", "C8", 75, "which is 1.7e-7 of |α₂| < 2.4e-7."),
    ("G9", "both", "caveat", "V3F", 316, "α₁ = −4η and α₂ = η(η(1+2β) − β)/(β(2 − η))"),
    ("G9", "both", "caveat", "A2T", 34, r"have $(\\beta+\\lambda)$ in a denominator of $\\alpha_2$ (Bonetti \\& Barausse 2015)."),
    ("G9", "both", "caveat", "FN1", 25, "the Sun is at rest in the khronon frame"),
    ("G9", "both", "number", "CF", 65, "PASS (moving Sun, scoped), FINAL per owner 11-07 (no MS4)."),
    # G10
    ("G10", "both", "definition", "CRIT", 48, "the record's own grader for the family's static law, both footings"),
    ("G10a", "both", "word", "OD9", 25, "pass, rms 0.0563 / 0.0558 against a line of 0.0660"),
    ("G10a", "both", "word", "FT", 40, "PASS both footings, rms 0.054-0.056 dex"),
    ("G10a", "both", "caveat", "F6", 67, "No SPARC galaxy reaches beyond R_3"),
    ("G10a", "both", "word", "SC", 154, "| yes | EQUALS THE LAW |"),
    ("G10b", "canonical", "word", "CF", 25, "FAIL canonical (+0.170 vs 0.15; bootstrap sd 0.127)"),
    ("G10b", "alt", "word", "CF", 25, "PASS alt (+0.090)"),
    ("G10b", "both", "word", "CF", 68, "FAILS FG1 tilt (canonical), X-ray ellipticals, clusters, CMB, AGC 114905, Malin 1, FN6."),
    ("G10c", "both", "word", "FT", 57, "Two large low-surface-brightness discs (AGC 114905, Malin 1) over-predicted | FAIL, not rescued"),
    ("G10c", "both", "word", "CF", 54, "FAIL: NOT RESCUED by EFE, both footings."),
    ("G10c", "both", "word", "CF", 55, "| Malin 1 | FAIL: no mechanism in the action |"),
    ("G10c", "canonical", "number", "CDT", 25, "| AGC 114905 | +0.20 | -0.73 |"),
    ("G10c", "canonical", "number", "CDT", 23, "| HUD (105) | +0.19 | -0.65 |"),
    ("G10c", "both", "settled", "CDT", 1, "can form B's own charge machinery produce the diffuse-system deficit? NO."),
    ("G10c", "both", "settled", "CDT", 16, "a difference of -0.64 dex. No f(M_b, R / r_M)"),
    ("G10c", "both", "settled", "CDT", 17, "serves both."),
    ("G10c", "both", "caveat", "CF", 56, "Non-circular flows and Malin 1 drift NOT EVALUABLE (data not on disk, NEEDS_OWNER)."),
    ("G10d", "both", "word", "CF", 40, "FAIL both footings at the line: D (Kroupa) +0.210 canonical / +0.189 alt"),
    ("G10d", "both", "caveat", "CF", 40, "Line FAIL, not significance"),
    ("G10d", "both", "caveat", "CF", 51, "+0.210/+0.189 -> +0.093/+0.074 (F 0.56/0.61, now inside G7;"),
    # G11
    ("G11", "both", "definition", "CRIT", 49, "| G11 | galaxy-galaxy lensing data (L2) | the record's KiDS grader for the family's law |"),
    ("G11a", "both", "word", "OD9", 32, "fail on B21's pooled points, worst -0.635 dex; not graded on host-free lenses"),
    ("G11a", "both", "number", "JCL", 32, "Short by 0.68-0.77 dex at 0.5-1 Mpc at the central corner"),
    ("G11b", "both", "word", "F6", 205, "| 12, KiDS by type | NOT GRADED FOR THIS FORM | NO POWER |"),
    ("G11b", "both", "word", "F6", 206, "| 13, KiDS host-free lenses | NOT GRADED FOR THIS FORM | NO POWER |"),
    ("G11b", "both", "number", "RGK", 22, "types still sit 4.9 s_tot above it on both footings."),
    ("G11b", "canonical", "number", "RGK", 39, "| canonical | early | primary | 0.487 +- 0.071 | 0.034, +6.40 | 0.139, +4.92 |"),
    ("G11b", "both", "caveat", "F6", 213, "Row 12 is NO POWER because KO2's instrument failed its own known answer;"),
    ("G11c", "canonical", "word", "V3W", 22, "KiDS isolated: A = 1.129 ± 0.206 (+0.6σ)."),
    ("G11c", "alt", "word", "V3W", 22, "**PASS.** A = 1.035 ± 0.187 (+0.2σ)"),
    ("G11c", "both", "caveat", "BCS", 251, "measured, passes, \"Power: weak.\""),
    ("G11", "both", "caveat", "JCL", 105, "The raw KiDS profile fails form B, the law itself and the"),
    ("G11", "both", "caveat", "JCL", 106, "unfitted LCDM comparator [E08]."),
    ("G11", "both", "caveat", "BCS", 165, "With the two mass assumptions at their middle values the early level is 1.24 to 1.43 times the law"),
    # G12
    ("G12", "both", "definition", "CRIT", 50, "PASSES iff no row reads EXCLUDED and LFL1 does not prefer the rival"),
    ("G12", "both", "word", "MW", 23, "| every row NOT DIAGNOSTIC | every row NOT DIAGNOSTIC |"),
    ("G12", "canonical", "number", "MW", 24, "vector LEVEL (chi2 form B 7.72, best predicted halo 7.24, Delta -0.48)"),
    ("G12", "alt", "number", "MW", 24, "vector LEVEL (7.01 vs 7.24, Delta +0.23)"),
    ("G12", "both", "caveat", "MW", 26, "Gaia DR4's self-built curve separates form B from neither rival on"),
    ("G12", "both", "caveat", "MW", 4, "Self-built only; not independent of the theory's author"),
    ("G12", "both", "caveat", "MW", 40, "So the defect moves numbers, not words."),
    ("G12", "both", "caveat", "MW", 62, "FORM B PREFERRED is reachable at 1-2 % errors (DR4LFC1, origin dd7a2499f7)."),
    ("G12", "both", "caveat", "INV", 110, "| MW | NOT DECIDED |"),
    # G13
    ("G13", "both", "definition", "CRIT", 51, "X-COP and Bullet-class rows of the record, for the family's law and content"),
    ("G13a", "both", "word", "SC", 176, "| yes | FAILS |"),
    ("G13a", "both", "number", "OD9", 34, "fail: ZN4 +4.41 with statistics only, about +3.0 to +3.5 with systematics"),
    ("G13a", "both", "word", "BCS", 279, "\"STILL FAILS / STILL FAILS (canonical / alt)\""),
    ("G13a", "both", "word", "F6", 73, "Outer cluster shear (row 20)."),
    ("G13a", "both", "settled", "BCS", 356, "it names nothing."),
    ("G13a", "both", "settled", "BCS", 329, "reads NO CANDIDATE on both footings"),
    ("G13a", "both", "caveat", "V3S", 45, "FAIL (data robust; no μ_K fixes it, S4)"),
    ("G13b", "both", "word", "SC", 170, "| yes, one-sided | PASSES TRIVIALLY |"),
    ("G13b", "both", "word", "SC", 171, "| fragile | DEPENDS ON AN UNTESTED ASSUMPTION |"),
    ("G13b", "both", "word", "SC", 172, "| yes | PASSES TRIVIALLY |"),
    ("G13b", "both", "number", "BCS", 348, "\"1.095 [0.885, 1.259]\" (RB1; the blind RB1R agrees)"),
    ("G13b", "both", "caveat", "BCS", 348, "A mass that does not assume hydrostatic equilibrium, good to better than 10 per"),
    ("G13c", "both", "word", "SC", 175, "| fragile | DEPENDS ON AN UNTESTED ASSUMPTION |"),
    ("G13c", "both", "number", "OD9", 30, "the subcluster's mass inside 300 kpc is 2.6 sigma low"),
    ("G13d", "both", "word", "SC", 173, "| no | NO POWER |"),
    ("G13d", "both", "word", "SC", 174, "| no | NO POWER |"),
    ("G13d", "both", "number", "BCS", 347, "Not reached: both attempts (GO1, GO2) are not evaluable (row 18)."),
    ("G13d", "both", "caveat", "OD9", 31, "fail in every share rule tried"),
    # G14
    ("G14", "both", "definition", "CRIT", 52, "| G14 | CMB era (B) | the record's CMB rows for the family's content |"),
    ("G14", "both", "word", "OD9", 27, "pass: that component is in B"),
    ("G14", "both", "word", "SC", 181, "| yes, not independent | PASSES TRIVIALLY |"),
    ("G14", "both", "caveat", "BCS", 253, "By construction, so not an independent test:** CMB peaks, CMB lensing and the growth rate (row 23)."),
    ("G14", "both", "number", "BCS", 123, "LCDM reads 3732.7550 and form B 3732.7558"),
    ("G14", "both", "caveat", "OD9", 28, "the 1-halo redistribution is NOT EVALUATED"),
    ("G14", "both", "caveat", "V3S", 46, "σ₈/σ₈,dust 0.003–0.005 at galaxy-allowed μ_K"),
    ("G14", "both", "caveat", "V3S", 47, "| **No radiation era** | stiff a⁻⁶ partner; BBN needs μ_K ≥ 1.84e8 h/Mpc |"),
    ("G14", "both", "settled", "JCL", 75, "The dust's Jeans wavenumber is exactly mu_K at any density [N39]."),
    ("G14", "both", "settled", "JCL", 76, "galaxies cannot both hold for one stiffness."),
    # G15
    ("G15", "both", "definition", "CRIT", 53, "the law-first reading's registered words on each footing are those of survival for Arm A"),
    ("G15", "both", "definition", "OMP", 40, "boost side: v3s EXCLUDED (screened / medium-first reading); bare law survives this test"),
    ("G15", "canonical", "word", "OM", 6, "[canonical] LABEL: UNDECIDED"),
    ("G15", "alt", "word", "OM", 13, "[alt] LABEL: UNDECIDED"),
    ("G15", "canonical", "number", "OM", 3, "[canonical] gamma-hat 1.1375  sigma_fit 0.0475"),
    ("G15", "canonical", "number", "OM", 3, "-> sigma_b 0.0629"),
    ("G15", "alt", "number", "OM", 10, "[alt] gamma-hat 1.1575  sigma_fit 0.0487"),
    ("G15", "alt", "number", "OM", 10, "-> sigma_b 0.0572"),
    ("G15", "canonical", "number", "OM", 4, "screened excluded if >= 1.1887; sub-Newton if <= 0.8113; distances (g-1)/sigma +2.19, (anchor-g)/sigma +0.38"),
    ("G15", "alt", "number", "OM", 11, "screened excluded if >= 1.1716; sub-Newton if <= 0.8284; distances (g-1)/sigma +2.75, (anchor-g)/sigma +0.60"),
    ("G15", "alt", "caveat", "OM", 12, "[alt] robustness (A3.2): (a) UNDECIDED, (e) SCREENED_EXCLUDED, (g2) UNDECIDED"),
    ("G15", "both", "number", "OM", 19, "R 1.1033  sigma_R 0.1590 (from N_R = 435 pairs entering R, N1)  -> UNDECIDED"),
    ("G15", "both", "word", "FAM", 54, "Gate G15 for every family therefore reads NOT DECIDED (UNDECIDED)."),
    ("G15", "both", "caveat", "BCS", 346, "\"Screened (medium-first) excluded iff γ̂ − 1.000 ≥ 3σ, and γ̂ is not below the law-first anchor by ≥ 3σ.\""),
    # outside the gate list
    ("R25", "both", "word", "SC", 183, "| no (the gates cannot see the split) | FAILS |"),
    ("R25", "both", "word", "F6", 202, "| 25, weak-lensing amplitude | NO POWER | FAILS |"),
    ("R25", "both", "caveat", "F6", 211, "the reference, a cold component fitted to the CMB, fails one of the two failing gates alone."),
    ("R21", "canonical", "word", "F6", 203, "| 21, forest at matter level (the older gate) | PASSES TRIVIALLY | PASSES / FAILS |"),
    ("R21", "alt", "word", "SC", 178, "| yes | PASSES / FAILS |"),
    ("R21", "both", "number", "F6", 72, "At matter level, the older gate: \"| Ec3 | 2.87 PASS | 6.37 FAIL |\""),
    ("R36", "both", "word", "SC", 196, "| yes | FAILS |"),
    ("R36", "both", "number", "BCS", 282, "0.743 / 0.781 and 0.943 / 0.981 dex below"),
    ("R36", "both", "word", "BCS", 283, "Rule 6 does not touch them: form B's fail stays."),
    ("R36", "both", "caveat", "BCS", 355, "a measured mass for NGC 1052 inside 79 and 165 kpc (PAPER72)."),
    ("RKZ", "both", "word", "V3S", 49, "K_z(1.1 kpc) 92–97 vs 66.4 ± 2.2; outer slope excluded (Z −3.9 to −4.6)"),
    ("RKZ", "both", "word", "V3S", 49, "FAIL (generic to the μ-law family)"),
    ("RKZ", "both", "caveat", "F6", 67, "the Milky Way's rows to 82 kpc, the"),
    ("RKZ", "both", "caveat", "STD", 126, "list of Milky Way rows that are not scored (vertical structure, local density, Oort constants, K_z) is unchanged."),
]


def main():
    commit = sys.argv[1] if len(sys.argv) > 1 else "HEAD"
    full = subprocess.check_output(["git", "rev-parse", commit], cwd=ROOT).decode().strip()
    rows = {r[0]: r for r in ROWS}
    cells = []
    for i, (rid, foot, role, key, line, exc) in enumerate(C, 1):
        r = rows[rid]
        if foot == "alt":
            word = r[4]
        elif foot == "canonical":
            word = r[3]
        else:
            word = r[3] if r[3] == r[4] else r[3] + " / " + r[4]
        cells.append(dict(id="E%03d" % i, row=rid, gate=r[1], footing=foot, word=word, role=role,
                          path=P[key], line=line, excerpt=exc))
    out = dict(
        lane="formB_full_gates",
        question="form B (law + cold dark energy at 5.41 x baryons, counted once; v3s + Pi^6; rule 6 adopted) against "
                 "ARA3 FROZEN_CRITERIA.md section 3, gates G0-G15, with the Gaia DR4 rows of 2026-12-02",
        pinned_commit=full,
        read_with="git show <pinned_commit>:<path> | nl -ba",
        words_allowed=WORDS,
        rows=[dict(row=r[0], gate=r[1], name=r[2], word_canonical=r[3], word_alt=r[4]) for r in ROWS],
        cells=cells,
        notes=["kappa = 1/2 and 5.41 FITTED", "footings never pooled", "rule 6 stays ADOPTED",
               "the registered wide-binary label is UNDECIDED on both footings", "adopts nothing"],
    )
    with open(os.path.join(HERE, "evidence.json"), "w") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
        f.write("\n")
    print("wrote evidence.json: %d rows, %d cells, pinned %s" % (len(ROWS), len(cells), full[:10]))


if __name__ == "__main__":
    main()
