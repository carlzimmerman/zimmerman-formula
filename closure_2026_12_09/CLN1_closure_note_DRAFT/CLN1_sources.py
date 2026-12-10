#!/usr/bin/env python3
"""CLN1 sources: read every number and word of the closure note from git at one origin pin.

  nice -n 17 python3 -I -B closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_sources.py [PIN]

PIN defaults to CLN1_pin.txt. Each fact is read by script from a committed record file at the pin: a JSON path for
JSON files, or one regular-expression group for Markdown files (whitespace collapsed, Markdown bold and backticks
removed). A pattern that does not match exactly as many times as stated stops the script. Metadata (author and
affiliation) come from DLN1's committed Zenodo metadata. Writes CLN1_facts.json. Reads no network.
kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))

CS = "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"
DECC = "closure_2026_12_08/CARLS_DECISION_2026-12-08c_NAME_AND_CLOSURE_FOCUS.md"
LF = "closure_2026_12_08/LFX1_like_for_like_fail_ledger/RESULT.md"
CR = "deepseek_push/DR4_CLOSURE_2026_12_09/CLOSURE_ROUTE.md"
DPS = "closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/RESULT.md"
SURV = "closure_2026_12_08/CARLS_DECISION_2026-12-09_G16_KILL_NEEDS_A_SURVIVOR.md"
KLG = "closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/RESULT.md"
KLC = "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/RESULT.md"
KLCJ = "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1.json"
EHS = "closure_2026_12_08/EHS1_one_edge_halo_scan/RESULT.md"
EHC = "closure_2026_12_08/EHS1_one_edge_halo_scan/CORRECTION_C1.md"
GB = "deepseek_push/AGENTS_2026_12_09/G10C_BIAS/REPORT.md"
W2 = "deepseek_push/AGENTS_2026_12_09_WAVE2/WAVE2_VERDICT_2026_12_09.md"
GD = "deepseek_push/AGENTS_2026_12_09_WAVE3/G10C_DISP/REPORT.md"
TVS = "deepseek_push/DR4_CLOSURE_2026_12_09/TVS1_RESULT.md"
KV = "deepseek_push/AGENTS_2026_12_09/KAPPA_VERDICT_2026_12_09.md"
TSV = "deepseek_push/AGENTS_2026_12_09/THEORY_SWARM_VERDICT_2026_12_09.md"
PRX = "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md"
PRXA = "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md"
ADOPT = "closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md"
FRDP = "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/PREDICTION.md"
FRDS = "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/SEAL.md"
FRZ = "closure_2026_12_08/FRZ1_record_freeze/FREEZE.md"
META = "closure_2026_12_08/DLN1_devine_like_for_like_note_DRAFT/DLN1_zenodo_metadata.json"
# v2 (lanes landed after the v1 pin c990f88f26)
RAW2 = "closure_2026_12_09/RAW2_g2_raw_gaia/RESULT.md"
A2 = "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A2_DRAFT.md"
RAW10 = "closure_2026_12_09/RAW10_g10c_raw_hi/RESULT.md"
RAW11 = "closure_2026_12_09/RAW11_g11a_raw_kids/RESULT.md"
RAW13 = "closure_2026_12_09/RAW13_g13a_raw_cluster_shear/RESULT.md"
BPL = "closure_2026_12_09/BPL1_bandpass_like_for_like/RESULT.md"
SMR = "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/RESULT.md"
SMRS = "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/RESULT_S.md"
ASG = "closure_2026_12_09/ASG1_action_grammar_search/RESULT.md"
ASGE = "closure_2026_12_09/ASG1_action_grammar_search/ERRATUM_2026-12-09.md"
VSG = "closure_2026_12_09/VSG1_vector_sector_grammar/RESULT.md"
TSK = "closure_2026_12_09/TSK1_tidal_scale_kernel/RESULT.md"
VFR = "closure_2026_12_09/VFR1_speed_free_regrade/RESULT.md"
SRF = "closure_2026_12_09/SRF2_speed_free_symbolic_regression/RESULT.md"
HLD = "closure_2026_12_09/HLD1_holdout_survivor_test/RESULT.md"
CAP = "deepseek_push/AGENTS_2026_12_09_WAVE7/FINAL_CAPSTONE_2026_12_09.md"
W8C = "deepseek_push/AGENTS_2026_12_09_WAVE8/CLOSURE_AND_EXPLANATIONS_2026_12_09.md"
W4V = "deepseek_push/AGENTS_2026_12_09_WAVE4/WAVE4_VERDICT_2026_12_09.md"
TVSE = "deepseek_push/DR4_CLOSURE_2026_12_09/TVS1_ERRATUM_2026-12-09.md"
# v3
RAWC = "deepseek_push/AGENTS_2026_12_10/RAW_CUBE/RESULT.md"
D7 = "deepseek_push/AGENTS_2026_12_10/RAW_CUBE/CARLS_DECISION_2026-12-09_D7.md"
R13B = "closure_2026_12_09/RAW13b_g13a_slope_and_emissivity/RESULT.md"
FT = "deepseek_push/AGENTS_2026_12_10/FINAL_THEORY_2026_12_09.md"
HIPR = "closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_record.json"
HIPM = "closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_zenodo_metadata.json"
DA2 = "closure_2026_12_08/CARLS_DECISION_2026-12-09d_PRX1_A2_ADOPTED_RULE_EC.md"
KIDS = "closure_2026_12_09/CLN1_closure_note_DRAFT/KIDS_ACKNOWLEDGEMENTS.md"
DACK = "closure_2026_12_09/CLN1_closure_note_DRAFT/DATA_ACKNOWLEDGEMENTS.md"
M2ER = "deepseek_push/AGENTS_2026_12_10/MUT2/ERRATUM_2026-12-09.md"
M2R = "deepseek_push/AGENTS_2026_12_10/MUT2/REPORT.md"
CSR = "deepseek_push/AGENTS_2026_12_10/CHARGE_SYM/REPORT.md"
LAW2R = "closure_2026_12_09/LAW2_first_principles_search/RESULT.md"

ROWS = ("G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G10c", "G11", "G11a", "G12", "G13", "G13a", "G14",
        "G15", "G16")
WORDS = r"(FAILS / FAILS|PASSES / PASSES|CANNOT BE DECIDED WITH DATA IN HAND|NOT DECIDED)"

# (key, path, regex with one group, expected match count). Values are strings, read as written in the file.
RX = [
    # the law, constants and footings (closure sheet)
    ("a0_can", CS, r"Canonical a0\s+(\d\.\d+e-11)", 1),
    ("a0_alt", CS, r"alt a0 (\d\.\d+e-10) m s\^-2 are never pooled", 1),
    ("kappa", CS, r"kappa = (\d/\d) and \d\.\d+ are FITTED", 1),
    ("share", CS, r"kappa = \d/\d and (\d\.\d+) are FITTED", 1),
    ("Lstar", CS, r"the adopted screen at L\* = (\d+) pc", 1),
    ("tally_pass", CS, r"Tally, by decision, each footing: (\d+) PASSES", 1),
    ("tally_fail", CS, r"Tally, by decision, each footing: \d+ PASSES \([^)]*\) / (\d+) FAILS", 1),
    ("tally_nd", CS, r"/ (\d+) NOT DECIDED \(G15, G16\)\.", 1),
    ("n_rows", CS, r"RESULT: under form B as adopted \(Carl's decision 12-08b core plus the adopted completion\), the (\w+) rows", 1),
    ("law", FRZ, r"the law g\^2 / \(a0 \+ g\) = g_N, i\.e\. (nu\(y\) = 1/2 \+ sqrt\(1/4 \+ 1/y\)), and", 1),
    ("law_g", FRZ, r"the law (g\^2 / \(a0 \+ g\) = g_N), i\.e\. nu\(y\)", 1),
    ("a0_law", FRZ, r"(a0 = kappa c sqrt\(G rho_DE\)) on the two footings", 1),
    ("core_words", FRZ, r"never pooled \(\"(Yes, that's the core)\"\)", 1),
    # deciding numbers per row (closure sheet)
    ("g0b_frac", CS, r"G0b: the clock's own flow gives (\d+-\d+ %) \(", 1),
    ("g0b_seed", CS, r"G0b: the clock's own flow gives \d+-\d+ % \((\d+-\d+ %) seeded\)", 1),
    ("g1_q2", CS, r"max Q2 (\d\.\de-\d+) s\^-2", 1),
    ("g1_line", CS, r"Cassini quadrupole, line (\d\.\de-\d+) s\^-2", 1),
    ("g2_gam", CS, r"\| gamma_v - 1 = (\d\.\de-\d) at 20 kAU", 1),
    ("g3_gam", CS, r"gamma - 1 <= (\d\.\de-\d+ / \d\.\de-\d+);", 1),
    ("g3_mars", CS, r"Mars (\d\.\d+) of its bound", 1),
    ("g4_dv", CS, r"\\\|dv/c\\\| <= (\d\.\de-\d+ / \d\.\de-\d+)", 1),
    ("g5_slip", CS, r"\| slip <= (\d\.\de-\d+) \|", 1),
    ("g6_L", CS, r"L\* >= (\d+\.\d / \d+\.\d) pc", 1),
    ("g9_tilt", CS, r"leaf tilt (\d\.\de-\d) of the bound", 1),
    ("g10a_rms", CS, r"G10a PASSES \(rms (\d\.\d+ / \d\.\d+), line", 1),
    ("g10a_line", CS, r"G10a PASSES \(rms \d\.\d+ / \d\.\d+, line (\d\.\d+)\)", 1),
    ("g10c_agc", CS, r"AGC 114905 (-\d\.\d+ / -\d\.\d+) dex; HUD median", 1),
    ("g10c_hud", CS, r"HUD median (-\d\.\d+ / -\d\.\d+) \|", 1),
    ("hcr1_J", CS, r"leave J (-\d\.\d+) \[", 1),
    ("g11a_short", CS, r"0\.5-1\.1 Mpc short by (\+\d\.\d+ dex \(\+\d\.\d sigma\) / \+\d\.\d+ \(\+\d\.\d sigma\))", 1),
    ("g11c_A", CS, r"G11c PASSES \(A = (\d\.\d+ / \d\.\d+)\)", 1),
    ("g12_chi", CS, r"LFL1 chi2 (\d\.\d+ / \d\.\d+ vs halo \d\.\d+)", 1),
    ("g13a_zn4", CS, r"ZN4 (\+\d\.\d+) statistics only", 1),
    ("g13a_sys", CS, r"statistics only \((\+\d\.\d to \+\d\.\d) with systematics\)", 1),
    ("g13a_rtg", CS, r"RTG13 (\+\d\.\d+ / \+\d\.\d+); line", 1),
    ("g14_like", CS, r"likelihood (\d+\.\d+ vs LCDM \d+\.\d+)", 1),
    ("g15_gam", CS, r"\| gamma-hat (\d\.\d+, \+\d\.\d+ sigma / \d\.\d+, \+\d\.\d+ sigma); label UNDECIDED", 1),
    ("g15_sb", CS, r"sigma_b now (\d\.\d+ / \d\.\d+)\)", 1),
    ("g16_kz", CS, r"\| (\d\.\d / \d\.\d) errors from the local K_z row", 1),
    ("g16_psr", CS, r"(\d\.\d-\d\.\d) sigma from the pulsars", 1),
    ("grp_outer", CS, r"(0\.5-1\.1 Mpc) short by \+0\.142 dex", 1),
    ("kau20", CS, r"\| gamma_v - 1 = 8\.1e-6 at (\d+) kAU", 1),
    ("lfx_hse_b", LF, r"G13a fails with a (\d+ %) hydrostatic bias", 1),
    ("klg_npts", KLG, r"chi\^2 over (\d+) points passes if", 1),
    ("klg_line", KLG, r"a group passes if \|A - 1\| <= (\d sigma);", 1),
    ("prx_k", PRX, r"Arm A anchor \d\.\d+ / \d\.\d+, k = (\d); label", 1),
    # closure definition, Carl's decision 12-08c (recording session's wording) and the route document
    ("closure_def", DECC, r"(A row is closed when it carries a final\s+word with its certificate: PASSES, FAILS, or cannot be decided with the data in hand \(with the data that would\s+decide it named\)\.)", 1),
    ("closure_def_cr", CR, r"Carl's own definition of closure \((decision 2026-12-08c)\)", 1),
    ("carl_close_words", DECC, r"3\. \"(look man\.\. i need closure on all gates)\"", 1),
    ("ceiling", CR, r"the ceiling is (\d+ PASSES / \d+\s+FAILS / \d NOT DECIDED) on the committed words", 1),
    ("ceiling_p4r1", CR, r"\*\*(\d+/\d+/\d+)\*\* is reachable only under `P4R1`'s justified Pal 4 corner", 1),
    # like-for-like ledger (LFX1)
    ("lfx_g0b", LF, r"^\| G0b rules derived \|(?:[^|]*\|){5} ([^|]*) \|$", 1),
    ("lfx_g2", LF, r"^\| G2 wide binaries, Arm A's band \|(?:[^|]*\|){5} ([^|]*) \|$", 1),
    ("lfx_g10c", LF, r"^\| G10c HUDs \(105\), line 0 \|(?:[^|]*\|){5} ([^|]*) \|$", 1),
    ("lfx_g11a", LF, r"^\| G11a KiDS outer lensing \(ISO1 chain\) \|(?:[^|]*\|){5} ([^|]*) \|$", 1),
    ("lfx_g13a", LF, r"^\| G13a outer cluster shear G-OUT-M3, line \\\|Z\\\| <= 2 \|(?:[^|]*\|){5} ([^|]*) \|$", 1),
    ("lfx_g10c_lcdm", LF, r"\| (-\d\.\d+ to -\d\.\d+) \(8 combinations\), FAILS \(LCU1\)", 1),
    ("lfx_g11a_lcdm", LF, r"CENTRAL chi2 (\d+), -\d\.\d+ to -\d\.\d+ dex \(over\)", 1),
    ("lfx_g11a_b", LF, r"\| CENTRAL chi2 (\d+ / \d+), 0\.5-1\.1 Mpc", 1),
    ("lfx_g13a_lcdm", LF, r"\| Z (-\d\.\d+ / -\d\.\d+) \(h 0\.672 / 0\.686\), PASSES", 1),
    ("lfx_g13a_hse", LF, r"\(1 - b\) 0\.8 (-\d\.\d+) FAILS", 1),
    ("lfx_g13a_gas", LF, r"(1\.8-1\.9) times form B's fair-share M200", 1),
    ("lfx_only_dec", LF, r"\*\*FORM B ONLY, by decision \(12-07n, 12-08a\)\*\* \| \*\*(\d)\*\*", 1),
    ("lfx_shared", LF, r"\| SHARED FAIL \| (\d) \(G2, G10c, G11a\)", 1),
    ("prx_g13a_lfl", PRX, r"## 1\. G13a, outer cluster shear \(form B FAILS \+4\.41 / \+4\.07; like for like (CANNOT BE DECIDED, leaning SHARED)\)", 1),
    ("hsb1_b", PRX, r"range (0\.85-0\.95) straddles LCDM's line", 1),
    # G16: DPS1 and Carl's survivor rule
    ("dps_n", DPS, r"\*\*Word set \(PRIMARY\):\*\* (\d+) pulsars", 1),
    ("dps_new", DPS, r"That leaves (\d+) new pulsars", 1),
    ("dps_newton", DPS, r"\| canonical \| [^|]* \| [^|]* \| [^|]* \| [^|]* \| (\d+\.\d-\d+\.\d) \| all three EXCLUDED", 1),
    ("dps_p", DPS, r"Every p is below (1e-\d+)\.", 1),
    ("dps_noise", DPS, r"in quadrature\) \| chi2/N (\d\.\d-\d\.\d), p", 1),
    ("dps_ci_p", DPS, r"nothing excluded \(p (\d\.\d+ to \d\.\d+)\)", 1),
    ("dps_indep", DPS, r"The word set is (NOT INDEPENDENT OF THE 69 ROWS)\.", 1),
    ("dps_asw", DPS, r"so PRX1's table reads G16 (FAILS, SHARED FAIL) under G16-H and under G16-P", 1),
    ("surv_words", SURV, r"\*\*Carl's answer, typed verbatim:\*\* \"([^\"]+)\"", 1),
    ("surv_both", SURV, r"\(Carl, typed: \"([^\"]+)\"\)", 1),
    ("surv_adopted", SURV, r"\| \*\*survivor rule \(adopted\)\*\* \| (NOT DECIDED) \(no model survives\)", 1),
    ("surv_asw", SURV, r"\| PRX1 table as written \| (FAILS, SHARED FAIL) \|", 1),
    # G11a: KLG1 on KiDS-Legacy around host-free lenses
    ("klg_word", KLG, r"\| canonical \| \*\*([A-Z -]+)\*\*, FRAGILE \|", 1),
    ("klg_lenses", KLG, r"around the (\d+,\d+) HF230 lenses", 1),
    ("klg_sources", KLG, r"KiDS-Legacy file \((\d+,\d+,\d+) sources\)", 1),
    ("klg_chi", KLG, r"chi\^2 83\.0 -> (\d+\.\d) \(canonical\), 79\.7 -> (?:\d+\.\d) \(alt\)", 1),
    ("klg_chi_alt", KLG, r"chi\^2 83\.0 -> \d+\.\d \(canonical\), 79\.7 -> (\d+\.\d) \(alt\)", 1),
    ("klg_chi_k1000", KLG, r"chi\^2 (\d+\.\d) -> \d+\.\d \(canonical\), \d+\.\d -> \d+\.\d \(alt\)", 1),
    ("klg_chi_k1000_alt", KLG, r"chi\^2 \d+\.\d -> \d+\.\d \(canonical\), (\d+\.\d) -> \d+\.\d \(alt\)", 1),
    ("klg_p", KLG, r"fits 48 points with chi\^2 \d+\.\d / \d+\.\d\s+\(p (\d\.\d+ / \d\.\d+)\)", 1),
    ("klg_outer_dex", KLG, r"The 0\.5-1\.1 Mpc group moved up: \+\d\.\d+ -> (\+\d\.\d+) dex canonical", 1),
    ("klg_outer_dex_alt", KLG, r"dex canonical, \+\d\.\d+ -> (\+\d\.\d+) alt", 1),
    ("klg_outer_sig", KLG, r"from inside 1 sigma to\s+(\d\.\d / \d\.\d) sigma above the model", 1),
    ("klg_f1", KLG, r"\| F1 additive, own covariance \| PASSES \(0\.5-1\.1 at (\+\d\.\d+); chi\^2 \d+\.\d+, p (?:\d\.\d+)\)", 1),
    ("klg_f1_p", KLG, r"\| F1 additive, own covariance \| PASSES \(0\.5-1\.1 at \+\d\.\d+; chi\^2 \d+\.\d+, p (\d\.\d+)\)", 1),
    ("klg_b21", KLG, r"G11a's fail on B21's own sample \((\+\d\.\d+ / \+\d\.\d+) dex\)", 1),
    ("klg_lcdm", KLG, r"L0 CENTRAL chi\^2 (\d+\.\d) / 48", 1),
    # G13a: KLC1 on KiDS-Legacy (numbers from klc1.json; text from RESULT.md)
    ("klc_clusters", KLC, r"G-OUT-M3 keeps (\d+ of its \d+) clusters", 1),
    ("klc_amp", KLC, r"The data still sit above form B's predicted outer shear\s+by (about \d+ %)", 1),
    ("klc_min", KLC, r"The smallest miss in any cell is (\+\d\.\d+)", 1),
    ("klc_plant_nf", KLC, r"The noise-free plant read Z (\+\d\.\d+ / \+\d\.\d+)", 1),
    ("klc_tmpl", KLC, r"template that is\s+(\d\.\d+) times different", 1),
    ("klc_plant_med", KLC, r"median \|Z\| (\d\.\d+ / \d\.\d+), \*\*PASS\*\*", 1),
    ("klc_lcdm_l1", KLC, r"\| L1, \(1 - b\) 0\.925 RC \(record-only central\) \| canonical \| (-\d\.\d+ / -\d\.\d+) \\\|", 1),
    ("klc_lcdm_l2", KLC, r"\| L2, eRASS1 WL M500, q = 1 \| canonical \| (-\d\.\d+ / -\d\.\d+) \\\|", 1),
    ("klc_indep", KLC, r"It is \*\*(not independent)\*\* of KiDS-1000", 1),
    # EHS1 and its correction C1
    ("ehs_can", EHS, r"\| canonical, g_ext 0 \(PRIMARY\) \| \*\*([A-Z ]+)\*\*, WITHIN SUPPLY", 1),
    ("ehs_alt", EHS, r"\| alt, g_ext 0 \(PRIMARY\) \| \*\*([A-Z0-9. ]+)\*\*, EXCEEDS SUPPLY", 1),
    ("ehs_hf_alt", EHS, r"\| alt \| \*\*(ONE EDGE FITS ALL FIVE GROUPS)\*\* at f", 1),
    ("ehs_hf_f", EHS, r"\*\*ONE EDGE FITS ALL FIVE GROUPS\*\* at f (\d\.\d, \d\.\d, \d\.\d);", 1),
    ("ehs_supply", EHS, r"Supply at the best f, isolated: \*\*(EXCEEDS SUPPLY)\*\* on both footings", 1),
    ("ehc_r1", EHC, r"\| f \| R_fold = (\d\.\d+) r_ta \(TAS1 / SLR2b\)", 1),
    ("ehc_r2", EHC, r"\| R_fold = (\d\.\d+) r_ta \(harness: R_set = R_3\) \|", 1),
    ("ehc_concl", EHC, r"(Under either ratio, no scanned f that fits all five HF230 groups on alt also holds the forest\.)", 1),
    # G10c: HCR1 via PRX1, DeepSeek robustness lanes
    ("prx_hcr1", PRX, r"joint justified corner, 105-HUD median (-\d\.\d+ \[-\d\.\d+, -\d\.\d+\])\s*/\s*-", 1),
    ("gb_pred", GB, r"predicted 105-system median \*\*(-\d\.\d+ to \+\d\.\d+ dex)\*\*", 1),
    ("gb_edge", GB, r"\| the 105's own edge-on fifth \(b/a < 0\.5, median i 78 deg\) \| \*\*(-\d\.\d+) \[", 1),
    ("gb_sparc", GB, r"\| SPARC at i >= 60, the same chain \(method control\) \| \*\*(\+\d\.\d+)\*\* \(n (?:\d+)\)", 1),
    ("gk_auc", W2, r"The AUC of \"is a 105\" against the n = 17 faint quartile is \*\*(\d\.\d+-\d\.\d+)\*\*", 1),
    ("gk_word", W2, r"\*\*Word: (G10c FAILS / FAILS; no key rescue)\.", 1),
    ("gd_smax", GD, r"The maximum justified W50 -> V_rot\s+correction for the 105 HUDs is \*\*(\+\d\.\d+ dex \(canonical\) / \+\d\.\d+ dex \(alt\))\*\*", 1),
    ("gd_frac", GD, r"i\.e\.\s+\*\*(\d+\.\d % / \d+\.\d %)\*\* of the", 1),
    ("gd_word", GD, r"\*\*Lane word: (NO-GO \(canonical\), NO-GO \(alt\))\.\*\*", 1),
    ("w2_x", W2, r"CSA1's H0-free fit carrying \d+\.\d+ has X = (\d\.\d+); the tied", 1),
    ("w2_like", W2, r"CSA1's H0-free fit carrying (\d+\.\d+) has X", 1),
    ("w2_tied_x", W2, r"the tied\s+X = (\d\.\d+) fit reads", 1),
    ("w2_tied", W2, r"the tied\s+X = \d\.\d+ fit reads (\d+\.\d+)\.", 1),
    # TVS1
    ("tvs_word", TVS, r"\*\*(NO SMOOTH TWO-VARIABLE SCREEN IN THIS BASIS)\*\* \(both footings", 1),
    ("tvs_deg", TVS, r"\| 2-D total degree in \(x = log10 size/m, y = log10 T/s\^-2\) \| (\d, \d, \d, \d, \d, \d) \|", 1),
    ("tvs_gap", TVS, r"is \*\*(\d\.\d+ dex)\*\*, and the gap from Pal 4", 1),
    ("tvs_notch", TVS, r"needs a \*\*notch narrower than (\d\.\d dex)\*\*", 1),
    # kappa
    ("kv_slip", KV, r"The equality that kills the route: \*\*`(kappa = gamma = 1/\(1\+eps\))`\*\*", 1),
    ("kv_status", KV, r"- Kappa = 1/2: \*\*(FITTED)\*\*, no derivation yet\.", 1),
    ("ts_kappa", TSV, r"The only coefficient-free number on record is\s+(\d\.\d+), (\d\.\d %) from 1/2", 1),
    ("ts_kappa_full", TSV, r"`kappa = sqrt\(8 pi/3\)/\(2 pi\) = sqrt\(2/\(3 pi\)\) = (\d\.\d+)`", 1),
    ("ts_g0b", TSV, r"delivered fraction is \*\*(\d\.\de-\d\.\.\d\.\de-\d)\*\*", 1),
    ("ts_kappa_pct", TSV, r"The only coefficient-free number on record is\s+\d\.\d+, (\d\.\d %) from 1/2", 1),
    ("lfx_only_graded", LF, r"\*\*FORM B ONLY, graded words\*\* \| \*\*(\d)\*\* \(G10b, G10d, G13a\)", 1),
    ("lfx_only_graded_alt", LF, r"\*\*FORM B ONLY, graded words\*\* \| \*\*\d\*\* \(G10b, G10d, G13a\) \| \*\*(\d)\*\* \(G10d, G13a\)", 1),
    ("cr_g0b", CR, r"Rule 6's joint is \"(CLOSED in the member sense: NOT CONSTRUCTIBLE in form B's action\s+family)\"", 1),
    ("ts_g0b_orders", TSV, r"\(median \d\.\de-\d\), (\d\.\d-\d\.\d orders) short", 1),
    ("prx_g11a_line", PRX, r"PASSES if every radius group lies\s+within (2 sigma and chi\^2 p >= 0\.01) at CENTRAL", 1),
    ("prx_g13_line", PRX, r"line (\|Z\| <= \d)\s+in both h cells\. PASSES", 1),
    ("prx_g15_k", PRX, r"Arm A anchor (\d\.\d+ / \d\.\d+), k = 3", 1),
    ("prx_d6", PRX, r"Existence after Frank 2012: (UNKNOWN WITHOUT A FETCH)\.", 1),
    # pre-registration and adoption
    ("adopt_words", ADOPT, r"\*\*Carl's answer, typed verbatim:\*\* \"([^\"]+)\"", 1),
    ("adopt_g2", ADOPT, r"\*\*G2 if D15 lands on the Newton side:\*\* (G2-R)\.", 1),
    ("adopt_g16", ADOPT, r"\*\*G16:\*\* option (G16-P)\.", 1),
    ("prx_d15", PRX, r"Produced by ESA's Gaia DR5 and our frozen builder\. DR5's release date: (UNKNOWN WITHOUT A FETCH)\.", 1),
    ("prx_sb_can", PRX, r"sigma_b <= \(anchor - 1\)/6 \| \*\*(\d\.\d+)\*\* \| \*\*\d\.\d+\*\* \|", 1),
    ("prx_sb_alt", PRX, r"sigma_b <= \(anchor - 1\)/6 \| \*\*\d\.\d+\*\* \| \*\*(\d\.\d+)\*\* \|", 1),
    ("prx_g13_q", PRX, r"to \+-(\d %)\s+\(today KiDS \d+ %, joint \d-\d %\)", 1),
    ("prx_g13_b", PRX, r"total\s+error\s+of\s+(\+-\d\.\d+) or better", 1),
    ("prx_g10c_line", PRX, r"line (-\d\.\d+) on the upper 95 % end \(\"REACHES THE LINE\"", 1),
    ("prx_g16_d", PRX, r"Kill-only line: a reading is\s+excluded at (d >= \d) \(scalar\) or (?:p < \d\.\d+) \(vector\)", 1),
    ("prx_g16_p", PRX, r"excluded at d >= \d \(scalar\) or (p < \d\.\d+) \(vector\)", 1),
    ("prxa_frida_date", PRXA, r"dates FRIDA II's kinematics to (about \d{4} \(inferred\))", 1),
    ("prxa_frd_rule", PRXA, r"(LAW FAILS ON FRIDA if mean > 3 sigma_mean or >= 3 galaxies at z < -3)", 1),
    ("frd_n", FRDP, r"rotation speeds of the (\d+) FRIDA gas-rich UDGs", 1),
    ("frd_graded", PRXA, r"\*\*graded set i_HI >= (\d+) deg \((\d)\)\*\*", 1),
    ("frd_graded_n", PRXA, r"\*\*graded set i_HI >= \d+ deg \((\d)\)\*\*", 1),
    ("frd_vrange", FRDP, r"- Range: canonical V_flat (\d+ to \d+ km/s)", 1),
    ("frd_newton", FRDP, r"The Newton twin is (\d+ to \d+ km/s)", 1),
    ("frd_ratio", FRDP, r"the law\s+sits (\d\.\d to \d\.\d times) above it", 1),
    ("frd_seal", FRDS, r"^(Sealed \d{4}-\d\d-\d\d), before any FRIDA rotation curve is public", 1),
    # expected windows, as stated in the committed route document (which quotes an uncommitted planning note)
    ("cr_d10c", CR, r"G10c needs resolved 2D HI for about 12 HUDs \(FRIDA paper\s+II, (~\d{4})\)", 1),
    ("cr_d11a", CR, r"G11a needs Euclid DR1 shear / isolated-lens profiles \((\d{4}.\d\d)\)", 1),
    ("cr_d13a", CR, r"eROSITA weak-lensing masses to ±2 % \((~\d{4})\)", 1),
    ("cr_d15", CR, r"small enough to separate the label \((early \d{4})\)", 1),
    ("cr_d16", CR, r"orbital-only pulsars \((~\d+ by \d{4}.\d\d)\)", 1),
    ("cr_local", CR, r"They already have dates in\s+(the coordinator's path document \(local\))", 1),
]

# v2 facts (lanes landed after the v1 pin). Each space in these patterns matches any run of whitespace (line wraps).
RXW = [
    # G2 / G15 from raw DR4 astrometry (RAW2) and PRX1 addendum A2 (DRAFT, not adopted)
    ("raw2_gam_can", RAW2, r"^\| RAW2 gamma-hat \(sigma_stat / sigma_sys / sigma_b\) \| \*\*(\d\.\d+)\*\*", 1),
    ("raw2_gam_alt", RAW2, r"^\| RAW2 gamma-hat \(sigma_stat / sigma_sys / sigma_b\) \| \*\*\d\.\d+\*\* \([^)]*\) \| \*\*(\d\.\d+)\*\*", 1),
    ("raw2_nsig", RAW2, r"^\| \(gamma-hat - 1\) / sigma_b ; \(anchor - gamma-hat\) / sigma_b \| (\+\d\.\d+) ;", 1),
    ("raw2_nsig_alt", RAW2, r"\(anchor 1\.1614\) \| (\+\d\.\d+) ;", 1),
    ("raw2_asig", RAW2, r"^\| \(gamma-hat - 1\) / sigma_b ; \(anchor - gamma-hat\) / sigma_b \| \+\d\.\d+ ; (\+\d\.\d+) \(anchor", 1),
    ("raw2_asig_alt", RAW2, r"\(anchor 1\.1614\) \| \+\d\.\d+ ; \*\*(\+\d\.\d+)\*\* \(anchor", 1),
    ("raw2_label_can", RAW2, r"^\| \*\*RAW2 label, as frozen\*\* \| \*\*([A-Z_]+)\*\* \|", 1),
    ("raw2_label_alt", RAW2, r"^\| \*\*RAW2 label, as frozen\*\* \| \*\*[A-Z_]+\*\* \| \*\*([A-Z_]+)\*\* \|", 1),
    ("raw2_alt_robust", RAW2, r"^\| robustness of that label \(section 3\) \| holds \| \*\*(NOT ROBUST)\*\*", 1),
    ("raw2_npairs", RAW2, r"\*\*F14\*\*: the registered (\d,\d+) pairs through RAW2's estimator", 1),
    ("raw2_f14_can", RAW2, r"pairs through RAW2's estimator \| \*\*(\d\.\d+)\*\* \|", 1),
    ("raw2_f14_alt", RAW2, r"pairs through RAW2's estimator \| \*\*\d\.\d+\*\* \| \*\*(\d\.\d+)\*\* \|", 1),
    ("raw2_g2", RAW2, r"^\| \*\*G2 \(form B as adopted\)\*\* \| \*\*(FAILS, unchanged)\*\* \|", 1),
    ("raw2_ctrl", RAW2, r"Corrected by the mean offset \(information, not\s+a frozen step\): .*?\*\*(both\s+UNDECIDED)\.\*\*", 1),
    ("a2_status", A2, r"^\*\*Status: (DRAFT\. Not adopted\.)", 1),
    ("a2_er", A2, r"\*\*ER \(registered decides; in force\):\*\* (the registered estimator's label sets G15 and G2; RAW2 is printed beside with\s+the flag\. RAW2 can change no word\.)", 1),
    ("a2_ec", A2, r"\*\*EC \(concordance; (drafted as the recommended rule)\):\*\*", 1),
    ("a2_repro", A2, r"^\*\*(REPRODUCES EXACTLY)\.\*\* Re-run", 1),
    # wide binaries and the tidal screen: EFE_MATCH, TIDAL_REGRADE (DeepSeek waves 7-8), VSG1 part G, TSK1, TVS1 erratum
    ("efe_sneed", CAP, r"read \*\*Delta = -?\d\.\d+, S_need = (\d\.\d+)\*\*", 1),
    ("efe_105", CAP, r"\*\*The one separation that survives is 105 minus SPARC at the SAME environment: (-\d\.\d+ \[-\d\.\d+,\s+-\d\.\d+\]) over", 1),
    ("efe_word", CAP, r"\*\*(The screening explanation dies)\.\*\*", 1),
    ("tr_word", CAP, r"\*\*TIDAL_REGRADE: (the 11/4/2 does not obtain)\.\*\*", 1),
    ("tr_disjoint", CAP, r"the intervals are disjoint by \*\*(\d\.\d+x / \d\.\d+x)\*\*", 1),
    ("tr_bin", CAP, r"the named\s+failure is \*\*(bin 3 \(5-7 kAU\))\*\*", 1),
    ("vsg_g_can", VSG, r"^\| Part G, G2R jointly with G1 and G6 \(D3 \+ D4, information\) \| (\*\*\d+\*\* of \d+) G2R-passing keys", 1),
    ("vsg_g_alt", VSG, r"^\| Part G, G2R jointly with G1 and G6 \(D3 \+ D4, information\) \| \*\*\d+\*\* of \d+ G2R-passing keys \| (\*\*\d+\*\* of \d+) G2R", 1),
    ("vsg_g2r", VSG, r"^\| \*\*Part G\*\*: separation-independent velocity key \(f, E, L\), G2R alone \| \*\*(G2R PASSES FOR SOME KEY)\*\*", 1),
    ("tsk_word", TSK, r"^\| \*\*T0\*\* \(log10[^|]*\| (NO KERNEL IN THIS GRAMMAR) \|", 1),
    ("tsk_ratio", TSK, r"^\| \*\*T0/T2\*\* [^|]*\| (NUMEROLOGY-LEVEL), ", 1),
    ("tvse_word", TVSE, r"\*\*(TVS1's word holds on the actual objects at degrees 1-6)\.\*\*", 1),
    # G10c: RHI_MEASURE (wave 8) and its correction, BPL1, SMR1 and part S, RAW10, the speed-free lanes, HISTKEY
    ("rhi_feas", CAP, r"\*\*(\d,\d+) feasible\s+\(q1,q2,n\) points, AUC 1\.000\*\*", 1),
    ("rhi_claim", CAP, r"\*\*(The anomaly is a\s+radius-convention artefact)\.\*\*", 1),
    ("w8_withdrawn", W8C, r"\*\*G10c stays FAILS/FAILS; (there is no 11/4/2)\.\*\*", 1),
    ("w8_state", W8C, r"\*\*(The corrected state is 10/5/2, with no live positive)\.\*\*", 1),
    ("bpl_word", BPL, r"^\*\*Word \(frozen\): (CONSTRUCTION ARTEFACT)\.\*\*", 1),
    ("bpl_sparc", BPL, r"sits at a median \*\*(\d\.\d+) RHI\*\*", 1),
    ("bpl_best", BPL, r"The best HUD median with the SPARC words held is\s+(-\d\.\d+ to -\d\.\d+), against", 1),
    ("smr_p_can", SMR, r"Canonical: (\d,\d+) feasible band-pass points", 1),
    ("smr_p_alt", SMR, r"Alt: (\d,\d+) feasible, 300/300", 1),
    ("smrs_word", SMRS, r"^\*\*G10c FAILS under the symmetric convention on both footings:\*\* (0 feasible settings)", 1),
    ("smrs_sparc", SMRS, r"at (\d,\d+) \(canonical\) / \d,\d+ \(alt\) band-pass settings", 1),
    ("smrs_sparc_alt", SMRS, r"at \d,\d+ \(canonical\) / (\d,\d+) \(alt\) band-pass settings", 1),
    ("smrs_miss", SMRS, r"The -0\.10 line for the 105 median is missed by (about \d\.\d dex) in every symmetric row", 1),
    ("raw10_word", RAW10, r"^\*\*HUD row: (STANDS / STANDS)\*\*", 1),
    ("raw10_can", RAW10, r"from -0\.647 to \*\*(-\d\.\d+ \[-\d\.\d+, -\d\.\d+\])\*\* \(canonical\)", 1),
    ("raw10_alt", RAW10, r"from -0\.686 to \*\*(-\d\.\d+ \[-\d\.\d+, -\d\.\d+\])\*\* \(alt\)", 1),
    ("raw10_n", RAW10, r"\*\*HUDs: (\d+ of \d+)\*\*", 1),
    ("raw10_best", RAW10, r"the best is K x1\.10 at (-\d\.\d+ / -\d\.\d+)", 1),
    ("raw10_sym", RAW10, r"The symmetry gate reads \*\*(PIPELINE-BIASED)\*\*", 1),
    ("vfr_word", VFR, r"1\. \*\*Word, canonical: (NO SURVIVOR WITHOUT MEASURED SPEED)\.\*\*", 1),
    ("srf_n_can", SRF, r"graded with the faithful PD1 refit, (\d+) \(canonical\) and \d+ \(alt\)", 1),
    ("srf_n_alt", SRF, r"graded with the faithful PD1 refit, \d+ \(canonical\) and (\d+) \(alt\)", 1),
    ("srf_red", SRF, r"\*\*None of them is a law\. The red team leaves (0 / 0)\.\*\*", 1),
    ("hld_word", HLD, r"^1\. \*\*Frozen word: (HOLD-OUT SURVIVOR FOUND / HOLD-OUT SURVIVOR FOUND)\.\*\*", 1),
    ("hld_n_can", HLD, r"Of SRF2's \d+ canonical and \d+ alt frozen\s+survivors, (\d+) and \d+ pass", 1),
    ("hld_n_alt", HLD, r"Of SRF2's \d+ canonical and \d+ alt frozen\s+survivors, \d+ and (\d+) pass", 1),
    ("hist_word", W4V, r"^# Wave 4 verdict \(2026-12-09\): (the A4 history door closes on the register's data)", 1),
    ("hist_ceil", W4V, r"family on it: (\d\.\d+ dex canonical / \d\.\d+ alt)", 1),
    # G11a from raw KiDS shear (RAW11); G13a with raw eRASS1 gas (RAW13), cluster audit (wave 8)
    ("raw11_word", RAW11, r"\*\*Frozen word, both footings: (NO VERDICT)\.\*\*", 1),
    ("raw11_kplant", RAW11, r"K-plant-exact \((\d\.\d+ / \d\.\d+) against a 0\.03 line\)", 1),
    ("raw11_dr41", RAW11, r"to (\+\d\.\d+ / \+\d\.\d+)\s+on DR4\.1", 1),
    ("raw11_leg", RAW11, r"and (\+\d\.\d+ / \+\d\.\d+) on Legacy", 1),
    ("raw11_bind", RAW11, r"The binding miss is now (\d\.\d-\d\.\d Mpc)", 1),
    ("raw11_bind_dex", RAW11, r"data below the gate's model by (\d\.\d+-\d\.\d+ dex)", 1),
    ("raw13_word", RAW13, r"The frozen word is (NOT EVALUABLE) on both footings \(the X-ray plant", 1),
    ("raw13_v1", RAW13, r"puts G-OUT-M3 at (\+\d\.\d+ / \+\d\.\d+) on both footings, under the line", 1),
    ("raw13_d", RAW13, r"^\| \*\*M3 \(G13a\)\*\* \| \*\*(\+\d\.\d+ \+- \d\.\d+)\*\*", 1),
    ("ca_word", CAP, r"\*\*CLUSTER_AUDIT: (G13a and G11a stay FAILS)\.\*\*", 1),
    ("ca_debt", CAP, r"The (\d+ %) debt is a \*\*bookkeeping artefact\*\*", 1),
    # G0b: G0B_FIRST and CHARGE_TOP (waves 7-8)
    ("g0bf_word", CAP, r"\*\*G0B_FIRST: (NO DERIVATION, G0b stays FAILS)\.\*\*", 1),
    ("ct_word", CAP, r"\*\*CHARGE_TOP: (NO SELECTION, G0b stays FAILS)\.\*\*", 1),
    # searches over actions, sectors and formulas
    ("asg_n", ASG, r"^\| members enumerated \| (\d+,\d+,\d+) \|", 1),
    ("asg_word", ASG, r"The grammar's verdict is \*\*(NO MEMBER BEATS FORM B IN THIS GRAMMAR)\*\*", 1),
    ("asg_tie", ASG, r"^\| \*\*word\*\* \| \*\*(TIES)\*\* \|", 1),
    ("asg_tie_can", ASG, r"^\| members tying form B \(form B itself is 1 of them\) \| (\d+,\d+) \|", 1),
    ("asg_tie_alt", ASG, r"^\| members tying form B \(form B itself is 1 of them\) \| \d+,\d+ \| (\d+,\d+) \|", 1),
    ("asge_word", ASGE, r"\*\*The word stays (TIES on both footings), with the same tying members", 1),
    ("vsg_word", VSG, r"^\| \*\*lane word\*\* \| \*\*(NO MEMBER BEATS FORM B IN THIS GRAMMAR)\*\* \|", 1),
    ("vsg_a", VSG, r"^\| best tally \(P / F / ND / NG\) \| \*\*(\d / \d / \d / \d)\*\* \|", 1),
    ("vsg_d", VSG, r"^\| best tally \| \*\*(\d / \d / \d / \d)\*\* \|", 1),
    ("sr_law", CAP, r"\*\*SR_LAW \S (NO-GO over the grammar)\.\*\*", 1),
    ("sr_kappa", CAP, r"\*\*SR_KAPPA \S (NO-GO, no new clue)\.\*\*", 1),
    ("sr_coinc", CAP, r"perturbed identity \(368\);\s+\*\*(0 coincidences)\*\*", 1),
    ("sr_nval", CAP, r"Exhaustive to complexity 7: (\d+,\d+,\d+) distinct values", 1),
    # ---- v3 ----
    ("cube_word", RAWC, r"^\*\*FROZEN WORD: (CONFIRMS THE CENTRAL TILT)\. G10c stays FAILS / FAILS\.\*\*", 1),
    ("cube_i", RAWC, r"^\| S1 beam-corrected i \| [^|]* \| \*\*(\d+ \+- \d+ deg)\*\* \|", 1),
    ("cube_v", RAWC, r"^\| V = Vproj / sin i \| [^|]* \| \*\*(\d+\.\d km/s)\*\* \|", 1),
    ("cube_r", RAWC, r"^## The G10c row \(R = (\d\.\d kpc),", 1),
    ("cube_can", RAWC, r"^\| canonical \| \*\*(-\d\.\d+)\*\* \|", 1),
    ("cube_alt", RAWC, r"^\| alt \| \*\*(-\d\.\d+)\*\* \|", 1),
    ("cube_fav", RAWC, r"^\| canonical \| \*\*-\d\.\d+\*\* \| (-\d\.\d+) \|", 1),
    ("cube_fav_alt", RAWC, r"^\| alt \| \*\*-\d\.\d+\*\* \| (-\d\.\d+) \|", 1),
    ("cube_need", RAWC, r"Reaching -0\.10 needs V = (\d+\.\d / \d+\.\d km/s) at", 1),
    ("cube_x", RAWC, r"(\d\.\d-\d\.\dx) the measured curve", 1),
    ("cube_lit", RAWC, r"face-on than the literature (\d+ \+- \d)", 1),
    ("cube_flux", RAWC, r"^\| flux \(Jy km/s\) \| [^|]* \| \*\*(\d\.\d+)\*\* \(ALFALFA", 1),
    ("cube_beam", RAWC, r"Beam (\d+\.\d x \d+\.\d arcsec)", 1),
    ("d7_words", D7, r"^Carl's words: \"([^\"]+)\"", 1),
    ("d7_ref", D7, r"the ALFALFA single-dish flux of AGC 114905, (\d\.\d+ Jy km/s)", 1),
    ("r13b_word", R13B, r"Still \*\*(NOT EVALUABLE on both footings)\*\*", 1),
    ("r13b_z", R13B, r"PRIMARY reads Z (\+\d\.\d+ / \+\d\.\d+) \|", 1),
    ("r13b_plant", R13B, r"comes back at a median of (\d\.\d+), sigma", 1),
    ("r13b_fragile", R13B, r"\*\*So even with every control passing, the word would be (FRAGILE)\.\*\*", 1),
    ("ft_verdict", FT, r"\*\*The verdict is stated up front: (there is no theory in the explored space that passes all gates)\.\*\*", 1),
    ("ft_genomes", FT, r"(\d,\d+) unique genomes", 1),
    ("ft_best1", FT, r"The best 1-sigma card is \*\*(\d+ PASSES / \d FAILS / \d ND / \d NE)\*\*", 1),
    ("ft_best3", FT, r"The best 3-sigma card is \*\*(\d+ PASSES / \d FAILS / \d ND / \d NE)\*\*", 1),
    ("ft_excl", FT, r"\*\*(G2, G6 and G8 are never all three PASSES)\.\*\* This is", 1),
    ("ft_audit", FT, r"The audit's verdict: \*\*(no MECH_SYNTH genome beats form B; no record gate word changes)\.\*\*", 1),
    ("ft_g10c", FT, r"The largest 105 median compatible with the four SPARC words is \*\*(-\d\.\d+)\*\*", 1),
    ("a2d_words", DA2, r"He answered verbatim: \"([^\"]+)\"", 1),
    ("a2d_adopted", DA2, r"^DECISION: PRX1 addendum A2 is (ADOPTED as drafted) at", 1),
    ("a2d_rule", DA2, r"Disagreement rule \*\*(EC \(concordance\))\*\*:", 1),
    ("a2d_ec", DA2, r"Disagreement rule \*\*EC \(concordance\)\*\*: (G15 and G2 take a data word only where both estimators reach the same side; otherwise G15 reads CANNOT BE DECIDED \(ESTIMATORS DISAGREE\) and G2 stays FAILS\.)", 1),
    ("a2d_never", DA2, r"(EC can only withhold a word the registered estimator would give, never give one it would not)\.", 1),
    ("kids_dr4_ack", KIDS, r"^DR4 STATEMENT: (.+)$", 1),
    ("kids_k1000_cite", KIDS, r"^KIDS-1000 CITATION: (.+)$", 1),
    ("kids_leg_ack", KIDS, r"^LEGACY STATEMENT: (.+)$", 1),
    ("kids_leg_cite", KIDS, r"^LEGACY CITATION: (.+)$", 1),
    ("kids_bright", KIDS, r"^BRIGHT INSTRUCTION: (.+)$", 1),
    # v3.3: MUT1 / MUT2, CHARGE_SYM, the MUT2 erratum (outside audit), LAW2's fitted-constant count
    ("ft_mut2", FT, r"The closest is now \*\*MUT2's action: (12 PASSES / 3 FAILS) (?:\S+ ){0,4}", 1),
    ("m2_claim", M2R, r"\*\*Best valid action \(NOT GRADED = 0\): \((12, 3, 2, 0)\) on canonical", 1),
    ("er_card", M2ER, r"\*\*Corrected card for the best valid member: (11 / 4 / 2 / 0) on both footings\.\*\*", 1),
    ("er_fails", M2ER, r"^- Fails: (G0b, G10c, G11a, G13a)\.$", 1),
    ("er_nd", M2ER, r"^- Not decided: (G15, G16)\.$", 1),
    ("er_words", M2ER, r'typed in chat: "([^"]+)"', 1),
    ("er_z", M2ER, r"G-OUT-M3 reads Z \*\*(\+\d\.\d+ / \+\d\.\d+)\*\*", 1),
    ("er_stress", M2ER, r"shifts the outer band by at most (\de-\d) relative", 1),
    ("er_beat", M2ER, r"it (beats form B by one gate \(G2\))", 1),
    ("er_g2", M2ER, r"bins chi2 (\d+\.\d+) \(canonical\) / \d+\.\d+ \(alt\) against", 1),
    ("er_g2_alt", M2ER, r"bins chi2 \d+\.\d+ \(canonical\) / (\d+\.\d+) \(alt\) against", 1),
    ("er_g2_line", M2ER, r"\(alt\) against (\d+\.\d+)", 1),
    ("er_edge", M2ER, r"The screen is a body-keyed edge at (\d+\.\d kAU)\.", 1),
    ("er_mut1_edge", M2ER, r"MUT1 (\d+\.\d+ kAU)", 1),
    ("er_g0a", M2ER, r"The action still lacks (a covariant definition of the radius the screen uses)", 1),
    ("law2_mut1_fit", LAW2R, r"\| \*\*11 / 4 / 2 / 0\*\* \| (\d) \(MUT1 n_fit", 1),
    ("law2_fb_fit", LAW2R, r"^\| form B \(the record\) \| 10 / 5 / 2 / 0 \| (\d) \(kappa", 1),
    ("cs_word", CSR, r"\*\*Word: (NO-GO over the field-level charge grammar)\.", 1),
    # v3.2: the other data providers' statements, copied verbatim into DATA_ACKNOWLEDGEMENTS.md (read 2026-12-09)
    ("gaia_ack", DACK, r"^GAIA STATEMENT: (.+)$", 1),
    ("gaia_cite", DACK, r"^GAIA CITE INSTRUCTION: (.+)$", 1),
    ("ero_ack", DACK, r"^EROSITA STATEMENT: (.+)$", 1),
    ("nrao_ack", DACK, r"^NRAO STATEMENT: (.+)$", 1),
    ("nrao_proj", DACK, r"public VLA project (\d\dA-\d{3});", 1),
    ("leg_ack", DACK, r"^LEGACY SURVEYS STATEMENT: (.+)$", 1),
    ("ned_ack", DACK, r"^NED STATEMENT: (.+)$", 1),
    ("alf_title", DACK, r"^ALFALFA CATALOGUE TITLE: (.+)$", 1),
    ("sparc_ask", DACK, r"^SPARC INSTRUCTION: (.+)$", 1),
    ("dust_src", DACK, r"^IRSA DUST SOURCES: (.+)$", 1),
    ("sr_screen", CAP, r"\*\*SR_SCREEN \S (no <=3-parameter screen)\.\*\*", 1),
]

JS = [  # (key, path, json path, format)
    ("klc_z_can_1", KLCJ, ["primary", "canonical", "Z", "h0672"], "+.3f"),
    ("klc_z_can_2", KLCJ, ["primary", "canonical", "Z", "h0686"], "+.3f"),
    ("klc_z_alt_1", KLCJ, ["primary", "alt", "Z", "h0672"], "+.3f"),
    ("klc_z_alt_2", KLCJ, ["primary", "alt", "Z", "h0686"], "+.3f"),
    ("klc_k_can_1", KLCJ, ["primary", "canonical", "kids1000", "h0672"], "+.3f"),
    ("klc_k_can_2", KLCJ, ["primary", "canonical", "kids1000", "h0686"], "+.3f"),
    ("klc_k_alt_1", KLCJ, ["primary", "alt", "kids1000", "h0672"], "+.3f"),
    ("klc_k_alt_2", KLCJ, ["primary", "alt", "kids1000", "h0686"], "+.3f"),
    ("klc_word_can", KLCJ, ["primary", "canonical", "word"], None),
    ("klc_word_alt", KLCJ, ["primary", "alt", "word"], None),
    ("klc_fragile_can", KLCJ, ["fragile", "canonical"], "len"),
    ("hip_doi", HIPR, ["doi"], None),
    ("hip_title", HIPM, ["metadata", "title"], None),
]


def show(pin, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True)
    if r.returncode: sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


def clean(s):
    s = s.replace("**", "").replace("`", "")
    return re.sub(r"\s+", " ", s).strip()


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else open(os.path.join(HERE, "CLN1_pin.txt")).read().split()[0]
    F = {}; cache = {}
    def text(p):
        if p not in cache: cache[p] = show(pin, p)
        return cache[p]
    def put(k, v, src, how, spec=None):
        if k in F: sys.exit(f"duplicate fact {k}")
        F[k] = {"value": v, "source": src, "read": how}
        if spec: F[k]["fmt"] = spec
    for k, path, rx, n in RX + [(k, p, rx.replace(" ", r"\s+"), n) for k, p, rx, n in RXW]:
        ms = list(re.finditer(rx, text(path), re.M))
        if len(ms) != n: sys.exit(f"fact {k}: {len(ms)} matches of {rx!r} in {path} at {pin} (want {n})")
        if n: put(k, clean(ms[0].group(1)), path, ["regex", rx])
    for k, path, jp, spec in JS:
        v = json.loads(text(path))
        for p in jp: v = v[p]
        if spec == "len": v, spec = len(v), None
        put(k, v, path, ["json"] + jp, spec)
    # each row of the sheet: what it tests and its final word (cells 2 and 3 of the row line)
    for r in ROWS:
        rx = r"^\| " + re.escape(r) + r" (?:\(via G\w+\) )?\| ([^|]*) \| ([^|]*) \|"
        ms = list(re.finditer(rx, text(CS), re.M))
        if len(ms) != 1: sys.exit(f"row {r}: {len(ms)} rows in the sheet")
        put(f"row_{r}_what", clean(ms[0].group(1)), CS, ["regex", rx, 1])
        w = re.search(WORDS, ms[0].group(2))
        if not w: sys.exit(f"row {r}: no word")
        put(f"row_{r}_word", w.group(1), CS, ["regex", rx, 2, WORDS])
    meta = json.loads(show(pin, META))
    put("creator", meta["metadata"]["creators"][0]["name"], META, ["json", "metadata", "creators", 0, "name"])
    put("affil", meta["metadata"]["creators"][0]["affiliation"], META, ["json", "metadata", "creators", 0, "affiliation"])
    json.dump({"pin": pin, "facts": F}, open(os.path.join(HERE, "CLN1_facts.json"), "w"), indent=1, sort_keys=True)
    print(f"CLN1 sources at {pin}: {len(F)} facts -> CLN1_facts.json")


if __name__ == "__main__":
    main()
