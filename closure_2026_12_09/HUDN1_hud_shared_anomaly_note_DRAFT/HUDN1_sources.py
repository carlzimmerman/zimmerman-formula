#!/usr/bin/env python3
"""HUDN1 sources: read every number and word of the HUDN1 note (the 105 gas-rich ultra-diffuse galaxies, a shared
anomaly of form B and LCDM) from git at one origin pin.

  nice -n 17 python3 -I -B closure_2026_12_09/HUDN1_hud_shared_anomaly_note_DRAFT/HUDN1_sources.py [PIN]

PIN defaults to HUDN1_pin.txt. Each fact is read by script from a committed file at the pin: a JSON path for JSON
files, or one regular-expression group for Markdown files (whitespace collapsed, Markdown bold and backticks removed;
each pattern must match exactly as often as stated; each space in a pattern matches any run of whitespace). Metadata
(author, affiliation) come from CLN1's committed Zenodo metadata; the data acknowledgements from CLN1's committed
DATA_ACKNOWLEDGEMENTS.md (read 2026-12-09 on Carl's typed GO; nothing is fetched here). Writes HUDN1_facts.json.
Reads no network. kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))

CS = "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"
FRZ = "closure_2026_12_08/FRZ1_record_freeze/FREEZE.md"
LFX = "closure_2026_12_08/LFX1_like_for_like_fail_ledger/RESULT.md"
LCU = "closure_2026_11_19/LCU1_lcdm_on_hud_wall/RESULT.md"
HCR = "closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md"
RAW10 = "closure_2026_12_09/RAW10_g10c_raw_hi/RESULT.md"
RC = "deepseek_push/AGENTS_2026_12_10/RAW_CUBE/RESULT.md"
D7 = "deepseek_push/AGENTS_2026_12_10/RAW_CUBE/CARLS_DECISION_2026-12-09_D7.md"
GB = "deepseek_push/AGENTS_2026_12_09/G10C_BIAS/REPORT.md"
GD = "deepseek_push/AGENTS_2026_12_09_WAVE3/G10C_DISP/REPORT.md"
GK = "deepseek_push/AGENTS_2026_12_09_WAVE2/G10C_KEY/REPORT.md"
BPL = "closure_2026_12_09/BPL1_bandpass_like_for_like/RESULT.md"
SMRS = "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/RESULT_S.md"
SMRSJ = "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/numbers_S.json"
EFE = "deepseek_push/AGENTS_2026_12_09_WAVE7/EFE_MATCH/REPORT.md"
SRF = "closure_2026_12_09/SRF2_speed_free_symbolic_regression/RESULT.md"
HLD = "closure_2026_12_09/HLD1_holdout_survivor_test/RESULT.md"
L1 = "closure_2026_12_09/LAW1_varying_law_search/RESULT.md"
L2 = "closure_2026_12_09/LAW2_first_principles_search/RESULT.md"
ORI = "closure_2026_12_09/ORI1_orientation_free_g10c/RESULT.md"
PRX = "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md"
PRXA = "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md"
ADOPT = "closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md"
FRDS = "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/SEAL.md"
HIPR = "closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_record.json"
HIPM = "closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_zenodo_metadata.json"
HIPF = "closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_facts.json"
DACK = "closure_2026_12_09/CLN1_closure_note_DRAFT/DATA_ACKNOWLEDGEMENTS.md"
META = "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_zenodo_metadata.json"

N = r"-\d\.\d+"; CI = r"-\d\.\d+ \[-\d\.\d+, -\d\.\d+\]"
RX = [
    # the law, constants, footings, tally and the G10c row (closure sheet, freeze file)
    ("a0_can", CS, r"Canonical a0 (\d\.\d+e-11)", 1),
    ("a0_alt", CS, r"alt a0 (\d\.\d+e-10) m s\^-2 are never pooled", 1),
    ("kappa", CS, r"kappa = (\d/\d) and \d\.\d+ are FITTED", 1),
    ("share", CS, r"kappa = \d/\d and (\d\.\d+) are FITTED", 1),
    ("tally_pass", CS, r"Tally, by decision, each footing: (\d+) PASSES", 1),
    ("tally_fail", CS, r"Tally, by decision, each footing: \d+ PASSES \([^)]*\) / (\d+) FAILS", 1),
    ("tally_nd", CS, r"/ (\d+) NOT DECIDED \(G15, G16\)\.", 1),
    ("law", FRZ, r"the law g\^2 / \(a0 \+ g\) = g_N, i\.e\. (nu\(y\) = 1/2 \+ sqrt\(1/4 \+ 1/y\)), and", 1),
    ("law_g", FRZ, r"the law (g\^2 / \(a0 \+ g\) = g_N), i\.e\. nu\(y\)", 1),
    ("a0_law", FRZ, r"(a0 = kappa c sqrt\(G rho_DE\)) on the two footings", 1),
    ("g10c_word", CS, r"^\| G10c \| [^|]* \| \*\*(FAILS / FAILS)\*\*", 1),
    ("g10c_hud", CS, r"HUD median (-\d\.\d+ / -\d\.\d+) \|", 1),
    ("n105", CS, r"^\| G10c \| LSB discs, AGC 114905, (\d+) HUDs \|", 1),
    ("g10c_agc", CS, r"AGC 114905 (-\d\.\d+ / -\d\.\d+) dex; HUD median", 1),
    # LFX1: the like-for-like ledger
    ("lfx_lcdm", LFX, r"^\| G10c HUDs \(105\), line 0 \| [^|]* \| FAILS \| (-\d\.\d+ to -\d\.\d+) \(8 combinations\), FAILS \(LCU1\)", 1),
    ("n_comb", LFX, r"FAILS \| -\d\.\d+ to -\d\.\d+ \((\d) combinations\), FAILS \(LCU1\)", 1),
    ("lfx_word", LFX, r"FAILS \(LCU1\) \| all 8 FAIL \| \*\*(SHARED FAIL)\*\* \|", 1),
    ("lfx_below", LFX, r"(\d+) of them sit below baryons-only Newton", 1),
    ("lfx_shared_n", LFX, r"^\| SHARED FAIL \| (\d) \(G2, G10c, G11a\) \|", 1),
    ("lfx_lcdm_only", LFX, r"^\| LCDM ONLY \| (\d) \| \d \|", 1),
    # LCU1: what LCDM's grading assumes
    ("lcu_ingred", LCU, r"no per-object freedom: (abundance matching or an HI-halo relation with scatter, Dutton & Maccio c\(M\) with scatter, and NFW or the DC14 feedback cores)\.", 1),
    ("lcu_range", LCU, r"predicts the 105 HUDs \*\*(\d\.\d+ to \d\.\d+) dex too high in g\*\*", 1),
    ("lcu_primary", LCU, r"^\| LCDM R1 Moster13 \+ NFW \(primary\) \| (-\d\.\d+) \| FAILS LOW", 1),
    ("lcu_gap_b", LCU, r"same size for every model: form B (-\d\.\d+), LCDM R1 \+ NFW -\d\.\d+, MOND", 1),
    ("lcu_gap_l", LCU, r"same size for every model: form B -\d\.\d+, LCDM R1 \+ NFW (-\d\.\d+), MOND", 1),
    ("lcu_sparc_n", LCU, r"On the (\d+) matched SPARC dwarfs \(same M_b", 1),
    ("lcu_sparc_fit", LCU, r"On the \d+ matched SPARC dwarfs \(same M_b, same R / r_M\), (\d of the \d) LCDM combinations FIT", 1),
    ("lcu_halo_dex", LCU, r"That is (\d\.\d+) dex below the abundance-matched", 1),
    ("lcu_tail", LCU, r"Tail count: (\d+ of \d+) HUDs fall in LCDM's own lower 5 % tail", 1),
    ("lcu_tail_b", LCU, r"Form B puts (\d+ of \d+) in its own tail", 1),
    ("lcu_sparc_fragile", LCU, r"\| -0\.013 \| (FITS \(FRAGILE: c norm \+-0\.1, halo x\(1-f_b\)\)) \|", 1),
    # HCR1: every justified correction combined, both models
    ("hcr_word", HCR, r"^\*\*Word: (STANDS) \(canonical\), STANDS \(alt\)\.\*\*", 1),
    ("hcr_J_can", HCR, r"^- canonical \*\*(" + CI + r")\*\*;", 1),
    ("hcr_J_alt", HCR, r"^- alt \*\*(" + CI + r")\*\*\.", 1),
    ("hcr_lcdm", HCR, r"the primary combination \(R1 \+ NFW\) gives \*\*(" + CI + r")\*\*", 1),
    ("hcr_lcdm_range", HCR, r"Its median is (-\d\.\d+ to -\d\.\d+) across its 8 combinations", 1),
    ("hcr_gain_l", HCR, r"LCDM gains more than form B from the same corrections \((\+\d\.\d+) against \+\d\.\d+\)", 1),
    ("hcr_gain_b", HCR, r"LCDM gains more than form B from the same corrections \(\+\d\.\d+ against (\+\d\.\d+)\)", 1),
    ("hcr_lcdm_best", HCR, r"its best upper end is (-\d\.\d+) \(R2 \+ DC14\)", 1),
    ("hcr_h", HCR, r"(LCDM keeps LCU1's h = 0\.7 for its halos at H0 74) \(its frozen ingredient\)", 1),
    ("hcr_rt_one", HCR, r"R_t,meas rests on (one) tabulated resolved HUD curve", 1),
    # RAW10: raw ALFALFA spectra and raw DR10 images
    ("raw10_word", RAW10, r"^\*\*HUD row: (STANDS / STANDS)\*\*", 1),
    ("raw10_can", RAW10, r"from -0\.647 to \*\*(" + CI + r")\*\* \(canonical\)", 1),
    ("raw10_alt", RAW10, r"from -0\.686 to \*\*(" + CI + r")\*\* \(alt\)", 1),
    ("raw10_n", RAW10, r"^- \*\*HUDs: (\d+) of 105\*\* \(floor", 1),
    ("raw10_nspec", RAW10, r"1-D HI spectra, survey-reduced, baselined \(lowest public level\) \| (\d+ of \d+) \|", 1),
    ("raw10_nimg", RAW10, r"coadd PSFs \| (\d+ of \d+) \|", 1),
    ("raw10_sym_word", RAW10, r"The symmetry gate reads \*\*(PIPELINE-BIASED)\*\*", 1),
    ("raw10_nsym", RAW10, r"^- \*\*Symmetry set: (\d+) of 40\*\*", 1),
    ("raw10_spipe", RAW10, r"read S_pipe (" + CI + r")\. On", 1),
    ("raw10_sref", RAW10, r"they read S_ref (-\d\.\d+), so the offset", 1),
    ("raw10_off", RAW10, r"so the offset is (\d\.\d+) dex and the gate reads PIPELINE-BIASED", 1),
    ("raw10_off_sd", RAW10, r"an offset of (\d\.\d+) \(within 0\.15\)\. The", 1),
    ("raw10_dist", RAW10, r"distances are (\d\.\d+)x SPARC's in the median", 1),
    ("raw10_diff", RAW10, r"The differential is then (" + CI + r") on both footings", 1),
    ("raw10_lift", RAW10, r"It reduces it by about (\d\.\d+) dex, almost all from per-galaxy axis ratios", 1),
    ("raw10_fav", RAW10, r"gives a HUD median of (" + CI + r") canonical", 1),
    ("raw10_w50", RAW10, r"agree with Leisman's to within (\d+ %) in W50", 1),
    ("raw10_flux", RAW10, r"in W50 and (\d\.\d %) in flux", 1),
    ("raw10_agc_opt", RAW10, r"^\*\*AGC 114905 \(optical\): (REACHES THE LINE)\*\* by the frozen rule", 1),
    # RAW_CUBE: AGC 114905 from the raw VLA cube; Carl's decision D7
    ("rc_word", RC, r"^\*\*FROZEN WORD: (CONFIRMS THE CENTRAL TILT)\.", 1),
    ("rc_g10c", RC, r"CONFIRMS THE CENTRAL TILT\. G10c stays (FAILS / FAILS)\.\*\*", 1),
    ("rc_i", RC, r"^\| S1 beam-corrected i \| [^|]* \| \*\*(\d+ \+- \d+) deg\*\* \|", 1),
    ("rc_vproj", RC, r"^\| S2 Vproj\(9\.9 kpc\) \| [^|]* \| \*\*(\d+\.\d \+- \d\.\d) km/s\*\* \|", 1),
    ("rc_v", RC, r"^\| V = Vproj / sin i \| [^|]* \| \*\*(\d+\.\d) km/s\*\* \|", 1),
    ("rc_r", RC, r"\(R = (\d\.\d) kpc, V_b = \d+\.\d km/s", 1),
    ("rc_vb", RC, r"\(R = \d\.\d kpc, V_b = (\d+\.\d) km/s", 1),
    ("rc_can", RC, r"^\| canonical \| \*\*(-\d\.\d+)\*\* \|", 1),
    ("rc_can_fav", RC, r"^\| canonical \| \*\*-\d\.\d+\*\* \| (-\d\.\d+) \|", 1),
    ("rc_can_unf", RC, r"^\| canonical \| \*\*-\d\.\d+\*\* \| -\d\.\d+ \| (-\d\.\d+) \|", 1),
    ("rc_can_pv", RC, r"^\| canonical \| [^\n]* \| (-\d\.\d+ / -\d\.\d+) \|$", 1),
    ("rc_alt", RC, r"^\| alt \| \*\*(-\d\.\d+)\*\* \|", 1),
    ("rc_alt_fav", RC, r"^\| alt \| \*\*-\d\.\d+\*\* \| (-\d\.\d+) \|", 1),
    ("rc_alt_pv", RC, r"^\| alt \| [^\n]* \| (-\d\.\d+ / -\d\.\d+) \|$", 1),
    ("rc_need", RC, r"Reaching -0\.10 needs V = (\d+\.\d / \d+\.\d) km/s at 9\.9 kpc", 1),
    ("rc_lit", RC, r"face-on than the literature (\d+ \+- \d+),", 1),
    ("rc_flux", RC, r"^\| flux \(Jy km/s\) \| [^|]* \| \*\*(\d\.\d+)\*\* \(ALFALFA", 1),
    ("rc_ratio", RC, r"\(ALFALFA 0\.96: ratio (\d\.\d+)\)", 1),
    ("rc_beam", RC, r"Beam (\d+\.\d x \d+\.\d) arcsec", 1),
    ("rc_nbeam", RC, r"so ~(\d\.\d) beams\)", 1),
    ("d7_words", D7, r"^Carl's words: \"(Use ALFALFA \d\.\d+)\"", 1),
    ("d7_ref", D7, r"the ALFALFA single-dish flux of AGC 114905, (\d\.\d+) Jy km/s", 1),
    ("d7_tol", D7, r"with the frozen (\d+ %) tolerance", 1),
    # the closed escapes
    ("bias_word", GB, r"^\*\*Lane word: (STANDS) \(canonical\), STANDS \(alt\)\.\*\*", 1),
    ("bias_max", GB, r"It is worth at most \*\*(\+\d\.\d+) dex\*\*", 1),
    ("bias_edge", GB, r"the 105's own edge-on fifth \(b/a < 0\.5, median i 78 deg\) \| \*\*(" + CI + r")\*\*", 1),
    ("bias_sparc", GB, r"^\| SPARC at i >= 60, the same chain \(method control\) \| \*\*(\+\d\.\d+)\*\* \(n \d+\)", 1),
    ("disp_word", GD, r"^\*\*Lane word: (NO-GO) \(canonical\), NO-GO \(alt\)\.\*\*", 1),
    ("disp_max_can", GD, r"correction for the 105 HUDs is \*\*(\+\d\.\d+) dex \(canonical\)", 1),
    ("disp_max_alt", GD, r"\*\*\+\d\.\d+ dex \(canonical\) / (\+\d\.\d+) dex \(alt\)\*\*", 1),
    ("disp_share", GD, r"i\.e\. \*\*(\d+\.\d % / \d+\.\d %)\*\* of the", 1),
    ("key_word", GK, r"^\*\*Lane word: (NO-GO) \(canonical\), NO-GO \(alt\)\.\*\*", 1),
    ("key_step", GK, r"keeps all four SPARC medians only as a step of width \*\*(\d\.\d+) dex\*\*", 1),
    ("key_rows", GK, r"and then displaces \*\*(\d+ of \d+)\*\* SPARC rows by >0\.10 dex", 1),
    ("key_disp", GK, r"and then displaces \*\*\d+ of \d+\*\* SPARC rows by >(\d\.\d+) dex", 1),
    ("bpl_word", BPL, r"^\*\*Word \(frozen\): (CONSTRUCTION ARTEFACT)\.\*\*", 1),
    ("bpl_sparc", BPL, r"sits at a median \*\*(\d\.\d+) RHI\*\*", 1),
    ("bpl_best", BPL, r"The best HUD median with the SPARC words held is\s+(-\d\.\d+ to -\d\.\d+), against", 1),
    ("smrs_word", SMRS, r"\*\*G10c (FAILS) under the symmetric convention on both footings:\*\*", 1),
    ("smrs_feas", SMRS, r"on both footings:\*\* (\d+) feasible settings", 1),
    ("efe_can", EFE, r"same environment\*\*: \*\*(-\d\.\d+ \[-\d\.\d+,-\d\.\d+\])\*\* over 100 rows each", 1),
    ("efe_alt", EFE, r"over 100 rows each, canonical \((-\d\.\d+ \[-\d\.\d+,-\d\.\d+\]),\s+alt\)", 1),
    ("efe_why", EFE, r"(That separation cannot be environmental, because both classes are field galaxies with the same committed g_ext)\.", 1),
    ("srf_can", SRF, r"graded with the faithful PD1 refit, (\d+) \(canonical\) and \d+ \(alt\) distinct", 1),
    ("srf_alt", SRF, r"graded with the faithful PD1 refit, \d+ \(canonical\) and (\d+) \(alt\) distinct", 1),
    ("srf_red", SRF, r"\*\*None of them is a law\. The red team leaves (0 / 0)\.\*\*", 1),
    ("hld_can", HLD, r"survivors, (\d+) and \d+ pass every hold-out set they can be tested on", 1),
    ("hld_alt", HLD, r"survivors, \d+ and (\d+) pass every hold-out set they can be tested on", 1),
    ("l1_word", L1, r"^\*\*(NO MEMBER BEATS FORM B) / NO MEMBER BEATS FORM B\*\* \(canonical / alt\)\.", 1),
    ("l1_ytab", L1, r"where its own field is y ~ (\d\.\d+)\. At the radius", 1),
    ("l1_yraw", L1, r"the same 91 HUDs sit at \*\*y ~ (\d\.\d+)\*\* \(alt", 1),
    ("l1_ysparc", L1, r"SPARC's outermost\s+rows reach down to y = (\d\.\d+)\)", 1),
    ("l2_word", L2, r"^\*\*(NO MEMBER BEATS FORM B) / NO MEMBER BEATS FORM B\*\* \(canonical / alt\)\. Every control", 1),
    ("l2_auc", L2, r"The pair V4 x V7 has AUC (\d\.\d+) for the HUDs", 1),
    ("l2_auc_tot", L2, r"the pair\s+fails: AUC (\d\.\d+), \d+ % of SPARC leaking", 1),
    ("l2_leak_tot", L2, r"the pair\s+fails: AUC \d\.\d+, (\d+ %) of SPARC leaking", 1),
    ("l2_raw_lcdm", L2, r"^\| raw HUDs \(91\) \| (-\d\.\d+ to -\d\.\d+) dex, \*\*FAILS LOW\*\* in all 8", 1),
    ("l2_raw_newton", L2, r"^\| raw HUDs \(91\) \| [^|]* \| [^|]* \| (\+\d\.\d+) \(\d+ of 91 below it\) \|", 1),
    ("l2_raw_below", L2, r"^\| raw HUDs \(91\) \| [^|]* \| [^|]* \| \+\d\.\d+ \((\d+) of 91 below it\) \|", 1),
    ("l2_agc_band", L2, r"band is (\d+-\d+ to \d+-\d+) km/s across the 8 combinations", 1),
    ("l2_agc_word", L2, r"lies \*\*outside every band: (LCDM does NOT ALLOW it)\*\*", 1),
    ("l2_vbar", L2, r"V_bar alone is (\d+\.\d) km/s, already above the measured", 1),
    ("l2_newt", L2, r"sits below baryons-only Newton \((-\d\.\d+) dex\)", 1),
    ("ori_word", ORI, r"^\*\*Verdict: (PARTIAL / PARTIAL)\*\* \(canonical / alt\) in substance", 1),
    ("ori_letter", ORI, r"By the letter the word is (NOT EVALUABLE), because", 1),
    ("ori_t1", ORI, r"lifts the HUD deficit from -0\.51 / -0\.55 to \*\*(-\d\.\d+ / -\d\.\d+)\*\*", 1),
    ("ori_mix", ORI, r"the orientation-free deficit is \*\*about (-\d\.\d+ / -\d\.\d+)\*\* \(range", 1),
    ("ori_range", ORI, r"\*\*about -\d\.\d+ / -\d\.\d+\*\* \(range (-\d\.\d+ to -\d\.\d+)\)\.", 1),
    ("ori_disc", ORI, r"deepens the deficit slightly \((-\d\.\d+ / -\d\.\d+)\), the wrong way", 1),
    ("ori_rise", ORI, r"The closest is the rising-curve bracket, (-\d\.\d+ / -\d\.\d+)\.", 1),
    ("ori_indep", ORI, r"^\| \*\*HI tilt independent of optical\*\* \(flux weight only\) \| \*\*(-\d\.\d+)\*\* \|", 1),
    ("ori_lcdm", ORI, r"^\| orientation-free, aligned \| \*\*(-\d\.\d+ to -\d\.\d+)\*\*", 1),
    ("ori_lcdm_mix", ORI, r"With the about 50 % aligned mixture\s+it would sit near (-\d\.\d+ to -\d\.\d+)\.", 1),
    # what would decide it
    ("prx_count", PRX, r"for HUDs of the 105, at least (\d+) objects, plus AGC 114905", 1),
    ("prx_line", PRX, r"Line (-\d\.\d+) on the 105-HUD upper 95 % end, and the same line on", 1),
    ("prx_pass_rule", PRX, r"\*\*\(c\) Outcome to words\.\*\* (G10c PASSES only if both the HUD median and AGC 114905 reach the line)\.", 1),
    ("adopt_words", ADOPT, r"\*\*Carl's answer, typed verbatim:\*\* \"(Yes, adopt it)\"", 1),
    ("frd_date", FRDS, r"^Sealed (\d{4}-\d\d-\d\d), before any FRIDA rotation curve is public", 1),
    ("frd_n", PRXA, r"sealed form B's rotation-curve prediction for the (\d+) FRIDA HI-rich UDGs", 1),
    # data acknowledgements (CLN1 v3.2, copied verbatim from each provider's page on 2026-12-09)
    ("nrao_ack", DACK, r"^NRAO STATEMENT: (.+)$", 1),
    ("nrao_proj", DACK, r"public VLA project (\d\dA-\d{3});", 1),
    ("leg_ack", DACK, r"^LEGACY SURVEYS STATEMENT: (.+)$", 1),
    ("ned_ack", DACK, r"^NED STATEMENT: (.+)$", 1),
    ("alf_title", DACK, r"^ALFALFA CATALOGUE TITLE: (.+)$", 1),
    ("sparc_ask", DACK, r"^SPARC INSTRUCTION: (.+)$", 1),
    ("dust_src", DACK, r"^IRSA DUST SOURCES: (.+)$", 1),
]
LINEWISE = {"nrao_ack", "leg_ack", "ned_ack", "alf_title", "sparc_ask", "dust_src"}   # one line, read as is

JS = [  # (key, path, json path, format)
    ("S_can", SMRSJ, ["central", "canonical|SYM primary: HUD raw W16, SPARC scaled", "best105"], ".3f"),
    ("S_alt", SMRSJ, ["central", "alt|SYM primary: HUD raw W16, SPARC scaled", "best105"], ".3f"),
    ("hip_doi", HIPR, ["doi"], None),
    ("hip_sub", HIPF, ["facts", "sub_n", "value"], None),
    ("hip_res", HIPF, ["facts", "n_reserve", "value"], None),
    ("hip_frz", HIPF, ["pin"], None),
    ("hip_title", HIPM, ["metadata", "title"], None),
]


def show(pin, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True)
    if r.returncode: sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


def clean(s):
    return re.sub(r"\s+", " ", s.replace("**", "").replace("`", "")).strip()


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else open(os.path.join(HERE, "HUDN1_pin.txt")).read().split()[0]
    F = {}; cache = {}
    def text(p):
        if p not in cache: cache[p] = show(pin, p)
        return cache[p]
    def put(k, v, src, how, spec=None):
        if k in F: sys.exit(f"duplicate fact {k}")
        F[k] = {"value": v, "source": src, "read": how}
        if spec: F[k]["fmt"] = spec
    for k, path, rx, n in RX:
        if k not in LINEWISE: rx = rx.replace(" ", r"\s+")
        ms = list(re.finditer(rx, text(path), re.M))
        if len(ms) != n: sys.exit(f"fact {k}: {len(ms)} matches of {rx!r} in {path} at {pin} (want {n})")
        put(k, clean(ms[0].group(1)), path, ["regex", rx])
    for k, path, jp, spec in JS:
        v = json.loads(text(path))
        for p in jp: v = v[p]
        put(k, v, path, ["json"] + jp, spec)
    meta = json.loads(show(pin, META))
    put("creator", meta["metadata"]["creators"][0]["name"], META, ["json", "metadata", "creators", 0, "name"])
    put("affil", meta["metadata"]["creators"][0]["affiliation"], META, ["json", "metadata", "creators", 0, "affiliation"])
    json.dump({"pin": pin, "facts": F}, open(os.path.join(HERE, "HUDN1_facts.json"), "w"), indent=1, sort_keys=True)
    print(f"{len(F)} facts read at {pin}")


if __name__ == "__main__":
    main()
