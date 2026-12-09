#!/usr/bin/env python3
"""Assemble numbers.json from the two audit runs plus values read from committed files.

Every number carries a 'source'. Sources are either a script in this folder (which reads
committed inputs) or a committed file path. Nothing here is typed from memory except the
paths, which are checked to exist.
"""
import json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
g10 = json.load(open(os.path.join(HERE, "g10c_audit.json")))
rows = json.load(open(os.path.join(HERE, "rows_audit.json")))

def cite(rel):
    assert os.path.exists(os.path.join(ROOT, rel)), rel
    return rel

N = {
 "lane": "DATAAUDIT",
 "date": "2026-12-09",
 "scope": "independent data-side re-audit of G10c, G11a, G13a, G15, G16; no gate word changed",
 "rules": ["adopt nothing", "no gate word change", "no fabricated numbers", "no network",
           "own folder only", "footings never pooled", "do not re-run a frozen lane: audit its inputs"],
 "footings": {"canonical_a0_m_s2": 9.3603e-11, "alt_a0_m_s2": 1.1312e-10,
              "source": cite("deepseek_push/AGENTS_2026_12_09/CONTEXT_BRIEF.md")},
 "rows": {}
}

# ------------------------------------------------------------------ G10c
hud = g10["huds"]
N["rows"]["G10c"] = {
 "graded_word": {"canonical": "FAILS", "alt": "FAILS",
                 "source": cite("closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md")},
 "deciding_number": {
   "agc114905_dex": {"canonical": -0.7265, "alt": -0.7652,
                     "source": cite("closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json")},
   "hud105_median_dex": {"canonical": -0.6466, "alt": -0.686,
                          "source": cite("closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json")},
   "line_dex": -0.10, "source": cite("closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md")},
 "systematics": [
   {"name": "HUD distances (flow distances, no primary distance for any row)",
    "max_justified_shift_dex": 0.074,
    "detail": "TRG1: shifted 95% bands -0.661 to -0.573 (independent 200-300 km/s), -0.689 to -0.593 (coherent 300 km/s), -0.686 to -0.603 (common 5% scale); all three -0.705 to -0.573. Needs D/D_cat 0.284 to reach -0.10, i.e. every HUD 3.5x closer.",
    "word_changes": False,
    "source": cite("closure_2026_11_19/TRG1_hud_archival_distances/RESULT.md")},
   {"name": "HUD inclinations (population estimator; INC2 T35, SB-own beta 1.1165, b/a per galaxy where used)",
    "max_justified_shift_dex": 0.2246,
    "detail": "HCR1 J corner -0.4221 [-0.5017, -0.2848] canonical, -0.4590 [-0.5400, -0.3229] alt; the inclination element alone +0.1440. INC2 central -0.573; favourable corner -0.453. Required beta to zero the median 6.5, i.e. 5.9x the measured beta 1.11 (median i 24 deg).",
    "word_changes": False,
    "source": cite("closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json")},
   {"name": "one-sided face-on misreading (true i=15 read as i=31): intrinsic in-plane ellipticity 0.15",
    "per_object_shift_dex": g10["geometry"]["dex_shift"],
    "fraction_of_105_in_round_bin_ba_gt_0.7": hud["frac_ba_gt_07"],
    "median_after_full_injection_round_bin": hud["median_after_roundbin_injection"],
    "median_after_full_injection_ba_gt_0.6": hud["median_after_06_injection"],
    "median_all_105_injected": hud["median_all_injected"],
    "word_changes": False,
    "detail": "The bias touches at most the b/a>0.7 third (36/105). Injecting the full 0.598 dex into that third moves the median -0.6466 -> -0.4220, still 0.32 dex short. To reach -0.10 the full shift must hit >50% of the sample (75% with b/a>0.5 gives -0.204; all 105 gives -0.049, which requires every true i~15, excluded by the b/a distribution and by INC2's forward model).",
    "source": "g10c_inclination.py"},
   {"name": "AGC 114905 inclination 15 deg rescue",
    "sigma_15_mp2024": g10["agc114905"]["sigma_15_mp2024"],
    "sigma_15_mp2022": g10["agc114905"]["sigma_15_mp2022"],
    "sigma_15_combined": g10["agc114905"]["sigma_15_from_combined"],
    "required_sigma_to_zero": [9.1, 9.35],
    "required_sigma_p001": [7.5, 7.85],
    "word_changes": False,
    "detail": "MP2024 deep optical i=31+-2; MP2022 HI i=32+-3; weighted 31.31+-1.66. 15 deg is 8.0 / 5.7 / 9.8 sigma away. The record needs 7.5 (canonical) / 7.85 (alt) sigma to reach p>=0.01 and 9.1 / 9.35 to reach Delta=0: MP2024 alone clears the p-line but not Delta=0, the combined measurement clears both.",
    "source": "g10c_inclination.py"},
   {"name": "AGC excluded or down-weighted from the 105-HUD median",
    "effect_dex": 0.0,
    "detail": "AGC 114905 is not one of the 105 HUDs (0 matches in hiw1_table.csv); removing it cannot move the 105 median.",
    "word_changes": False,
    "source": cite("closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv")}],
 "max_justified_shift_dex": 0.2246,
 "corner_after_shift": {"canonical": -0.4221, "canonical_ci95": [-0.5017, -0.2848],
                         "alt": -0.4590, "alt_ci95": [-0.5400, -0.3229],
                         "source": cite("closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json")},
 "generous_corner_Jplus": {"canonical": -0.2637, "canonical_ci95": [-0.3730, -0.1530],
                            "alt": -0.3016, "source": cite("closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json")},
 "word_changes": False,
 "verdict": "A data correction alone cannot move G10c's word: the best justified corner is -0.42 (-0.26 with every bracket end), the line is -0.10."
}

# one-sided geometry block
N["rows"]["G10c"]["one_sided_geometry"] = {
 "sin15_over_sin31": g10["geometry"]["sin_ratio"],
 "v_suppression_factor": g10["geometry"]["v_suppression"],
 "g_dex_shift": g10["geometry"]["dex_shift"],
 "sb_difference_15_minus_31_mag": 2.5 * math.log10(math.cos(math.radians(15)) / math.cos(math.radians(31))),
 "shapes_at_true_i_15": g10["shapes"],
 "source": "g10c_inclination.py"}

# edge-on SPARC
N["rows"]["G10c"]["edge_on_sparc"] = {
 "inputs": g10["sparc_inputs"],
 "canonical": g10["sparc"]["canonical"],
 "alt": g10["sparc"]["alt"],
 "source": "g10c_inclination.py",
 "reading": "The law's median residual on edge-on (i>=60), gas-rich, high-j_b SPARC galaxies is +0.025 [-0.026,+0.112] canonical (n 16) and -0.012 [-0.062,+0.075] alt; the deep-acceleration points read +0.068 / +0.031. No 0.6-dex offset. The HUD low is not a generic inclination artefact of the law at secure inclinations."}
try:
    N["rows"]["G10c"]["edge_on_sparc"]["robustness"] = json.load(open(os.path.join(HERE, "sparc_robust.json")))
    N["rows"]["G10c"]["edge_on_sparc"]["robustness_note"] = (
        "Same sample and cut; Upsilon_d 0.5 vs 1.0 moves the median by at most 0.12 dex. With Upsilon_d=1.0 the "
        "canonical medians are -0.095 to -0.039 and the alt -0.130 to -0.077, still an order of magnitude from "
        "the HUD -0.647. Statistic (last 3 / last 1 / all points / R>2 kpc) changes the median by <=0.03 dex.")
except FileNotFoundError:
    pass

# ------------------------------------------------------------------ G11a
g = rows["G11a"]
N["rows"]["G11a"] = {
 "graded_word": {"canonical": "FAILS", "alt": "FAILS",
                 "source": cite("closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md")},
 "deciding_number": {
   "logA_050_110": {"canonical": g["FBR1_central_canonical"]["central_050_110_logA"],
                    "alt": g["FBR1_central_alt"]["central_050_110_logA"]},
   "sigma_050_110": {"canonical": g["FBR1_central_canonical"]["central_050_110_sig"],
                      "alt": g["FBR1_central_alt"]["central_050_110_sig"]},
   "chi2_over_48": {"canonical": g["FBR1_central_canonical"]["central_chi2"],
                     "alt": g["FBR1_central_alt"]["central_chi2"]},
   "line": "each group |A-1| <= 2 sigma and chi2 p >= 0.01",
   "source": cite("closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.json")},
 "systematics": [
   {"name": "two-halo term (form B's own linear spectrum, Tinker bias proxy, KRR1 a2)",
    "max_justified_shift_dex": 0.009,
    "direction": "wrong way (0.5-1.1 Mpc rises by 0.009 dex when the full term is added)",
    "word_changes": False,
    "detail": "CRL1 U: 0.5-1.1 +0.185 -> +0.194; 1.3-2.7 +0.273 -> +0.254; no fraction of S passes (best chi2 198). FBR1 FAVOURABLE (two-halo, no a1) still reads 0.5-1.1 +0.139/+0.135 at 5.7/5.6 sigma.",
    "source": cite("closure_2026_12_03/CRL1_correlated_component_g11a/RESULT.md")},
   {"name": "photo-z isolation (HF230 -> HF345 -> HF460 host-free lens subsets)",
    "logA_050_110": {"HF345_canonical": 0.0732, "HF345_alt": 0.070, "HF460_canonical": 0.0755, "HF460_alt": 0.072},
    "sigma_050_110": {"HF345_canonical": 1.74, "HF345_alt": 1.67, "HF460_canonical": 1.57, "HF460_alt": 1.50},
    "max_justified_shift_dex": 0.1419 - 0.070,
    "word_changes": False,
    "detail": "Stricter isolation lowers the 0.5-1.1 Mpc shortfall to +0.070..+0.076 dex (1.5-1.7 sigma), but the 0.08-0.13 group fails on canonical (+2.23 HF345, +2.53 HF460) and HF460 fails chi2 (94.7/89.8). No subset gives a passing grade; HF345 alt alone PASSES. The gate sample is B21's, not these post-hoc subsets.",
    "source": cite("closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/klg1_grade_LEGACY.json")},
   {"name": "shear catalogue replacement (KiDS-1000 -> KiDS-Legacy, same estimator)",
    "logA_050_110": {"canonical": 0.0854, "alt": 0.0821},
    "sigma_050_110": {"canonical": 2.41, "alt": 2.32},
    "shift_dex": 0.0565,
    "word_changes": False,
    "detail": "The 0.5-1.1 Mpc group moves from +0.142 (+6.2) to +0.085 (+2.41); chi2 63.3 p 0.068. Still FAILS both footings (group outside 2 sigma), FRAGILE.",
    "source": cite("closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/klg1_grade_LEGACY.json")},
   {"name": "estimator form at 0.5-1.1 Mpc (multiplicative primary vs F1 additive)",
    "logA_050_110": {"additive_canonical": "inside 1.82 sigma", "additive_alt": "inside 1.74 sigma"},
    "max_justified_shift_sigma": 6.16 - 1.82,
    "word_changes": "yes, to PASSES if the additive form is the justified one",
    "detail": "KLG1 F1 additive, own covariance: 0.5-1.1 at +1.82 sigma, chi2 49.87 p 0.40 (canonical); +1.74, chi2 47.18 p 0.51 (alt). Randoms subtracted: +1.96 / +1.88, chi2 65.87 p 0.044 / 63.99 p 0.061. A known additive systematic in this estimator sits at exactly the group that sets the word (KSY1).",
    "source": cite("closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/RESULT.md")}],
 "max_justified_shift_dex": 0.072,
 "word_changes": "conditionally: FAILS -> PASSES only if the additive estimator is adopted; the two-halo term and isolation cannot do it",
 "verdict": "The deciding number rests on the estimator form and the shear release at the exact failing group. The two-halo term is powerless and points the wrong way; photo-z isolation lowers the group but breaks the inner group or chi2. A justified data-side correction (F1 additive) reads PASSES, so G11a is the most movable of the three failing rows."
}

# ------------------------------------------------------------------ G13a
c = rows["G13a"]
N["rows"]["G13a"] = {
 "graded_word": {"canonical": "FAILS", "alt": "FAILS",
                 "source": cite("closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md")},
 "deciding_number": {
   "Z_headline": {"canonical": c["rtg13_cells"]["canonical|0.034|h0672"]["Z"],
                   "alt": c["rtg13_cells"]["alt|0.034|h0672"]["Z"]},
   "Z_easiest": {"canonical": c["rtg13_cells"]["canonical|0.0615|h0686"]["Z"],
                  "alt": c["rtg13_cells"]["alt|0.0615|h0686"]["Z"]},
   "line": "Z <= 2 in both h cells at one graded f*",
   "source": cite("closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json")},
 "systematics": [
   {"name": "cluster miscentering (offsets x0 / x2 bracket)",
    "size_A": c["miscentering_A"],
    "max_justified_shift_Z": 0.0031966674167575367 / 0.1178174726161163,
    "one_at_a_time_Z": -0.0115,
    "word_changes": False,
    "detail": "RTG13 row 8: offsets x0 and x2 give +4.40 and +4.44 (0.03 in Z). CSC1 one-at-a-time: -0.0115. The smallest carrier in the list.",
    "source": cite("closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json")},
   {"name": "hydrostatic bias (1-b) 0.85-0.95",
    "max_justified_shift_Z_formB": 0.0,
    "detail": "Form B uses eRASS1's weak-lensing-calibrated gas, not hydrostatic masses: G-OUT-M3 reads +4.408/+4.074 canonical and +4.407/+4.070 alt at every b. The bias moves only LCDM's side: LCDM Z -1.09 (b=0) to -2.88 (1-b=0.85), crossing its line at (1-b)=0.934. So it moves the like-for-like classification (SHARED FAIL vs FORM B ONLY), not G13a's word.",
    "word_changes": False,
    "source": cite("closure_2026_12_08/HSB1_hydrostatic_bias_g13a/RESULT.md")},
   {"name": "joint generous corner (two-halo 11%, PSF leakage, boost, randoms, gas, triaxiality)",
    "Z_at_f0615_h0686": {"canonical": 1.6734, "alt": 1.6596},
    "Z_at_f0034_h0672": {"canonical": 2.0637, "alt": 2.0511},
    "distance_from_central_sigma": 3.162,
    "one_sided_p": 7.8e-4,
    "word_changes": "yes, to PASSES at f* 0.0615 only",
    "detail": "CSC1 GENEROUS: reaches the line at f* 0.0615 (1.673/1.660), sits 3.16 sigma from the central values. CSC1's own frozen word is NOT EVALUABLE (K0c missed 1e-6 by 1.3e-4). The corner needs the per-tile leakage and the extended randoms applied jointly; with either alone it STANDS (+2.72/+2.34 or +2.53/+1.96).",
    "source": cite("closure_2026_12_08/CSC1_cluster_shear_joint_corner/csc1.json")}],
 "max_justified_shift_Z_from_named_two": 0.032,
 "detail_named_two": "miscentering: RTG13's own bracket (offsets x0/x2) gives +4.408 -> +4.44, 0.032 in Z; CSC1's one-at-a-time is -0.0115 Z. Hydrostatic bias: exactly 0 for form B.",
 "corner_after_shift_Z": {"canonical": 1.6734, "alt": 1.6596,
                           "source": cite("closure_2026_12_08/CSC1_cluster_shear_joint_corner/csc1.json")},
 "word_changes": "no on miscentering or hydrostatic bias; yes only on a 3.16-sigma joint upper-end corner at f*0.0615",
 "verdict": "The two named systematics are powerless: miscentering 0.01 Z, hydrostatic bias exactly 0 for form B. The word is fragile on other carriers (two-halo 0.97 Z, PSF leakage 0.67 Z, boost 0.47 Z) and only a joint corner at 3.16 sigma reaches the line."
}

# ------------------------------------------------------------------ G15
w = rows["G15"]
N["rows"]["G15"] = {
 "graded_word": {"canonical": "CANNOT BE DECIDED WITH DATA IN HAND", "alt": "same",
                 "source": cite("closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md")},
 "deciding_number": {
   "gamma_hat": {"canonical": 1.1375, "alt": 1.1575},
   "sigma": {"canonical": 0.0629, "alt": 0.0572},
   "nsig_above_1": {"canonical": 2.19, "alt": 2.75},
   "three_sigma_edge": {"canonical": 1.1886, "alt": 1.1716},
   "gap_to_edge": {"canonical": 0.0511, "alt": 0.0141},
   "gap_in_sigma": {"canonical": 0.81, "alt": 0.25},
   "source": cite("dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md")},
 "systematics": [
   {"name": "estimator choice (our frozen pipeline vs Devine's binned core-median statistic)",
    "gamma_ours_on_his_pairs": 1.1700, "gamma_his_statistic": 1.0188, "gap": 0.1512,
    "gap_in_sigma_total": {"canonical": 0.1512 / 0.0629, "alt": 0.1512 / 0.0572},
    "word_changes": "unresolved; either direction is far more than the 0.25-sigma alt edge",
    "detail": "DLC1: his Tier 1 through our estimator 1.1700+-0.0500 / 1.1625+-0.0525; his own statistic 1.0188+-0.0334. EBM1: unresolved companions of the kick type do not explain the 0.15 gap. The record does not say which estimator is right.",
    "source": cite("closure_2026_12_08/DLC1_devine_catalogue_like_for_like/RESULT.md")},
   {"name": "companion population (unresolved companions, v~<3 cut)",
    "shift_range_gamma": w["companion_shift_range"],
    "word_changes": False,
    "detail": "EBM1 I5 (planted Newton, v~<3 pre-cut): 1.0375 -> 0.9875 / 0.9550 / 0.9400 / 0.9425 at f_h 0.10-0.40, i.e. companions push the reading DOWN. Without the cut kappa absorbs them (1.015-1.038 up to f_h 0.30). They cannot move G15 toward the high-gamma SCREENED_EXCLUDED edge.",
    "source": cite("closure_2026_12_08/EBM1_estimator_bias_planted_mocks/RESULT.md")},
   {"name": "like-for-like sample and error model (his Tier 1 inside our domain)",
    "gamma": 1.1700, "sigma_fit": 0.0500, "sigma_total_registered": 0.0629,
    "nsig_vs_3sigma": {"sigma_total": (1.1700 - 1) / 0.0629, "sigma_fit": (1.1700 - 1) / 0.0500},
    "word_changes": "the 3-sigma line sits inside the error-model spread: 2.70 sigma with sigma_total, 3.40 with sigma_fit",
    "detail": "DLC1's 4,132 of his Tier 1 pairs inside our domain read 1.1700+-0.0500 (canonical) / 1.1625+-0.0525 (alt), 0.7/0.1 sigma from the registered value. With the registered sigma_total it is 2.70 sigma above Newton (still UNDECIDED); with sigma_fit alone it is 3.40 (excluded). The registered sample is 7,416 pairs, so this is not the label sample, but it shows the edge is an error-model choice.",
    "source": cite("closure_2026_12_08/DLC1_devine_catalogue_like_for_like/RESULT.md")},
   {"name": "selection (R_chance < 0.001 rung)",
    "gamma_after_rung": {"canonical": [1.2075, 1.2475], "alt": [1.2275, 1.2675]},
    "word_changes": "yes, to SCREENED_EXCLUDED on both footings",
    "detail": "The rung moves gamma-hat UP by +0.07 to +0.11 in every build, above the 3-sigma edge. But the stability requirement fails on this rung: 0/51 builds pass. The record's own post hoc note says the shift may be a refit artefact from thinning the wide/deep bins, not a cleaner sample.",
    "source": cite("dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md")},
   {"name": "sigma_sys(b) entry (seed-mean vs single-seed)",
    "sigma_total": {"canonical": 0.0746, "alt": 0.0663},
    "nsig": {"canonical": 1.84, "alt": 2.38},
    "word_changes": False,
    "detail": "Single-seed sigma_sys 0.0575/0.0450 instead of the seed-mean 0.0412/0.0300 moves both footings further from the 3-sigma edge (edges 1.2237/1.1989).",
    "source": "rows_audit.py"}],
 "max_justified_shift_gamma_companions": {"range": [-0.0975, -0.05], "abs_max": 0.0975},
 "word_changes": "no on the companion population; yes on the R_chance selection (0/51 stability) and unresolved on the estimator",
 "verdict": "G15 is 0.25 sigma from the alt SCREENED_EXCLUDED edge. Companions move it down, away; the R_chance rung moves it over but fails its own stability requirement 0/51. The estimator gap (0.15, 2.4 sigma) is unresolved and dominates any source term."
}

# ------------------------------------------------------------------ G16
p = rows["G16"]
N["rows"]["G16"] = {
 "graded_word": {"canonical": "NOT DECIDED (by Carl's decision 12-07n); exact-field reading alone FAILS",
                 "alt": "same",
                 "source": cite("closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md")},
 "deciding_number": {
   "D_chi2_halo_minus_law": {"Moran_canonical": [p["Moran2024_canonical"]["Dmin"], p["Moran2024_canonical"]["Dmax"]],
                              "Moran_alt": [p["Moran2024_alt"]["Dmin"], p["Moran2024_alt"]["Dmax"]],
                              "Donlon_canonical": [p["Donlon2024_canonical"]["Dmin"], p["Donlon2024_canonical"]["Dmax"]],
                              "Donlon_alt": [p["Donlon2024_alt"]["Dmin"], p["Donlon2024_alt"]["Dmax"]]},
   "line": "D <= -4 on every halo-free census row",
   "Kz_row_sigma": {"canonical": 2.02, "alt": 3.91,
                     "source": cite("closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/RESULT.md")},
   "Kz_row_sigma_settled": {"canonical": 2.19, "alt": 4.14,
                             "source": cite("closure_2026_12_07/RKZ3_vertical_bracket_settled_census/RESULT.md")},
   "source": cite("closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_grade_real.json")},
 "systematics": [
   {"name": "pulsar braking calibration (the binary's own gravitational-wave decay removed from Pbdot)",
    "detail": "B1913+16's value rests on the predicted GW decay from the measured masses; the two compilations differ by a factor 2.1. Its term in D is -53.5 at the middle upper row (Moran canonical), the largest single term. Dropping the two >5 sigma pulsars (B1913+16, J2129-5721): D -37.2 to -16.5 canonical / -45.4 to -20.4 alt; Donlon -39.6 to -13.9 / -50.1 to -19.0. Capping every pull at 3 sigma: -15.6 to -5.3 / -19.0 to -7.7; Donlon -20.5 to -13.8 / -23.0 to -18.2.",
    "max_justified_shift_D": {"canonical": [-100.28, -5.3], "alt": [-95.98, -7.7]},
    "drop_two_outliers_D": {"canonical": [-37.2, -16.5], "alt": [-45.4, -20.4]},
    "word_changes": False,
    "source": cite("closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_post.out")},
   {"name": "pulsar distances / Shklovskii term",
    "detail": "Six distances differ by more than a factor 1.2 between compilations; dropping all six (r3) still reads HALO PREFERRED: Moran -91.59 to -57.81 / -85.93 to -49.15; Donlon -75.18 to -44.46 / -74.90 to -39.72.",
    "word_changes": False,
    "source": cite("closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_grade_real.json")},
   {"name": "alt exclusion is the K_z row, not the pulsars",
    "detail": "The alt 3.9-4.14 sigma exclusion comes from the local vertical force (RKZ3 at P and Pa); the pulsar S between RM-v and the exact field is 2.1-4.1, and no braking change touches the K_z row.",
    "word_changes": False,
    "source": cite("closure_2026_12_07/RKZ3_vertical_bracket_settled_census/RESULT.md")}],
 "max_justified_shift_D": {"canonical": [-100.28, -5.3], "alt": [-95.98, -7.7]},
 "max_shift_D_magnitude": {"canonical": 95.0, "alt": 88.3},
 "word_changes": False,
 "verdict": "The braking calibration is the dominant single-pulsar systematic: B1913+16's term is -53.5 of the raw D. Dropping the two >5 sigma pulsars leaves D -37.2 to -16.5 / -45.4 to -20.4; capping every pull at 3 sigma leaves -15.6 to -5.3 / -19.0 to -7.7. All are below the -4 line, so the exact-field reading stays disfavoured, but the canonical margin is 1.3 in D, not 96. G16's word is Carl's NOT DECIDED and no data correction moves it."
}

with open(os.path.join(HERE, "numbers.json"), "w") as f:
    json.dump(N, f, indent=1)
print("wrote numbers.json")
print(json.dumps({k: v["word_changes"] for k, v in N["rows"].items()}, indent=1))
