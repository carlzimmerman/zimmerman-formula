#!/usr/bin/env python3
"""CJ1 audit: every frozen word quoted in SCORECARD.md must appear verbatim in the committed file it is cited from.

Reads cited files with `git show HEAD:<path>` (paths relative to the repository root). Text is compared after removing
markdown bold markers and collapsing whitespace, so line wraps do not matter. Also checks: each quoted word appears in
SCORECARD.md; every scorecard row has a check; the stated word counts match the table;
no home paths and no banned names in this folder's files; each file ends with the required line.
Exit 0 only if every check passes. Run: python3 -I -B cj1_audit.py
"""
import os
import re
import subprocess
import sys

ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True,
                      check=True).stdout.strip()
HERE = "closure_2026_11_13/CJ1_candidate_completion"
C14 = "closure_2026_11_14/"
C13 = "closure_2026_11_13/"
C12 = "closure_2026_11_12/"
C11 = "closure_2026_11_11/"
C10 = "closure_2026_11_10/"
C09 = "closure_2026_11_09/"
DSB2 = "closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness/"
TEX = "qwen_claude_field_theory/papers_2026/PAPER72_law_with_cold_dark_energy_counted_once_2026.tex"

# (scorecard row, committed path, quoted word)
CHECKS = [
    (1, C09 + "PD1_phantom_is_dust/RESULT.md", "PASS: rms 0.0563 (line 0.0660)"),
    (1, C13 + "JNT2_crossing_speed_joint/RESULT.md", "EQUAL TO THE LAW (0 above)"),
    (1, C13 + "JNT2R_blind_crossing_speed_joint/RESULT_BLIND.md", "175 / 175 by (a), L"),
    (2, TEX, "Solar System & pass, carried & PD1"),
    (3, "fable52_push/SHP1_cold_component_shape/RESULT.md", "THE LAW'S SHAPE ON ROTATION CURVES"),
    (4, C13 + "JNT1_regime_split_joint_on_data/RESULT.md", "NO VERDICT / JOINT COMPLETE ON POWERED ROWS [1.25, 2]"),
    (4, C13 + "JNT1R_blind_massive_spiral_regrade/RESULT_BLIND.md",
     "REFERENCE FAILS AT THE RECORD SHARE [L2 shape; L3 scatter], FRAGILE"),
    (4, C13 + "JNT1R_blind_massive_spiral_regrade/RESULT_BLIND.md", "THE LAW FITS, FRAGILE"),
    (4, C13 + "JNT1R_blind_massive_spiral_regrade/RESULT.md", "THE LAW FAILS [L2 shape], FRAGILE"),
    (5, C13 + "JNT2_crossing_speed_joint/RESULT.md", "JOINT FAILS ON G2 (coverage)"),
    (5, C13 + "JNT2R_blind_crossing_speed_joint/RESULT_BLIND.md", "JOINT FAILS ON G2 (coverage)"),
    (6, C12 + "SRJ3_reference_layout_disc_fit/RESULT.md", "NO VERDICT (no power) / NO VERDICT (no power)"),
    (6, C12 + "SRJ4_reference_layout_dark_fraction/RESULT.md", "NO VERDICT (no power) / NO VERDICT (no power)"),
    (7, C13 + "DSC1_joint_on_resolved_discs/RESULT.md", "JOINT'S STATEMENT HOLDS ON THE RESOLVED DISCS, FRAGILE"),
    (7, C13 + "DSC1_joint_on_resolved_discs/RESULT.md", "NO POWER (fewer than three discs above)"),
    (8, C13 + "DSC1_joint_on_resolved_discs/RESULT.md", "LAW FAILS BELOW, FRAGILE"),
    (7, C13 + "DSC1R_blind_resolved_discs_regrade/RESULT_BLIND.md", "NO POWER, FRAGILE"),
    (8, C13 + "DSC1R_blind_resolved_discs_regrade/RESULT_BLIND.md", "LAW HOLDS BELOW, FRAGILE"),
    (9, C13 + "ALP1_alpaka_discs_joint/RESULT.md", "NO POWER / NO POWER"),
    (9, C13 + "ALP1R_blind_alpaka_discs_joint/RESULT_BLIND.md", "NO VERDICT (TW-N and TW-D do not bite)"),
    (10, C12 + "U4L1_alma_limit_reading/RESULT.md", "NO LABEL"),
    (11, C10 + "SRH1_settled_radius_history/RESULT.md", "WINDOW EMPTY"),
    (11, C10 + "SRH1R_blind_lensing_regrade/RESULT.md", "NO VERDICT"),
    (11, C13 + "JNT2_crossing_speed_joint/RESULT.md", "cannot see f (SRH1R)"),
    (12, C09 + "KO2_kids_own_field_by_type/RESULT.md", "NO VERDICT for late types and NO VERDICT for early types"),
    (13, "fable52_push/ONE1_counted_once/RESULT.md", "KiDS host-free: PASSES / PASSES"),
    (14, C09 + "RB1_form_b_hot_systems/RESULT.md", "NOT FALSIFIED (ONE-SIDED)"),
    (14, C10 + "XCV1_xcop_nonhydrostatic_mass/RESULT.md", "NO VERDICT"),
    (14, C13 + "JNT2_crossing_speed_joint/RESULT.md", "TRIVIAL (all 7 above)"),
    (15, C09 + "PD1_phantom_is_dust/RESULT.md", "FAIL +0.16"),
    (15, C09 + "RB1_form_b_hot_systems/RESULT.md", "the two-sided amount gate stays FAIL as PD1 graded it"),
    (15, C09 + "RB1_form_b_hot_systems/RESULT.md", "1.095 [0.885, 1.259]"),
    (15, C09 + "RB1_form_b_hot_systems/RESULT.md", "above 1 beyond its errors"),
    (15, C14 + "RB1R_blind_xcop_amount/RESULT_BLIND.md", "AMOUNT CONSISTENT ON BOTH SIDES"),
    (15, C10 + "XCV1_xcop_nonhydrostatic_mass/RESULT.md", "AT THE CEILING"),
    (15, C09 + "PD1_phantom_is_dust/RESULT.md", "X-COP PASSES on both footings (+0.019 / +0.010"),
    (16, C09 + "RB1_form_b_hot_systems/RESULT.md", "NO VERDICT under the frozen KA-2"),
    (16, C12 + "SRJ1_settled_joint_clusters/RESULT.md", "JOINT FAILS ON CLUSTERS, FRAGILE (R500 aperture)"),
    (17, C13 + "JNT2_crossing_speed_joint/RESULT.md", "law in 19 / 20"),
    (17, C13 + "JNT2R_blind_crossing_speed_joint/RESULT_BLIND.md", "groups q at R500 (NO POWER)"),
    (18, C12 + "GO2_group_outskirts_desi_groups/RESULT.md", "NOT EVALUABLE [r_ta NOT REACHED]"),
    (18, C10 + "GO1_group_outskirts/RESULT.md", "NOT EVALUABLE"),
    (19, C09 + "RB1_form_b_hot_systems/RESULT.md", "CONSISTENT [STRIPPING-DEPENDENT]"),
    (20, TEX, "FAIL, about 3$\\sigma$ with systematics"),
    (20, "rebuild_2026_10_22/ZN4_cluster_resolution/README.md", "X-COP ONLY"),
    (20, "rebuild_2026_10_22/FR1_fair_share_retention/README.md", "NOT RETENTION"),
    (21, C10 + "FRZ1_forest_redistribution_at_z/RESULT.md", "FOREST ROW FAILS"),
    (21, C10 + "FZS1_forest_settled_radius/RESULT.md", "FOREST ROW FAILS, FRAGILE"),
    (21, C13 + "JNT2_crossing_speed_joint/RESULT.md", "TRIVIAL to f 2"),
    (21, C13 + "JNT2R_blind_crossing_speed_joint/RESULT_BLIND.md", "17.6 / 29.2 FAIL"),
    (22, C13 + "FRZ4_forest_flux_graded/RESULT.md", "FOREST ROW FAILS AT FLUX LEVEL"),
    (22, C13 + "FRZ4_forest_flux_graded/RESULT.md", "NO VERDICT (known answer e fails)"),
    (22, C12 + "SRF1_settled_radius_flux_window/RESULT.md", "NO VERDICT / NO VERDICT (canonical / alt)"),
    (22, C12 + "SRF1R_blind_settled_radius_flux_window/RESULT_BLIND.md", "As frozen: NO VERDICT / NO VERDICT"),
    (23, C09 + "CO1_form_b_cosmology_computed/RESULT.md", "ROWS HOLD / ROWS HOLD"),
    (23, C09 + "CO1_form_b_cosmology_computed/RESULT.md", "NO VERDICT / NO VERDICT"),
    (24, C10 + "HLF1_own_halo_list_forest/RESULT.md", "NO VERDICT / NO VERDICT (canonical / alt)"),
    (25, C09 + "CO2_form_b_amplitude_pinned/RESULT.md", "AMPLITUDE EXCLUDED BY RAW KiDS AT 3 SIGMA"),
    (25, C10 + "KL1_lensing_amplitude_survey_assumptions/RESULT.md", "As frozen: NO VERDICT / NO VERDICT."),
    (25, C10 + "BX1_fixed_amplitude_reference/RESULT.md", "NO VERDICT (canonical) / NO VERDICT (alt)"),
    (25, C12 + "LWB1R_blind_lensing_regrade/RESULT_BLIND.md", "AMPLITUDE CONSISTENT, FRAGILE"),
    (26, C12 + "AZ2_flat_a0_lya_ap/RESULT.md", "As frozen: NO VERDICT / NO VERDICT"),
    (26, C12 + "AZ2R_blind_flat_a0_regrade/RESULT_BLIND.md", "FLAT HOLDS / EXPANSION-MODEL DEPENDENT"),
    (27, C12 + "RAW1_halo_stars_direct/RESULT.md", "FAILS HOT, FRAGILE"),
    (27, C13 + "MWT1_hot_bin_assumptions/RESULT.md", "FAIL DEPENDS ON AN ASSUMPTION THE DATA CANNOT TEST"),
    (27, C13 + "MWT2_hot_bin_structure/RESULT.md", "NO POWER"),
    (27, C12 + "HOT1_hot_bin_localisation/RESULT.md", "CLUMPED"),
    (27, C12 + "LMC1_lmc_pull_on_halo_stars/RESULT.md", "NO LABEL"),
    (29, C12 + "NMB1_nimble_curves_vs_line/RESULT.md", "PASSES"),
    (29, C12 + "NIM2_curves_three_radii/RESULT.md", "FAILS LOW"),
    (29, C12 + "RG1_independent_regrade/RESULT.md", "REPRODUCED"),
    (30, C12 + "PLT1_outer_mass_vs_literature/RESULT.md", "PASSES, FRAGILE"),
    (30, C12 + "SAT1_satellite_directions/RESULT.md", "ANISOTROPY LOWERS IT, NOT ENOUGH"),
    (30, C12 + "EFC1_external_field_convention/RESULT.md", "CONVENTION-DEPENDENT"),
    (22, C13 + "FRZ5_forest_nuisance_refit/RESULT.md", "NO VERDICT (a twin does not bite)"),
    (22, C13 + "FRZ5_forest_nuisance_refit/RESULT.md", "FOREST ROW FAILS AFTER REFIT"),
    (22, C13 + "FRZ6_forest_flux_candidate_graded/RESULT.md", "FOREST ROW HOLDS AT FLUX LEVEL"),
    (22, C13 + "FRZ6_forest_flux_candidate_graded/RESULT.md", "FOREST ROW HOLDS AT FLUX LEVEL, FRAGILE (lambda_P x 0.5)"),
    (22, C13 + "FRZ6R_blind_forest_flux_candidate/RESULT_BLIND.md", "As frozen: NO VERDICT for every case on both footings."),
    (22, C14 + "GAS1_forest_gas_parameters_sourced/READING.md", "Attribution of 91.4 and 138.6 comoving kpc: right."),
    (22, C14 + "GAS2_gas_tables_read_by_eye/PLACEMENTS.md", "No placement level changes."),
    (22, C14 + "ABS1_forest_reference_absolute_fit/RESULT.md", "DOES NOT FIT"),
    (22, C14 + "ABS1_forest_reference_absolute_fit/RESULT.md", "GATE MOVES"),
    (22, C14 + "DBL1_desi_p1d_blinding_flag/READING.md", "UNBLINDED: ESTABLISHED"),
    (24, C13 + "WLJ1_power_and_lensing_amplitude_with_split/RESULT.md", "ROW HOLDS WITH THE SPLIT"),
    (25, C13 + "WLJ1_power_and_lensing_amplitude_with_split/RESULT.md", "row 25 is NO VERDICT on both footings at every f"),
    (24, C14 + "WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md", "ROW HOLDS WITH THE EXACT JUNCTION"),
    (24, C14 + "WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md", "NOT RESOLVED (the word depends on the radius)"),
    (25, C14 + "WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md", "the exact junction WORSENS it, on both footings"),
    (25, C14 + "WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md", "ROW FAILS WITH THE EXACT JUNCTION"),
    (44, C13 + "FWN1_forest_flux_split_f_ceiling/RESULT.md", "FOREST ROW FAILS AT FLUX LEVEL"),
    (44, C14 + "FWN1R_blind_split_f_ceiling/RESULT_BLIND.md", "FOREST ROW FAILS AT FLUX LEVEL"),
    (44, C14 + "FWN1R_blind_split_f_ceiling/RESULT_BLIND.md", "FOREST ROW FAILS AT FLUX LEVEL, FRAGILE (lambda_P x 2; gamma 1.2)"),
    (44, C14 + "FWN1R_blind_split_f_ceiling/RESULT_BLIND.md", "FOREST ROW FAILS AT FLUX LEVEL, FRAGILE (lambda_P x 2)"),
    (44, C14 + "FWN2_forest_flux_split_f4/RESULT.md", "f = 4 NOT RESOLVED"),
    (44, C14 + "FWN2_forest_flux_split_f4/RESULT.md", "NO VERDICT (unresolved at 12 seeds: D 4.34, SE 1.1)"),
    (44, C14 + "FWN2_forest_flux_split_f4/RESULT.md", "FOREST ROW HOLDS AT FLUX LEVEL, FRAGILE (lam_x0.5; gam_1.6)"),
    (44, C14 + "FWN2_forest_flux_split_f4/RESULT.md", "NO VERDICT, FRAGILE (lam_x0.5; gam_1.6; tau_x0.9)"),
    (44, C14 + "FWN2_forest_flux_split_f4/RESULT.md", "FOREST ROW FAILS AT FLUX LEVEL, FRAGILE (lam_x2; gam_1.2)"),
    (1, C14 + "XJ1_exact_junction_zero_velocity_surface/AMENDMENT_A3.md", "the median galaxy keeps 0.59 to 0.75 of the law's halo"),
    (22, C14 + "XJ1_exact_junction_zero_velocity_surface/RESULT.md", "THE HOLD DOES NOT SURVIVE THE EXACT JUNCTION"),
    (22, C14 + "XJ1_exact_junction_zero_velocity_surface/RESULT.md", "HOLDS WITH NO FREE CONSTANT (the third caustic)"),
    (22, C14 + "XJ1_exact_junction_zero_velocity_surface/RESULT.md", "HOLDS WITH NO FREE CONSTANT (the second caustic), FRAGILE (lam_x0.5)"),
    (22, C14 + "CSD1_charge_delivery_at_the_caustic/RESULT.md", "SHORT AT CAUSTIC 2 / SHORT AT CAUSTIC 3"),
    (44, C14 + "XJ1_exact_junction_zero_velocity_surface/RESULT.md", "A WINDOW IS LEFT: f in [0.5, 0.75]"),
    (22, C14 + "XJ1R_blind_caustic_junction/RESULT_BLIND.md", "CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5)"),
    (22, C14 + "BJ1_charge_budget_junction/RESULT.md", "FAILS THE FOREST (caustic 3)"),
    (28, C13 + "RRL1_halo_slope_from_rr_lyrae/RESULT.md", "MEASURED SLOPE MAKES A PASSING BIN FAIL [40-55 COLD]"),
    (28, C14 + "RRL1R_blind_halo_slope_regrade/RESULT_BLIND.md", "MEASURED SLOPE MAKES A PASSING BIN FAIL [40-55 COLD]"),
    (31, C11 + "DW1_desi_dr2_mw_mass/RESULT.md", "9 of 12"),
    (32, C12 + "MWI1_inner_baryons/RESULT.md", "SUPPLIED BY 1 OF 5"),
    (33, C12 + "MWG1_hot_halo_gas/RESULT.md", "ROTATION CURVE NOT SUPPLIED"),
    (34, C12 + "RFX1_lmc_reflex_momentum_bound/RESULT.md", "REFLEX WITHIN THE BOUND, FRAGILE"),
    (35, C09 + "RB2_form_b_hosted_rows/RESULT.md", "B FAILS HIGH / B FAILS HIGH"),
    (35, C10 + "DG1_dwarf_gas_history/RESULT.md", "DOES NOT SURVIVE"),
    (35, C10 + "DSB1_dwarf_systematics_blind/RESULT.md", "lane NO POWER"),
    (35, "hy4_preview_push/CRACK-1_ufr_external_field/RESULT.md", "FAILS THE PAIR"),
    (36, C09 + "RB2_form_b_hosted_rows/RESULT.md", "B FAILS ON THE HOSTED ROWS"),
    (36, C14 + "RB2R_blind_low_rows/RESULT_BLIND.md", "LOW ROWS COUNT AGAINST B"),
    (36, C10 + "NH2_ngc1052_host_mass/RESULT.md", "Label as frozen: NO VERDICT / NO VERDICT"),
    (36, C10 + "NH2_ngc1052_host_mass/RESULT.md", "TIDES CANNOT REACH"),
    (37, C09 + "RB2_form_b_hosted_rows/RESULT.md", "B CONSISTENT / B CONSISTENT"),
    (38, C12 + "DR4MAP_gaia_dr4_registry_map/DR4_MAP.md", "Governing for the adopted theory (wide binaries only)"),
    (39, C12 + "EUC1_eclipse_saturation_ceiling/RESULT.md", "NO VERDICT / NO VERDICT (canonical / alt)"),
    (39, C12 + "EUC13R_blind_population_gate_regrade/RESULT_BLIND.md", "NO VERDICT"),
    (39, C12 + "EUC15_image_arc_predicted_split/RESULT.md", "EARLY READING, NOT A GATE"),
    (39, C13 + "EUC16_better_arc_finder_source_redshifts/RESULT.md", "EUC1-F graded for the first time"),
    (39, C13 + "EUC17_mask_aperture_mass_reread/RESULT.md", "As frozen: NOT EVALUABLE"),
    (39, C13 + "EUC17_mask_aperture_mass_reread/RESULT.md", "CEILING HOLDS / CEILING HOLDS"),
    (39, C13 + "EUC17R_blind_mask_aperture_regrade/RESULT_BLIND.md", "CEILING HOLDS"),
    (39, C14 + "EUC18_mask_mass_population_gate_reread/RESULT.md", "NO VERDICT / NO VERDICT"),
    (39, C14 + "EUC18_mask_mass_population_gate_reread/RESULT.md", "CEILING BROKEN / CEILING BROKEN"),
    (40, C12 + "EUC4_wide_lenses/RESULT.md", "WIDE LENSES BREAK THE CEILING"),
    (40, C12 + "EUC4R_blind_regrade/RESULT.md", "WIDE LENSES BREAK THE CEILING"),
    (40, C12 + "EUC6_wide_lens_environment/RESULT.md", "WIDE LENSES SIT IN RICHER ENVIRONMENTS"),
    (40, C12 + "EUC6R_blind_regrade/RESULT.md", "WIDE LENSES SIT IN RICHER ENVIRONMENTS"),
    (40, C13 + "LNJ1_joint_switch_on_euclid_lenses/RESULT.md", "NO POWER, FRAGILE / NO POWER"),
    (40, C13 + "EUC17_mask_aperture_mass_reread/RESULT.md", "WIDE LENSES BREAK THE CEILING / same"),
    (40, C14 + "EUC20_mask_mass_grade_b_reread/RESULT.md", "NO VERDICT / NO VERDICT"),
    (40, C14 + "EUC20_mask_mass_grade_b_reread/RESULT.md", "NO SWITCH, FRAGILE / NO SWITCH, FRAGILE"),
    (41, C12 + "ESZ1_wide_lens_gas_pressure/RESULT.md", "ONLY A CUSP IS LEFT"),
    (41, C14 + "EUC21_mask_mass_gas_lane_reread/RESULT.md", "ONLY A CUSP IS LEFT / ONLY A CUSP IS LEFT"),
    (41, C14 + "EUC21_mask_mass_gas_lane_reread/RESULT.md", "WIDE LENSES HOLD MORE GAS PRESSURE"),
    (40, C14 + "EUC20R_blind_grade_b_regrade/RESULT_BLIND.md", "NO SWITCH, FRAGILE"),
    (41, C14 + "EUC21R_blind_gas_lane_regrade/RESULT_BLIND.md", "ONLY A CUSP IS LEFT / ONLY A CUSP IS LEFT"),
    (41, C14 + "EUC21R_blind_gas_lane_regrade/RESULT_BLIND.md", "WIDE LENSES HOLD MORE GAS PRESSURE"),
    (41, C12 + "EXR1_wide_lens_xray_cusp/RESULT.md", "Frozen word: NOT EVALUABLE / NOT EVALUABLE"),
    (41, C12 + "EXR1R_blind_regrade/RESULT.md", "Frozen word: NOT EVALUABLE / NOT EVALUABLE"),
    (42, C12 + "KAP1_kappa_new_routes/RESULT.md", "KAPPA NOT DERIVED"),
    (42, C12 + "OUT4_kappa_window/RESULT.md", "KAPPA NOT DERIVED (FITTED)"),
    (43, C10 + "R541A_clock_matter_coupling/RESULT.md", "EXCLUDED / EXCLUDED"),
    (43, C10 + "R541B_early_symmetry_breaking/RESULT.md", "TRADES / TRADES"),
    (44, C13 + "JNT2_crossing_speed_joint/RESULT.md", "[1.25, 3] canonical and [1.25, 2] alt"),
    (44, C13 + "JNT2_crossing_speed_joint/RESULT.md",
     "window without the coverage line is [1.25, 2] in both builds on both footings"),
    (45, "fable52_push/FLD1_fold_reach/RESULT.md", "DOES NOT / DOES NOT"),
    (20, C14 + "OTA1_outer_share_to_turnaround/RESULT.md", "STILL FAILS / STILL FAILS (canonical / alt)"),
    (20, C14 + "OTA1_outer_share_to_turnaround/RESULT.md", "OTHER KEYS: NONE BROKEN / NONE BROKEN"),
    (28, C14 + "RRL2_one_convention_halo_stars/RESULT.md",
     "NO VERDICT (row passes in 0.28 of slope draws), FRAGILE"),
    (28, C14 + "RRL2_one_convention_halo_stars/RESULT.md", "NO VERDICT (0.17 of draws), FRAGILE"),
    (28, C14 + "RRL2_one_convention_halo_stars/RESULT.md", "ROW 28 PASSES UNDER ONE CONVENTION, FRAGILE"),
    (28, C14 + "RRL2_one_convention_halo_stars/RESULT.md", "STILL FAILS [20-30, 30-40, 40-55 HOT], robust"),
    (28, C14 + "RRL2_one_convention_halo_stars/RESULT.md", "The frozen mutations MU1 and MU2 FAILED to bite"),
    (28, C14 + "RRL2_one_convention_halo_stars/RESULT.md", "the 40-55 kpc COLD fail is gone for every smooth model"),
    (28, C14 + "RRL3R_blind_halo_stars_measured_anisotropy/RESULT_BLIND.md", "As frozen (run 1): NO VERDICT (KNOWN ANSWER) for every case on both footings."),
    (28, C14 + "RRL3R_blind_halo_stars_measured_anisotropy/RESULT_BLIND.md", "ROW PASSES UNDER THE MEASURED CONVENTION, FRAGILE"),
    (28, C14 + "RRL3R_blind_halo_stars_measured_anisotropy/RESULT_BLIND.md", "NO VERDICT (SLOPE), FRAGILE"),
    (28, C14 + "RRL3R_blind_halo_stars_measured_anisotropy/RESULT_BLIND.md", "The gate does not separate the framework from DESI's NFW in the framework's favour under this convention."),
    (35, C10 + "DSB1_dwarf_systematics_blind/RESULT.md", "STOPPED AT KA-c, no label"),
    (35, C10 + "DSB1_dwarf_systematics_blind/RESULT_BLIND_AMENDED.md", "No graded class fails on either footing"),
    (40, C14 + "WLG1_wide_lens_group_census/RESULT.md",
     "WIDE LENSES ARE FAST GROUPS: ROW 40 PASSES, FRAGILE (canonical) / GROUPS TOO SLOW: ROW 40 FAILS, FRAGILE (alt)"),
    (40, C14 + "WLG1_wide_lens_group_census/RESULT.md", "HALO SHORT: ROW 40 FAILS"),
    (40, C14 + "WLG1R_blind_wide_lens_group_census/RESULT_BLIND.md", "NOT EVALUABLE, BLIND"),
    (40, C14 + "WLG1R_blind_wide_lens_group_census/LEAD_CHECK.md",
     "So the blind build confirms WLG1's arithmetic and its fragility, not its label."),
    (15, C14 + "CLR1_combes_cluster_residual/RESULT.md", "At R500, form B closes the residual in all three classes."),
    (16, C14 + "CLR1_combes_cluster_residual/RESULT.md",
     "STILL FAILS [non-cool-core clusters, 0.1-0.5 R500: over-predicts] FRAGILE."),
    (26, C14 + "MDZ1_muse_dark_a0_of_z/RESULT.md", "As published, the rise excludes the law on both footings."),
    (31, C14 + "MWM1_desi_dr2_mw_mass/RESULT.md", "NO VERDICT, FRAGILE"),
    (31, C14 + "MWM1_desi_dr2_mw_mass/RESULT.md",
     "Against DESI's halo-free curves alone, the census line passes every radius on both footings."),
    (39, C14 + "SQM1_euclid_q1_mass_in_5kpc/RESULT.md", "As frozen: NOT EVALUABLE."),
    (39, C14 + "SQM1_euclid_q1_mass_in_5kpc/RESULT.md", "STILL FAILS [beta_z HIGH] FRAGILE"),
    # placed 2026-11-29 for the adopted form (rule 6 = the third caustic)
    (12, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/RESULT.md", "LAYOUT CONSISTENT, FRAGILE (untied design)"),
    (12, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/RESULT.md", "LAYOUT MISSES (data above)"),
    (13, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/RESULT.md", "NO VERDICT (KA-N failed)"),
    (21, C14 + "XJ1_exact_junction_zero_velocity_surface/RESULT.md", "at matter level the third caustic passes on canonical only"),
    (24, C14 + "WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md", "Ec3 NO VERDICT (C5 TENSION, d_cold 4.85)"),
    (25, C14 + "WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md",
     "itself reads GAP STAYS on KL1's DES row (+2.16 / +2.11), so KL1 fails for a reason the layout does not create"),
    # row 35, on Carl's decision of 2026-12-27
    (35, DSB2 + "RESULT.md", "FAILS AGAIN WITH THE STIFFNESS IN"),
    (35, DSB2 + "RESULT.md", "B FAILS HIGH"),
    (35, DSB2 + "CARLS_DECISION_2026-12-27_ROW_35_FAILS.md", "reads FAILS on both footings"),
    (35, DSB2 + "CARLS_DECISION_2026-12-27_ROW_35_FAILS.md", "+1.18 [+0.39, +2.05]"),
    (35, DSB2 + "CARLS_DECISION_2026-12-27_ROW_35_FAILS.md", "+1.18 [+0.38, +2.02]"),
    # row 37, on Carl's second decision of 2026-12-27
    (37, DSB2 + "CARLS_DECISION_2026-12-27_ROW_37_NO_POWER.md", "reads NO POWER on both footings"),
    (37, C10 + "DSB1_dwarf_systematics_blind/FROZEN_CRITERIA.md", "reads NO POWER instead of B CONSISTENT"),
    (37, C10 + "DSB1_dwarf_systematics_blind/RESULT.md", "+0.258 [-0.670, +0.726]"),
    (37, C10 + "DSB1_dwarf_systematics_blind/RESULT.md", "+0.227 [-0.664, +0.691]"),
    (37, C10 + "DSB1_dwarf_systematics_blind/RESULT.md", "+0.167 [-0.264, +0.596]"),
    (37, C10 + "DSB1_dwarf_systematics_blind/RESULT.md", "+0.134 [-0.305, +0.570]"),
    (37, DSB2 + "RESULT.md", "+0.258 [-0.670, +0.726] / +0.228 [-0.664, +0.691]"),
    (37, DSB2 + "RESULT.md", "+0.184 [-0.257, +0.635] / +0.153 [-0.295, +0.616]"),
    (37, C09 + "RB2_form_b_hosted_rows/RESULT.md", "[+0.105, +0.547] / [+0.062, +0.509]"),
]
WORDS = ["PASSES TRIVIALLY", "FAILS ON COVERAGE ONLY", "EQUALS THE LAW", "NO POWER",
         "DEPENDS ON AN UNTESTED ASSUMPTION", "NOT GRADED FOR THIS FORM", "PASSES", "FAILS"]
END_LINE = "kappa = 1/2 FITTED; not theory closed. Adopts nothing."


def norm(text):
    return re.sub(r"\s+", " ", text.replace("**", "")).strip()


def committed(path):
    r = subprocess.run(["git", "show", "HEAD:" + path], cwd=ROOT, capture_output=True, text=True)
    return None if r.returncode != 0 else r.stdout


def main():
    ok_all = True
    n = 0
    lines = []

    def report(ok, msg):
        nonlocal ok_all, n
        n += 1
        ok_all &= ok
        lines.append(("PASS " if ok else "FAIL ") + msg)

    with open(os.path.join(ROOT, HERE, "SCORECARD.md"), encoding="utf-8") as fh:
        card_raw = fh.read()
    card = norm(card_raw)
    cache = {}
    for row, path, word in CHECKS:
        if path not in cache:
            txt = committed(path)
            cache[path] = None if txt is None else norm(txt)
        src = cache[path]
        in_src = src is not None and norm(word) in src
        in_card = norm(word) in card
        report(in_src and in_card, "row %d | %s | \"%s\" | in committed file: %s | in SCORECARD: %s"
               % (row, path, word, "yes" if in_src else ("NO" if src is not None else "FILE NOT COMMITTED"),
                  "yes" if in_card else "NO"))

    # table rows, coverage, counts
    rows = {}
    for ln in card_raw.splitlines():
        m = re.match(r"^\| (\d+) \|", ln)
        if m:
            cells = [c.strip() for c in ln.strip().strip("|").split("|")]
            rows[int(m.group(1))] = cells[5]
    report(sorted(rows) == list(range(1, len(rows) + 1)), "table rows numbered 1..%d without gaps" % len(rows))
    checked = {c[0] for c in CHECKS}
    missing = sorted(set(rows) - checked)
    report(not missing, "every table row has a check (missing: %s)" % (missing or "none"))
    for k, footing in ((0, "Canonical"), (1, "Alt")):
        counts = {w: 0 for w in WORDS}
        for row, cell in rows.items():
            parts = [p.strip() for p in cell.split(" / ")]
            w = parts[k] if len(parts) == 2 else parts[0]
            if w not in counts:
                report(False, "row %d: completed-form word '%s' not in the fixed list" % (row, w))
                continue
            counts[w] += 1
        m = re.search(r"^%s: (.*?) Total (\d+)\.$" % footing, card_raw, re.M)
        stated = {}
        if m:
            for part in m.group(1).rstrip(".").split(";"):
                part = part.strip().rstrip(".")
                mm = re.match(r"^(.*) (\d+)$", part)
                if mm:
                    stated[mm.group(1)] = int(mm.group(2))
        computed = {w: c for w, c in counts.items() if c}
        report(m is not None and stated == computed and int(m.group(2)) == len(rows),
               "%s counts from the table %s match the stated line" % (footing, computed))

    # folder hygiene
    for name in ("COMPLETED_FORM.md", "SCORECARD.md", "cj1_audit.py"):
        with open(os.path.join(ROOT, HERE, name), encoding="utf-8") as fh:
            t = fh.read()
        low = t.lower()
        bad = [s for s in ("/" + "users/", "cold " + "dark matter", "cdm" + "-like") if s in low]
        report(not bad, "%s: no home path and no banned name (found: %s)" % (name, bad or "none"))
        if name.endswith(".md"):
            report(t.rstrip().splitlines()[-1] == END_LINE, "%s ends with the required line" % name)

    for ln in lines:
        print(ln)
    passed = sum(1 for ln in lines if ln.startswith("PASS"))
    print("%d of %d checks pass" % (passed, n))
    print(END_LINE)
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
# kappa = 1/2 FITTED; not theory closed. Adopts nothing.
