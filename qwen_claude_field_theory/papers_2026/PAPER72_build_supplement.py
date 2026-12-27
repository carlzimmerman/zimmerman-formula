#!/usr/bin/env python3
"""Build PAPER72's supplement: every committed file of the lanes the paper cites (KO2, RB1, RB2, CO1, CO2, PD1, PD2, the owner's decision and the re-run record
under closure_2026_11_09/; HE1, ONE1, TPA1, SCS1, FB1, KO3F under fable52_push/), as one zip, with a manifest.
Version 1.1 adds the lanes of 2026-11-10: SCS2, SCS3, MK1, MK2, COL1, FLD1, REL1, SHP1 under fable52_push/ (with MK1's and MK2's Lean
files, which sit in fable_independent_2026/lean_2026/) and the fable52_push/ README that records what its lead checked; TK1, AKD1, LFS1,
CLS1, KL1, KL1R, DG1, NH2, XCV1, GO1 under closure_2026_11_10/, beside the notes THEORY_ASSEMBLED_2026-11-10.md and
MEDIUM_DESIGN_2026-11-10.md (with MEDIUM_DESIGN_check.py and its output) and the re-run record RERUNS_2026-11-10.md; and the single
result file of each older lane that Section 7's survey of media quotes (M5, PH1, IJ1, HF1, TM1 under rebuild_2026_10_22/; QX28, FA3,
WM1) with the owner's retirement record of 2026-11-01; DCN1 (the disc-centre null) under fable52_push/; the note R541 (why 5.41;
not a graded lane) and its lanes R541A to R541E under closure_2026_11_10/; and X38's README, which states route E. BX1 is included.
Version 1.2 adds every lane folded into its Section 8 (closure_2026_11_10/ to closure_2026_11_12/, fable52_push/, hy4_preview_push/,
hy4_push/, toe_2026_11_10/) the audit files A1 to A4 of reviews/hy4_codex_audit_2026_11_12/, the corrections audit
reviews/codex_corrections_audit_2026_11_12/ and the two owner decisions of 2026-11-12 on the Milky Way (revision 2); and PIK2, EUC5R, EUC6R, EUC8 and RAW1
(revision 3a); FRZ3, FRZ3R, EUC9, EUC10, EUC12, EUC13, EUC13R, ESZ1, EXR1, HOT1 and LMC1 (revision 3b).
Version 1.3 adds every lane folded into its Section 9 (closure_2026_11_12/ and closure_2026_11_13/, with CJ1, PRJ1 and FRZ6's Zenodo
receipts) and route D's note, the source of CJ1's lemma. FRZ6's part files (parts/, 44 files, 49 MB) are not copied: they are in the
Zenodo record DOI 10.5281/zenodo.24210556 (FRZ6_parts.zip); the manifest lists them under excluded_see_doi. Revision 2 adds FRZ6R, the
blind re-grade of FRZ6, with its part files (5.8 MB).
Version 1.4 adds the three lanes folded into its Section 10: FWN1 and WLJ1 (closure_2026_11_13/) and FWN1R (closure_2026_11_14/), each
with its part files (FWN1's 64 files, 47 MB; FWN1R's 192 files, 5.7 MB).
Version 1.5 adds the lanes folded into its Section 11: XJ1 (with its part files, its shell runs and the script that wrote this
version's edits), the blind XJ1R, CSD1, BJ1, FWN2, RRL1R, RB1R, RB2R and the look-up GAS1 (closure_2026_11_14/); the Codex session's
correction folder as committed after its audit (codex_mass_budget_2026_11_14/, home paths replaced, run logs and large regenerable files
left out) and that audit (reviews/codex_mass_budget_audit_2026_11_14/).
Version 1.6 adds the lanes folded into its Section 12: XJ1R's forest parts and result, XJ1's second build and BJ1's flux-level parts
(their folders were already listed), WLJ2, ABS1, GAS2, DBL1, RRL2, RRL3R, OTA1, WLG1, WLG1R, EUC18, EUC19 (the mask table EUC20 reads),
EUC20, EUC20R, EUC21 and EUC21R (closure_2026_11_14/) and EUC17R (closure_2026_11_13/), each with the Lean certificate added for this
version where it has one. The four lanes quoted in Section 12.7 (CLR1, SQM1, MDZ1, MWM1) are not included: they are not folded in.
Version 1.7 adds the items of its Section 13: the closure statement BCS1 with its audit and the two owner decisions on it, CQB1 with
its Lean certificate, the decision sheet DR4DS1, the cover note, audit, builder and manifest of the Gaia DR4 record DR4REC1 (its
archive zip is in that record, DOI 10.5281/zenodo.24248715, and is listed under excluded_see_doi), the script that wrote this
version's edits, DP8, the two owner decisions of 2026-11-15 on Gaia DR4, and the sealed prediction CQ2 that CQB1 checks.
Version 1.8 adds the items of its Section 14: the three owner decisions of 2026-11-29 (rule 6 adopted; the adoption confirmed; the
scorecard's words placed), the form statement FORM6 with its audit, the census RSC1, the re-grade lanes RGD1, RGE1 and RGK1, each with
the Lean certificate added for this version, the draft SWA1 of the scorecard's words with its checks, the script that wrote this
version's edits with the scorecard as it stood before the placement, the joint closure statement JCL1 of 2026-11-28 and the deposit
record of the no-go note that carries it (DOI 10.5281/zenodo.24651726; the note itself is in that record). The scorecard and the
closure statement, updated on 2026-11-29, were already listed.
Version 1.9 adds the items of its Section 15: the owner's decisions of 2026-12-03d (P9), 2026-12-04 (G8), 2026-12-07l and
2026-12-07n (G16) and 2026-12-08a; the frozen gate table ARA3, the G11a grades at P9 (FBR1, ISO1, OSK1, CRL1) and the red teams RTG10 and RTG13; the relativistic statement RTS1;
the lanes EIM1-3, PSR1, RKZ4, RKZ5, MWH1, MWK2, PAL1, P4R1, TTA1, INV1 and RGE2; the completions CAN1, CAN2, FQ1, NLW1, FPP2, O6C1,
SBC1 (with its note's deposit record SBN1) and RGR1; the closure ledgers CLX1 and CLX2; the scripts that wrote this version's
edits (the undeposited draft of 2026-12-08 and the final text of 2026-12-27) with their Lean certificates; and what set or informed a
word between 2026-12-09 and 2026-12-27: the dated decisions on G11a, G12, G13a, rule 5, rule 6, the theory on record and rows 35
and 37, with the lanes Section 15.8 lists, many of them by their result page only. What is in the public repository and not here is
named in the paper's Method section.
The shared checkout has diverged from origin (PD1 and PD2 are committed on origin only), so each lane path is taken from whichever
of HEAD and origin/main last committed to it; the manifest records the ref and commit for each. Untracked files are not included
and are listed (unless the same path is committed on the chosen ref); a tracked file modified in the working tree stops the build. Deterministic for given commits (fixed entry dates).
Run: python3 PAPER72_build_supplement.py   (from anywhere inside the repository)
kappa = 1/2 FITTED; not theory closed; nothing here says the data favour the framework."""
import hashlib, io, json, os, subprocess, sys, tarfile, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
ZIP = os.path.join(HERE, "PAPER72_supplement_lanes_2026.zip")
MAN = os.path.join(HERE, "PAPER72_supplement_manifest.json")
PATHS = [
 "closure_2026_11_09/KO2_kids_own_field_by_type",
 "closure_2026_11_09/RB1_form_b_hot_systems",
 "closure_2026_11_09/RB2_form_b_hosted_rows",
 "closure_2026_11_09/PD1_phantom_is_dust",
 "closure_2026_11_09/PD2_sheet_captured_phantom_dust",
 "closure_2026_11_09/CO1_form_b_cosmology_computed",
 "closure_2026_11_09/CO2_form_b_amplitude_pinned",
 "closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md",
 "closure_2026_11_09/RERUNS_2026-11-09.md",
 "fable52_push/HE1_held_out_envelope",
 "fable52_push/ONE1_counted_once",
 "fable52_push/TPA1_two_phase_action",
 "fable52_push/SCS1_static_clock_coupled_stability",
 "fable52_push/FB1_form_b_from_the_action",
 "fable52_push/KO3F_spec_veto_power_forecast",
 # version 1.1
 "fable52_push/README.md",
 "fable52_push/SCS2_static_clock_stability_discs",
 "fable52_push/SCS3_external_field_stability",
 "fable52_push/MK1_one_dust_constant",
 "fable52_push/MK2_exponential_dust_term",
 "fable52_push/COL1_clock_collapse",
 "fable52_push/FLD1_fold_reach",
 "fable52_push/REL1_relative_acceleration",
 "fable52_push/SHP1_cold_component_shape",
 "fable_independent_2026/lean_2026/MK1.lean",
 "fable_independent_2026/lean_2026/MK1_MUTATE.lean",
 "fable_independent_2026/lean_2026/MK2.lean",
 "fable_independent_2026/lean_2026/MK2_MUTATE.lean",
 "closure_2026_11_10/TK1_expansion_keyed_dust",
 "closure_2026_11_10/AKD1_acceleration_keyed_dust",
 "closure_2026_11_10/LFS1_leafwise_flux_supply",
 "closure_2026_11_10/CLS1_cluster_state_in_action",
 "closure_2026_11_10/KL1_lensing_amplitude_survey_assumptions",
 "closure_2026_11_10/KL1R_blind_legacy_regrade",
 "closure_2026_11_10/DG1_dwarf_gas_history",
 "closure_2026_11_10/NH2_ngc1052_host_mass",
 "closure_2026_11_10/XCV1_xcop_nonhydrostatic_mass",
 "closure_2026_11_10/GO1_group_outskirts",
 "closure_2026_11_10/THEORY_ASSEMBLED_2026-11-10.md",
 "closure_2026_11_10/MEDIUM_DESIGN_2026-11-10.md",
 "closure_2026_11_10/MEDIUM_DESIGN_check.py",
 "closure_2026_11_10/MEDIUM_DESIGN_check.out",
 "closure_2026_11_10/RERUNS_2026-11-10.md",
 # version 1.1: the older lanes quoted by Section 7's survey of media (their result files only) and the owner's retirement record
 "rebuild_2026_10_22/M5_equilibrium_law/README.md",
 "rebuild_2026_10_22/PH1_two_phase_cold_energy/README.md",
 "rebuild_2026_10_22/IJ1_isothermal_jeans_halos/README.md",
 "rebuild_2026_10_22/HF1_hybrid_fermion/README.md",
 "rebuild_2026_10_22/TM1_tethered_medium/README.md",
 "closure_2026_11_06/QX28_superfluid_two_phase/README.md",
 "closure_2026_11_07/FA3_nonlocal_action_search/RESULT.md",
 "closure_2026_11_09/WM1_warm_component_law_baryons/RESULT.md",
 "rebuild_2026_10_22/OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md",
 # version 1.1, round 2: the disc-centre lane, the note on the 5.41 and its five lanes, and X38's statement of route E
 "fable52_push/DCN1_disc_centre_null",
 "closure_2026_11_10/R541_why_the_cold_share",
 "closure_2026_11_10/R541A_clock_matter_coupling",
 "closure_2026_11_10/R541B_early_symmetry_breaking",
 "closure_2026_11_10/R541C_made_in_inflation",
 "closure_2026_11_10/R541D_baryon_current_cogenesis",
 "closure_2026_11_10/R541E_b_minus_l_variant",
 "closure_2026_11_10/BX1_fixed_amplitude_reference",
 "closure_2026_11_10/DSB1_dwarf_systematics_blind",
 "closure_2026_11_10/PAR1_parent_action_spec",
 "closure_2026_11_10/WV1_wave_dust_split_charge",
 "closure_2026_11_10/SMF1_smooth_frame_parent",
 "rebuild_2026_10_22/X38_a0_surface_density_halos/README.md",
 # version 1.2: every lane folded in after version 1.1, and the four audit files Section 8 quotes
 "closure_2026_11_10/CLS2_what_the_cluster_mass_is",
 "closure_2026_11_10/EDG1_held_edge_layer",
 "closure_2026_11_10/EFN1_external_field_nonlinear",
 "closure_2026_11_10/FRZ1_forest_redistribution_at_z",
 "closure_2026_11_10/FRZ1R_blind_forest_regrade",
 "closure_2026_11_10/FRZ2_forest_a0_of_z",
 "closure_2026_11_10/FZS1_forest_settled_radius",
 "closure_2026_11_10/HLF1_own_halo_list_forest",
 "closure_2026_11_10/SET1_irreversible_settling",
 "closure_2026_11_10/SRH1_settled_radius_history",
 "closure_2026_11_10/SRH1R_blind_lensing_regrade",
 "closure_2026_11_10/VSH1_viscous_shock_settling",
 "closure_2026_11_11/DW1_desi_dr2_mw_mass",
 "closure_2026_11_11/FINAL-12_lean_background",
 "closure_2026_11_11/FINAL15_formation",
 "closure_2026_11_11/FINAL16_kappa_real",
 "closure_2026_11_11/FINAL18_kappa_fold",
 "closure_2026_11_11/FINAL2_epoch",
 "closure_2026_11_11/FINAL4_growth_history",
 "closure_2026_11_11/FINAL6_kappa_formation",
 "closure_2026_11_11/VCC1_sourced_charge_current",
 "closure_2026_11_12/AZ2_flat_a0_lya_ap",
 "closure_2026_11_12/AZ2R_blind_flat_a0_regrade",
 "closure_2026_11_12/CLOSE2_par1_branch_union",
 "closure_2026_11_12/EUC1_eclipse_saturation_ceiling",
 "closure_2026_11_12/EUC2_desi_source_hunt",
 "closure_2026_11_12/EUC4_wide_lenses",
 "closure_2026_11_12/EUC4R_blind_regrade",
 "closure_2026_11_12/EUC5_dynamical_boost",
 "closure_2026_11_12/FINAL7F_formation_reading",
 "closure_2026_11_12/GO2_group_outskirts_desi_groups",
 "closure_2026_11_12/LWB1_lensing_amplitude_crosscheck",
 "closure_2026_11_12/LWB1R_blind_lensing_regrade",
 "closure_2026_11_12/MWG1_hot_halo_gas",
 "closure_2026_11_12/MWJ1_milky_way_joint_window",
 "closure_2026_11_12/NMB1_nimble_curves_vs_line",
 "closure_2026_11_12/OUT4_kappa_window",
 "closure_2026_11_12/PLT1_outer_mass_vs_literature",
 "closure_2026_11_12/U4L1_alma_limit_reading",
 "fable52_push/A0Z1_chi_sector_grade",
 "fable52_push/FRM1_formation_theory",
 "fable52_push/NBC1_neutral_baryon_contact",
 "fable52_push/PIK1_pi_gated_dust",
 "hy4_preview_push/CLOSE-1_DT2",
 "hy4_preview_push/CRACK-1_ufr_external_field",
 "hy4_preview_push/ELA1_elastic_medium",
 "hy4_preview_push/FINAL-1_THEORY_ASSEMBLY",
 "hy4_preview_push/FINAL-7_what_it_is",
 "hy4_preview_push/FINAL-10_lean_stress",
 "hy4_preview_push/FINAL-11_lean_budget",
 "hy4_preview_push/FINAL-14_lean_amount",
 "hy4_preview_push/FINAL-17_kappa_A",
 "hy4_preview_push/FINAL-19_kappa_C",
 "hy4_preview_push/FINAL5_measurement",
 "hy4_preview_push/HY4-1_GAS1_hot_gas_census",
 "hy4_preview_push/OUT-2_kappa_ratelock",
 "hy4_preview_push/OUT3_cosmic_share_fold",
 "hy4_preview_push/OUT3_scale_free_boundary",
 "hy4_preview_push/OUT5_bootstrap_carrier",
 "hy4_push/HY4-2_STR1_anisotropic_stress_lensing",
 "toe_2026_11_10/AKS1_acceleration_keyed_sink",
 "toe_2026_11_10/VSJ1_viscous_shock_joint",
 "toe_2026_11_10/TOE0_gate_battery",
 "toe_2026_11_10/QG1_quantum_health_of_A",
 "toe_2026_11_10/HZ1_uv_completion",
 "toe_2026_11_10/NPJ1_nonperturbative_J",
 "toe_2026_11_10/LSF1_lifshitz_fermion_superfluid",
 "reviews/hy4_codex_audit_2026_11_12/A1_kappa_and_amount.md",
 "reviews/hy4_codex_audit_2026_11_12/A2_medium_and_joint.md",
 "reviews/hy4_codex_audit_2026_11_12/A3_data_and_repairs.md",
 "reviews/hy4_codex_audit_2026_11_12/A4_paper_ledger_lean.md",
 # version 1.2, revision 2: thirteen further lanes, the audit of the correction notices and the two owner decisions of 2026-11-12
 "closure_2026_11_12/EFC1_external_field_convention",
 "closure_2026_11_12/EUC3_nisp_source_redshifts",
 "closure_2026_11_12/EUC6_wide_lens_environment",
 "closure_2026_11_12/EUC7_slow_tail_kernel_lens_gates",
 "closure_2026_11_12/HG2_hot_gas_profiles",
 "closure_2026_11_12/LIT1_milky_way_prior_art",
 "closure_2026_11_12/MWI1_inner_baryons",
 "closure_2026_11_12/NIM2_curves_three_radii",
 "closure_2026_11_12/RCF1_rotation_curve_refit",
 "closure_2026_11_12/RG1_independent_regrade",
 "closure_2026_11_12/SAT1_satellite_directions",
 "closure_2026_11_12/SLK1_slow_tail_rar",
 "closure_2026_11_12/STM1_stellar_mass_inventories",
 "reviews/codex_corrections_audit_2026_11_12",
 "campaign_fresh_gravity/OWNER_DECISION_2026-11-12_EXTERNAL_FIELD_READING.md",
 "campaign_fresh_gravity/OWNER_DECISION_2026-11-12b_ROW32_KILL.md",
 # version 1.2, revision 3a
 "closure_2026_11_12/PIK2_gated_dust_graded",
 "closure_2026_11_12/EUC5R_blind_dynamical_boost_regrade",
 "closure_2026_11_12/EUC6R_blind_regrade",
 "closure_2026_11_12/EUC8_wide_lens_residual_profile",
 "closure_2026_11_12/RAW1_halo_stars_direct",
 # version 1.2, revision 3b
 "closure_2026_11_12/FRZ3_forest_flux_level",
 "closure_2026_11_12/FRZ3R_blind_flux_forest_regrade",
 "closure_2026_11_12/EUC9_grism_spectra_source_redshifts",
 "closure_2026_11_12/EUC10_published_source_redshifts",
 "closure_2026_11_12/EUC12_common_mass_scale",
 "closure_2026_11_12/EUC13_population_source_gate",
 "closure_2026_11_12/EUC13R_blind_population_gate_regrade",
 "closure_2026_11_12/ESZ1_wide_lens_gas_pressure",
 "closure_2026_11_12/EXR1_wide_lens_xray_cusp",
 "closure_2026_11_12/HOT1_hot_bin_localisation",
 "closure_2026_11_12/LMC1_lmc_pull_on_halo_stars",
 # version 1.3
 "closure_2026_11_12/DPR1_distinctive_predictions",
 "closure_2026_11_12/DR4MAP_gaia_dr4_registry_map",
 "closure_2026_11_12/EUC11_deep_field_lenses",
 "closure_2026_11_12/EUC14_predicted_split_source_redshifts",
 "closure_2026_11_12/EUC15_image_arc_predicted_split",
 "closure_2026_11_12/EXR1R_blind_regrade",
 "closure_2026_11_12/EXR2_wide_lens_xray_cusp_second",
 "closure_2026_11_12/KAP1_kappa_new_routes",
 "closure_2026_11_12/RFX1_lmc_reflex_momentum_bound",
 "closure_2026_11_12/SRF1_settled_radius_flux_window",
 "closure_2026_11_12/SRF1R_blind_settled_radius_flux_window",
 "closure_2026_11_12/SRJ1_settled_joint_clusters",
 "closure_2026_11_12/SRJ2_regime_split_joint",
 "closure_2026_11_12/SRJ3_reference_layout_disc_fit",
 "closure_2026_11_12/SRJ4_reference_layout_dark_fraction",
 "closure_2026_11_13/CJ1_candidate_completion",
 "closure_2026_11_13/JNT1_regime_split_joint_on_data",
 "closure_2026_11_13/JNT1R_blind_massive_spiral_regrade",
 "closure_2026_11_13/JNT2_crossing_speed_joint",
 "closure_2026_11_13/JNT2R_blind_crossing_speed_joint",
 "closure_2026_11_13/FRZ4_forest_flux_graded",
 "closure_2026_11_13/FRZ5_forest_nuisance_refit",
 "closure_2026_11_13/FRZ6_forest_flux_candidate_graded",
 "closure_2026_11_13/FRZ6Z_zenodo_record",
 "closure_2026_11_13/FRZ6R_blind_forest_flux_candidate",
 "closure_2026_11_13/DSC1_joint_on_resolved_discs",
 "closure_2026_11_13/DSC1R_blind_resolved_discs_regrade",
 "closure_2026_11_13/ALP1_alpaka_discs_joint",
 "closure_2026_11_13/ALP1R_blind_alpaka_discs_joint",
 "closure_2026_11_13/LNJ1_joint_switch_on_euclid_lenses",
 "closure_2026_11_13/EUC16_better_arc_finder_source_redshifts",
 "closure_2026_11_13/EUC17_mask_aperture_mass_reread",
 "closure_2026_11_13/MWT1_hot_bin_assumptions",
 "closure_2026_11_13/MWT2_hot_bin_structure",
 "closure_2026_11_13/RRL1_halo_slope_from_rr_lyrae",
 "closure_2026_11_13/NUF1_neutrino_floor_geometry",
 "closure_2026_11_13/PRJ1_candidate_predictions_sealed",
 "closure_2026_11_13/FWN1_forest_flux_split_f_ceiling",
 "closure_2026_11_13/WLJ1_power_and_lensing_amplitude_with_split",
 "closure_2026_11_14/FWN1R_blind_split_f_ceiling",
 "fable52_push/SHAPE_search/route_D_dark_energy_column.md",
 "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface",
 "closure_2026_11_14/XJ1R_blind_caustic_junction",
 "closure_2026_11_14/CSD1_charge_delivery_at_the_caustic",
 "closure_2026_11_14/BJ1_charge_budget_junction",
 "closure_2026_11_14/FWN2_forest_flux_split_f4",
 "closure_2026_11_14/RRL1R_blind_halo_slope_regrade",
 "closure_2026_11_14/RB1R_blind_xcop_amount",
 "closure_2026_11_14/RB2R_blind_low_rows",
 "closure_2026_11_14/GAS1_forest_gas_parameters_sourced",
 # version 1.6
 "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction",
 "closure_2026_11_14/ABS1_forest_reference_absolute_fit",
 "closure_2026_11_14/GAS2_gas_tables_read_by_eye",
 "closure_2026_11_14/DBL1_desi_p1d_blinding_flag",
 "closure_2026_11_14/RRL2_one_convention_halo_stars",
 "closure_2026_11_14/RRL3R_blind_halo_stars_measured_anisotropy",
 "closure_2026_11_14/OTA1_outer_share_to_turnaround",
 "closure_2026_11_14/WLG1_wide_lens_group_census",
 "closure_2026_11_14/WLG1R_blind_wide_lens_group_census",
 "closure_2026_11_13/EUC17R_blind_mask_aperture_regrade",
 "closure_2026_11_14/EUC18_mask_mass_population_gate_reread",
 "closure_2026_11_14/EUC19_grade_b_mask_table",
 "closure_2026_11_14/EUC20_mask_mass_grade_b_reread",
 "closure_2026_11_14/EUC20R_blind_grade_b_regrade",
 "closure_2026_11_14/EUC21_mask_mass_gas_lane_reread",
 "closure_2026_11_14/EUC21R_blind_gas_lane_regrade",
 "codex_mass_budget_2026_11_14",
 "reviews/codex_mass_budget_audit_2026_11_14",
 # version 1.7
 "closure_2026_11_15/BCS1_bounded_closure_statement",
 "closure_2026_11_15/OWNER_DECISION_2026-11-15_BOUNDED_CLOSURE_STATEMENT.md",
 "closure_2026_11_15/OWNER_DECISION_2026-11-15b_CLOSURE_STATEMENT_DEPOSIT.md",
 "closure_2026_11_15/CQB1_cq2_under_blend",
 "closure_2026_11_15/DR4DS1_gaia_dr4_decision_sheet",
 "closure_2026_11_15/DR4REC1_gaia_dr4_predata_record",
 "closure_2026_11_15/paper72_v1_7",
 "dr4_push_2026_11_05/DP8_release_path_wiring",
 "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md",
 "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15b_DR4_OPEN_GAPS.md",
 "cq_lanes_2026_11_04/CQ2_v3s_dr4_seal",
 # version 1.8
 "closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md",
 "closure_2026_11_29/OWNER_DECISION_2026-11-29b_RULE_6_STANDS.md",
 "closure_2026_11_29/OWNER_DECISION_2026-11-29c_SCORECARD_WORDS_ADOPTED_FORM.md",
 "closure_2026_11_29/FORM6_form_b_six_rules_adopted",
 "closure_2026_11_29/RSC1_rule_six_row_census",
 "closure_2026_11_29/RGD1_dwarf_rows_adopted_rule",
 "closure_2026_11_29/RGE1_euclid_lens_rows_adopted_rule",
 "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule",
 "closure_2026_11_29/SWA1_scorecard_words_adopted_form",
 "closure_2026_11_29/paper72_v1_8",
 "closure_2026_11_28/JCL1_joint_closure_statement",
 "closure_2026_11_28/deposit_nogo1_v1_2/DEPOSIT_RECORD.md",
 # version 1.9
 "closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md",
 "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md",
 "closure_2026_12_07/OWNER_DECISION_2026-12-07l_PULSAR_VERTICAL_FIELD_ROW.md",
 "closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md",
 "closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md",
 "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates",
 "closure_2026_12_03/STF2_stiffness_head_to_head/RESULT.md",
 "closure_2026_12_03/RTG10_red_team_g10_rows",
 "closure_2026_12_03/RTG13_red_team_cluster_shear/RESULT.md",
 "closure_2026_12_03/FBR1_form_b_rows_at_p9",
 "closure_2026_12_03/ISO1_g11a_isolation_selection/RESULT.md",
 "closure_2026_12_03/OSK1_outskirts_one_parameter/RESULT.md",
 "closure_2026_12_03/CRL1_correlated_component_g11a/RESULT.md",
 "closure_2026_12_05/RTS1_relativistic_theory_specification",
 "closure_2026_12_07/EIM1_elliptical_imf_and_hot_gas_regrade",
 "closure_2026_12_07/EIM2_elliptical_outer_radii_data_reach",
 "closure_2026_12_07/EIM3_elliptical_other_xray_masses",
 "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations",
 "closure_2026_12_08/RKZ4_vertical_force_radial_profile",
 "closure_2026_12_08/RKZ5_disc_scale_length_from_kz_rows",
 "closure_2026_12_07/MWH1_halo_free_mw_census/RESULT.md",
 "closure_2026_12_07/MWK2_census_corners_on_the_law",
 "closure_2026_12_07/PAL1_outer_halo_globulars",
 "closure_2026_12_08/P4R1_pal4_robustness",
 "closure_2026_12_07/TTA1_tidal_tail_asymmetry",
 "closure_2026_12_07/INV1_residual_source_tomography",
 "closure_2026_12_07/RGE2_g7_bound_on_the_band",
 "closure_2026_12_07/CAN1_candidate_covariant_action/RESULT.md",
 "closure_2026_12_07/CAN2_pi_ratio_screen/RESULT.md",
 "closure_2026_12_07/FQ1_fq_route",
 "closure_2026_12_07/NLW1_nonlocal_woodard",
 "closure_2026_12_07/FPP2_open_cells_O3_O6",
 "closure_2026_12_07/O6C1_o6a_selfforce_convergence",
 "closure_2026_12_07/SBC1_smooth_convex_screen",
 "closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_record.json",
 "closure_2026_12_07/RGR1_regulated_clock_fold/RESULT.md",
 "closure_2026_12_07/CLX1_closure_ledger",
 "closure_2026_12_08/CLX2_closure_decision_batch",
 "closure_2026_12_08/paper72_v1_9",
 "closure_2026_12_03/OWNER_DECISIONS_OPEN_2026-12-03.md",
 "closure_2026_12_03/KSY1_kids_outer_systematics/ADDENDUM_2026-12-04_REVIEW.md",
 "closure_2026_12_04/MVS1_moving_sources_at_p9/RESULT.md",
 "closure_2026_12_07/KO3_kids_row12_instrument_repair/RESULT.md",
 "closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/RESULT.md",
 "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md",
 "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A3_G11A_SPECTROSCOPIC_CELL.md",
 "closure_2026_12_09/G11R1_g11a_grader_reconciliation",
 "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md",
 "closure_2026_12_10/CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md",
 "prep_2026/gaia_dr4_prep/CARLS_DECISION_2026-12-21_ROUND_READING.md",
 "prep_2026/gaia_dr4_prep/CARLS_DECISION_2026-12-21b_RMV_WORDING_ERRATUM.md",
 "closure_2026_12_21/RHOC2_all_rows_swing/G0b/RESULT.md",
 "closure_2026_12_16/CARLS_DECISION_2026-12-16_G11A_REREGISTRATION.md",
 "closure_2026_12_18/ZUD1_zhou_udg_independent_sample/RESULT.md",
 "closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md",
 "closure_2026_12_21/RHOC2_all_rows_swing/RESULT.md",
 "closure_2026_12_21/RHOC2_all_rows_swing/G10c/RESULT.md",
 "closure_2026_12_21/RHOC2_all_rows_swing/G16/RESULT.md",
 "closure_2026_12_21/FLP1_flip_shape_galaxies_clusters/RESULT.md",
 "closure_2026_12_21/MGR1_milky_way_gate_rescore",
 "closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/RESULT.md",
 "closure_2026_12_21/GDC1_cluster_gas_decider/RESULT.md",
 "closure_2026_12_21/LSC1_one_lensing_scale/RESULT.md",
 "closure_2026_12_21/JCF1_joint_cluster_fit/RESULT.md",
 "closure_2026_12_21/JCF1_joint_cluster_fit/jcf1_after.out",
 "closure_2026_12_21/JCF1_joint_cluster_fit/CARLS_DECISION_2026-12-21_G13A_NOT_DECIDED.md",
 "closure_2026_12_21/CLD_ten_cluster_doors/RESULT.md",
 "closure_2026_12_21/CLD_ten_cluster_doors/CARLS_DECISION_2026-12-21_RULE5_AS_WRITTEN_FOR_CLUSTERS.md",
 "closure_2026_12_21/CARLS_DECISION_2026-12-21_RULE_6_WORDING.md",
 "closure_2026_12_21/R6W1_rule6_wording_row17",
 "closure_2026_12_21/MBF_moving_body_form_b/RESULT_HOSTED.md",
 "closure_2026_12_21/MBF_moving_body_form_b/SYNTHESIS_2026-12-22.md",
 "closure_2026_12_21/SYN_joins_and_outside_equations/SYN17_no_outside_pull",
 "closure_2026_12_21/NWT_new_ways_to_a_theory/SYNTHESIS.md",
 "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT12_lens_samples/RESULT.md",
 "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT32R_blind_review/REVIEW.md",
 "closure_2026_12_22/FRB1_friction_in_form_b/RESULT.md",
 "closure_2026_12_22/ENV2_are_the_gate_lenses_alone/RESULT.md",
 "closure_2026_12_22/ETM1_red_star_masses/RESULT.md",
 "closure_2026_12_22/HEQ1_wave_halo_equation/RESULT.md",
 "closure_2026_12_22/CXC2_bullet_scene/RESULT.md",
 "closure_2026_12_22/CLR1_closing_rule/RESULT.md",
 "closure_2026_12_22/CLR1_closing_rule/ADDENDUM_2.md",
 "closure_2026_12_22/CLR1_closing_rule/ADDENDUM_6.md",
 "closure_2026_12_23/FTC1_final_theory_card/RESULT.md",
 "closure_2026_12_22/CLR1_closing_rule/ADDENDUM_10.md",
 "closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-24_NEW_FORM_ON_RECORD.md",
 "closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-24_LAW_OF_A_LONE_GALAXY_ONLY.md",
 "closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-25_ANOTHER_ACTION_ON_RECORD.md",
 "closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md",
 "closure_2026_12_25/THE_ANSWER_2026-12-25.md",
 "closure_2026_12_24/OPD1_outside_pull_on_discs/RESULT.md",
 "closure_2026_12_25/HBM5_why_the_two_programs_differ/RESULT.md",
 "closure_2026_12_26/SMD3_the_pilot_discs_left/RESULT.md",
 "closure_2026_12_26/SMD3_the_pilot_discs_left/smd3_run.out",
 "closure_2026_12_26/WBM25_do_the_two_readings_agree/RESULT.md",
 "closure_2026_12_26/WBM27_heavy_or_light_seen_apart/RESULT.md",
 "closure_2026_12_27/WBM28_hidden_stars_along_the_line_of_sight/RESULT.md",
 "closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness",
 "closure_2026_12_27/DFB1_do_lone_discs_test_form_b",
 "closure_2026_12_27/paper72_v1_9_final",
 "deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score",
]
# version 1.3: committed files left out of the zip, each with the public record that holds them
EXCLUDE = {"closure_2026_11_13/FRZ6_forest_flux_candidate_graded/parts/": "DOI 10.5281/zenodo.24210556 (FRZ6_parts.zip)",
           # version 1.7: the Gaia DR4 record's own archive is in that record, not copied here
           "closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_gaia_dr4_predata_archive_2026.zip":
               "DOI 10.5281/zenodo.24248715 (DR4REC1_gaia_dr4_predata_archive_2026.zip)"}
REFS = ("HEAD", "origin/main")
def git(*a, check=True):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True, check=check).stdout.strip()
def gitb(*a):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, check=True).stdout
dirty = [l for l in git("status", "--porcelain", "--", *PATHS).splitlines() if not l.startswith("??")]
if dirty:
    sys.exit("REFUSING: tracked lane files have uncommitted changes:\n" + "\n".join(dirty))
untracked = sorted(l[3:] for l in git("status", "--porcelain", "--untracked-files=all", "--", *PATHS).splitlines() if l.startswith("??"))
chosen = {}
for p in PATHS:
    best = None
    for ref in REFS:
        c = git("log", "-1", "--format=%ct %H", ref, "--", p, check=False)
        if c and git("ls-tree", "-r", "--name-only", ref, "--", p):
            t, h = c.split()
            if best is None or int(t) > best[0]: best = (int(t), ref, h)
    if best is None:
        sys.exit(f"REFUSING: {p} is committed on neither HEAD nor origin/main")
    chosen[p] = dict(ref=best[1], ref_commit=git("rev-parse", best[1]), last_commit=best[2])
files = {}; excluded = []
for p, c in chosen.items():
    tf = tarfile.open(fileobj=io.BytesIO(gitb("archive", "--format=tar", c["ref"], "--", p)))
    for m in tf.getmembers():
        if m.isfile():
            if any(m.name.startswith(x) for x in EXCLUDE): excluded.append(m.name); continue
            files[m.name] = tf.extractfile(m).read()
names = sorted(files)
bad = [n for n in names if n.startswith("/") or "/Users/" in n]
if bad: sys.exit(f"REFUSING: absolute paths in the archive: {bad[:3]}")
for n in names:                                  # no personal paths inside text files
    if n.endswith((".md", ".py", ".txt", ".out", ".json", ".lean", ".sh")) and b"/Users/" in files[n]:
        sys.exit(f"REFUSING: a home path appears inside {n}")
with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_DEFLATED) as z:
    for n in names:
        zi = zipfile.ZipInfo(n, date_time=(2026, 11, 9, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        zi.external_attr = 0o644 << 16
        z.writestr(zi, files[n])
untracked = [u for u in untracked if u not in files]   # present in the archive from origin/main
blob = open(ZIP, "rb").read()
lanes = sorted({n.split("/")[1] for n in names if n.count("/") >= 2})
man = dict(paper="PAPER72", git_head=git("rev-parse", "HEAD"), origin_main=git("rev-parse", "origin/main"), sources=chosen,
           count=len(names), zip_bytes=len(blob), sha256=hashlib.sha256(blob).hexdigest(), lanes=lanes,
           lean=sorted(n for n in names if n.endswith(".lean")), untracked_not_included=untracked,
           excluded_see_doi=dict(rules=EXCLUDE, files=sorted(excluded)), files=names)
json.dump(man, open(MAN, "w"), indent=1)
print(f"supplement: {man['count']} files, {man['zip_bytes'] / 1e6:.2f} MB, sha256 {man['sha256'][:16]}, "
      f"HEAD {man['git_head'][:10]}, origin {man['origin_main'][:10]}")
for p, c in chosen.items(): print(f"  {p}: {c['ref']} (last commit {c['last_commit'][:10]})")
print("lanes:", ", ".join(lanes))
if excluded: print(f"excluded, held by a public record ({len(excluded)}):", "; ".join(f'{k} -> {v}' for k, v in EXCLUDE.items()))
if untracked: print(f"untracked, not included ({len(untracked)}):", ", ".join(untracked))
print("kappa = 1/2 FITTED; not theory closed; nothing here says the data favour the framework.")
