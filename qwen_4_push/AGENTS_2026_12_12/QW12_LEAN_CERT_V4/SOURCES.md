# QW12_LEAN_CERT_V4 — SOURCES

Lane `qwen_4_push/AGENTS_2026_12_12/QW12_LEAN_CERT_V4`, qwen_4_push wave 2026-12-12. Information only; adopts nothing;
changes no gate word. kappa = 1/2, the share 5.41 and L* are FITTED; footings are never pooled.

## Part A

| what | record file | commit |
|---|---|---|
| the 25-conjunct block and the 25-bullet proof (copied verbatim by `make_qw12_v4.py`) | `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean` | 86b1dc83d7 (last commit touching it) |
| `certifiedV3` (A2 target, C1 control) | `qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12/QW8_K12_Wire.lean` | QW8 lane |
| `QW7D.symmetriser_record` (C26) | `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_K12.lean` | QW7D lane |
| `QW7D.no_member_balance`, `QW7D.MemberBalance`, `QW7D.Bsym` (A4) | `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_QSLOT.lean` | QW7D lane |
| the record Lambda 1.0890e-52 m^-2 (A3 witness), line 94 | `deepseek_push/DS_FINAL_2026_10_21/BRIEF.md` (markdown only) | 3c11f5d2e0 |
| the audit commands `#premises`, `#conjuncts`, `#audit_axioms`, `#mark` | `qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12/QW8_Counts.lean` | QW8 lane |

## Part B: every literal of `EmpiricalClosureCert.lean`

Read by `make_qw12_card.py` with `git show <commit>:<path>` (commit = last commit touching the file); re-read and compared by
`check_qw12_card.py` (`qw12_check.out`). `fmt float`: JSON float, Lean literal = its shortest repr, compared to 1e-12 relative;
`fmt dec`: decimal as printed, compared exactly. **md** marks a number held only in a markdown file (no JSON or .out capture
holds it in the record): those are frozen LINES (criteria text) or decision text, never a measured statistic, except where noted.

| id | value | file | commit | key / line | sha256 (first 16) | note |
|---|---|---|---|---|---|---|
| `g0b_delivered_pct` | 7 | `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` | 61b5a0982e | line 55 (line) | e4f225d46190c5dd | **md** dec |
| `g1_Q2max` | 1.8562694557724457e-34 | `rebuild_2026_10_22/AX1_action_for_law/v3s/ax1_v3s.json` | 0c5f1cb613 | key extra/C6_Q2_max | 039de3bd9646181a |  float |
| `g1_line` | 5.2e-27 | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` | 3b1e61673c | line 39 (line) | 9fcec327d51826fd | **md** dec |
| `g2_gm1_can` | 8.118019468872362e-06 | `covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini_results.json` | ae428dc252 | key R3_wide_binary/canonical/24/gamma_minus_1/max | db222580830d9f50 |  float |
| `g2_gm1_alt` | 8.120928127297589e-06 | `covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini_results.json` | ae428dc252 | key R3_wide_binary/alt/24/gamma_minus_1/max | db222580830d9f50 |  float |
| `g2_lo_can` | 1.1614 | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` | 3b1e61673c | line 40 (line) | 9fcec327d51826fd | **md** dec |
| `g2_hi_can` | 1.1814 | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` | 3b1e61673c | line 40 (line) | 9fcec327d51826fd | **md** dec |
| `g2_lo_alt` | 1.1917 | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` | 3b1e61673c | line 40 (line) | 9fcec327d51826fd | **md** dec |
| `g2_hi_alt` | 1.2267 | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` | 3b1e61673c | line 40 (line) | 9fcec327d51826fd | **md** dec |
| `g3_gamma_can` | 9.819976939258312e-14 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json` | 17d7b7ecdc | key bounds/canonical/24/Cassini_10AU/gamma_rem | fa3216e919655c8a |  float |
| `g3_gamma_alt` | 1.2581854987251264e-13 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json` | 17d7b7ecdc | key bounds/alt/24/Cassini_10AU/gamma_rem | fa3216e919655c8a |  float |
| `g3_beta_can` | 9.090699067424856e-13 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json` | 17d7b7ecdc | key bounds/canonical/24/beta_rem_Mercury | fa3216e919655c8a |  float |
| `g3_beta_alt` | 9.11597218271103e-13 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json` | 17d7b7ecdc | key bounds/alt/24/beta_rem_Mercury | fa3216e919655c8a |  float |
| `g3_band_lo` | -2.5e-5 | `rebuild_2026_10_22/V3W_v3s_weak_spots/FROZEN_CRITERIA.md` | 37c16dcbaa | line 37 (line) | 81a94d28a1e81275 | **md** dec |
| `g3_band_hi` | 6.7e-5 | `rebuild_2026_10_22/V3W_v3s_weak_spots/FROZEN_CRITERIA.md` | 37c16dcbaa | line 37 (line) | 81a94d28a1e81275 | **md** dec |
| `g3_beta_line` | 1e-4 | `rebuild_2026_10_22/V3W_v3s_weak_spots/FROZEN_CRITERIA.md` | 37c16dcbaa | line 38 (line) | 81a94d28a1e81275 | **md** dec |
| `g4_dv_can` | 5.126579801698177e-32 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w4_health_gw.json` | 17d7b7ecdc | key W4a_numbers/canonical/dv_over_c_100Hz | 60bfa48c00c3f83d |  float |
| `g4_dv_alt` | 6.195013309754814e-32 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w4_health_gw.json` | 17d7b7ecdc | key W4a_numbers/alt/dv_over_c_100Hz | 60bfa48c00c3f83d |  float |
| `g4_lo` | -3e-15 | `closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md` | c5c38532f1 | line 58 (line) | 623fd87c48cf48ec | **md** dec |
| `g4_hi` | 7e-16 | `closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md` | c5c38532f1 | line 58 (line) | 623fd87c48cf48ec | **md** dec |
| `g5_slip1_can` | 0 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json` | 17d7b7ecdc | key labels/canonical | fa3216e919655c8a |  dec |
| `g5_slip1_alt` | 0 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.json` | 17d7b7ecdc | key labels/alt | fa3216e919655c8a |  dec |
| `g6_floor_can` | 21.680757539917785 | `doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar_results.json` | 3ac0573063 | key band_cells/canonical/P1/E_mid/L95 | 335fafd3f66a04df |  float |
| `g6_floor_alt` | 22.847696106846282 | `doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar_results.json` | 3ac0573063 | key band_cells/alt/P1/E_mid/L95 | 335fafd3f66a04df |  float |
| `g6_Lstar` | 25 | `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | e2ea58155d | line 19 (line) | be91a6b44a6c9441 | **md** dec |
| `g7_species` | 0 | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md` | 1005946f33 | line 11 (present) | 57f4c7fe336af3f4 | **md** dec |
| `g9_alpha2` | 4.080630301926716e-14 | `covariant_push_2026_10_22/C8_instantaneous/c8_instantaneous_results.json` | aa113a5e96 | key K8/L24/alpha2_equiv_1AU | 1d7bc58b77859116 |  float |
| `g9_bound` | 2.4e-7 | `covariant_push_2026_10_22/C8_instantaneous/README.md` | aa113a5e96 | line 75 (line) | d3f8e2db49680d30 | **md** dec |
| `g10a_rms_can` | 0.05626696460972695 | `closure_2026_11_09/PD1_phantom_is_dust/pd1.json` | 6bd9621320 | key canonical/P2_SPARC/all/rms | 2299b53680d2422c |  float |
| `g10a_rms_alt` | 0.0558338661347492 | `closure_2026_11_09/PD1_phantom_is_dust/pd1.json` | 6bd9621320 | key alt/P2_SPARC/all/rms | 2299b53680d2422c |  float |
| `g10a_line` | 0.0660 | `closure_2026_11_09/PD1_phantom_is_dust/pd1.out` | 6bd9621320 | line 10 (line) | 8b195c9fb6d00181 |  dec |
| `g10b_t_can` | 0.16999999999999993 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10b.json` | 8823a9be04 | key footings/canonical/committed | 8c78030f46e4e8a7 |  float |
| `g10b_t_alt` | 0.08999999999999997 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10b.json` | 8823a9be04 | key footings/alt/committed | 8c78030f46e4e8a7 |  float |
| `g10b_line` | 0.15 | `closure_2026_12_03/RTG10_red_team_g10_rows/FROZEN_CRITERIA.md` | 4e9fa14664 | line 9 (line) | 20cf95b72073ddff | **md** dec |
| `g10c_agc_best_can` | -0.6739747865904008 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.json` | 8823a9be04 | key rows/AGC 114905 [canonical]/delta_minus1 | 3463214331b8d1e5 |  float |
| `g10c_agc_best_alt` | -0.712621286158939 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.json` | 8823a9be04 | key rows/AGC 114905 [alt]/delta_minus1 | 3463214331b8d1e5 |  float |
| `g10c_hud_best_can` | -0.30027695666606147 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.json` | 8823a9be04 | key rows/HUD105 [canonical]/median_plus1/2 | 3463214331b8d1e5 |  float |
| `g10c_hud_best_alt` | -0.3385706805573977 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.json` | 8823a9be04 | key rows/HUD105 [alt]/median_plus1/2 | 3463214331b8d1e5 |  float |
| `g10c_line` | 0 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.out` | 8823a9be04 | line 5 (line) | 5fc70afc524d67f6 |  dec |
| `g10d_D_can` | 0.20988771008603743 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10d.json` | 8823a9be04 | key footings/canonical/D_kroupa | 486e481ff838a867 |  float |
| `g10d_D_alt` | 0.1887625527764134 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10d.json` | 8823a9be04 | key footings/alt/D_kroupa | 486e481ff838a867 |  float |
| `g10d_line` | 0.15 | `closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10d.json` | 8823a9be04 | key line | 486e481ff838a867 |  float |
| `g11a_chi2_can` | 199.11175882823207 | `closure_2026_12_09/G11R1_g11a_grader_reconciliation/g11r1.json` | 2f124312ef | key walk/canonical/W1/chi2 | bc4275b6d82c5c24 |  float |
| `g11a_chi2_alt` | 195.82665415200586 | `closure_2026_12_09/G11R1_g11a_grader_reconciliation/g11r1.json` | 2f124312ef | key walk/alt/W1/chi2 | bc4275b6d82c5c24 |  float |
| `g11a_line` | 73.7 | `closure_2026_12_09/G11R1_g11a_grader_reconciliation/RESULT.md` | eca8e50130 | line 35 (line) | 3518ccedce673359 | **md** dec |
| `g11c_zD1_can` | 0.6251206105077997 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.json` | 17d7b7ecdc | key D1/canonical/z | 151bd719d00083c9 |  float |
| `g11c_zD1_alt` | 0.18509921278061242 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.json` | 17d7b7ecdc | key D1/alt/z | 151bd719d00083c9 |  float |
| `g11c_zD2_can` | 0.0 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.json` | 17d7b7ecdc | key D2/canonical/z_used | 151bd719d00083c9 |  float |
| `g11c_zD2_alt` | -0.09235557436945915 | `rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.json` | 17d7b7ecdc | key D2/alt/z_used | 151bd719d00083c9 |  float |
| `g11c_line` | 2 | `rebuild_2026_10_22/V3W_v3s_weak_spots/FROZEN_CRITERIA.md` | 37c16dcbaa | line 95 (line) | 81a94d28a1e81275 | **md** dec |
| `g12_chi2F_can` | 7.72 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` | 06cbd3ce2f | line 4 (line) | 8cbd6f3519f8d370 |  dec |
| `g12_chi2L_can` | 7.24 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` | 06cbd3ce2f | line 4 (line) | 8cbd6f3519f8d370 |  dec |
| `g12_chi2F_alt` | 7.01 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` | 06cbd3ce2f | line 7 (line) | 8cbd6f3519f8d370 |  dec |
| `g12_chi2L_alt` | 7.24 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/lfl1_score.out` | 06cbd3ce2f | line 7 (line) | 8cbd6f3519f8d370 |  dec |
| `g12_line` | -9 | `closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md` | a191b4f001 | line 62 (line) | aa6bd0b67ddd52dc | **md** dec |
| `g12_mwb1_excluded` | 0 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/mwb1_score.out` | 06cbd3ce2f | line 2 (count) | b4a68498a32a2f25 |  dec |
| `g13a_Zeasy_can` | 2.1833532696926805 | `closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json` | eb21f772ba | key cells/canonical/0.0615/h0686/shift_gen | 625b410215382b1b |  float |
| `g13a_Zeasy_alt` | 2.1462375091408377 | `closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json` | eb21f772ba | key cells/alt/0.0615/h0686/shift_gen | 625b410215382b1b |  float |
| `g13a_Zhead_can` | 2.690925814968865 | `closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json` | eb21f772ba | key cells/canonical/0.034/h0672/shift_gen | 625b410215382b1b |  float |
| `g13a_Zhead_alt` | 2.653140102947982 | `closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json` | eb21f772ba | key cells/alt/0.034/h0672/shift_gen | 625b410215382b1b |  float |
| `g13a_line` | 2 | `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | e2ea58155d | line 52 (line) | be91a6b44a6c9441 | **md** dec |
| `g14_chi2_B` | 3732.7557680860014 | `closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_B6P.json` | b6f54dfdee | key chi2/PA | 1db8ae308cd705e2 |  float |
| `g14_chi2_L` | 3732.7550464728497 | `closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_L6P.json` | b6f54dfdee | key chi2/PA | 40ba2abf3b8cbcb7 |  float |
| `g14_k_B` | 6 | `closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_B6P.json` | b6f54dfdee | key x/len | 1db8ae308cd705e2 |  dec |
| `g14_k_L` | 6 | `closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_L6P.json` | b6f54dfdee | key x/len | 40ba2abf3b8cbcb7 |  dec |
| `g14_line` | 4 | `closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/FROZEN_CRITERIA.md` | b6f54dfdee | line 88 (line) | c4187a9379fd937f | **md** dec |
| `g15_ghat_can` | 1.1375 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | 57de6b9325 | line 3 (line) | 0d93ee959c40e445 |  dec |
| `g15_lawfirst_can` | 0.9727 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | 57de6b9325 | line 4 (line) | 0d93ee959c40e445 |  dec |
| `g15_screened_can` | 1.1887 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | 57de6b9325 | line 4 (line) | 0d93ee959c40e445 |  dec |
| `g15_ghat_alt` | 1.1575 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | 57de6b9325 | line 10 (line) | 0d93ee959c40e445 |  dec |
| `g15_lawfirst_alt` | 1.0201 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | 57de6b9325 | line 11 (line) | 0d93ee959c40e445 |  dec |
| `g15_screened_alt` | 1.1716 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | 57de6b9325 | line 11 (line) | 0d93ee959c40e445 |  dec |

## Part B: decision and data-label rows (criteria B2; text must be present at the commit)

| id | word | file | commit read | sheet origin | sha256 (first 16) |
|---|---|---|---|---|---|
| `dec_g0b` | noGo | `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` | 481a170ed3 | 481a170ed3 | 115b5eca7d6e6caa |
| `dec_g8` | passes | `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md` | 42a4ac212d | 21f11e37cc (sheet origin) | 4cd67e76fff211e3 |
| `dec_g10b_can` | notDecided | `closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md` | 8986a04b75 | 5a82cde42d (sheet origin) | 965b1d06cbc1e211 |
| `dec_g10d` | notDecided | `closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md` | 8986a04b75 | 5a82cde42d (sheet origin) | 965b1d06cbc1e211 |
| `dec_g16` | notDecided | `closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md` | a56187a250 | a65f045012 (sheet origin) | c69c489b6a5d299f |
| `lab_g11b` | notDecided | `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | e2ea58155d | - | be91a6b44a6c9441 |
| `lab_g13bcd` | notDecided | `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | e2ea58155d | - | be91a6b44a6c9441 |
| `lab_g15_can` | notDecided | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | 57de6b9325 | c0fc9548db (sheet origin) | 0d93ee959c40e445 |
| `lab_g15_alt` | notDecided | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | 57de6b9325 | c0fc9548db (sheet origin) | 0d93ee959c40e445 |

Notes:

- Statistics held only in markdown: G12 chi2 values are read from the `.out` capture `lfl1_score.out`; G15 from `outcome_map_dr4.out`;
  G0b's "1 to 7 %" from `FORM_B_SIX_RULES.md` line 55 (md; a quoted flow result, beside the decision only); G11a's line 73.7 from
  `G11R1.../RESULT.md` line 35 (md; the chi2 itself is JSON); the adopted L* = 25 pc and the G13a line Z <= 2 from `CLOSURE_SHEET.md`
  (md). G5 and G7 are structural (DEPARTURES D8).
- The sheet cites origin commits (first commit on origin/main); this lane reads each file at the last local commit that touches it.
  Where the two differ for a decision file, both are printed above (same file content: the checker verifies the text).
- G11a uses the corrected row of Carl's decision 2026-12-10 (`closure_2026_12_10/CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md`,
  d45a3cc518): ISO1's chi2 199.1 / 195.8, not FBR1's numbers on the frozen sheet. Same word (FAILS).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
