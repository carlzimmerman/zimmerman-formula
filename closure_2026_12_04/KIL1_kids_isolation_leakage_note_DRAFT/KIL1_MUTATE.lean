/-
KIL1 (DRAFT, NOT PUBLISHED): Lean certificate for the arithmetic the KIL1 note states, and nothing else.
Every number is a fact read from the source lanes' committed files by KIL1_build.py (marked /- fact ID -/) or a
rounding the note prints (marked /- printed ... -/); KIL1_audit.py checks each against KIL1_facts.json.
It certifies set sizes, fractions, differences, ratios and sigma distances; nothing about the physics or the code.
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace KIL1

theorem ksi1_set_sizes_add_up :
    ¬ ((/- fact ksi1.n.M -/ (27588.0 : ℝ)) = (/- fact ksi1.n.C -/ (23709.0 : ℝ)) + (/- fact ksi1.n.S_sat -/ (3879.0 : ℝ)) ∧ (/- fact ksi1.n.C -/ (23709.0 : ℝ)) = (/- fact ksi1.n.C_vetoed -/ (19292.0 : ℝ)) + (/- fact ksi1.n.I -/ (4417.0 : ℝ)) ∧ (/- fact ksi1.n.M -/ (27588.0 : ℝ)) ≤ (/- fact ksi1.n.matched_any -/ (32492.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi1_vetoed_fraction_as_printed :
    ¬ (|(/- fact ksi1.n.C_vetoed -/ (19292.0 : ℝ)) / (/- fact ksi1.n.C -/ (23709.0 : ℝ)) * 100 - (/- printed n d.pct_vetoed 0 -/ (81 : ℝ))| < 0.5 ∧ |(/- fact ksi1.n.C_vetoed -/ (19292.0 : ℝ)) / (/- fact ksi1.n.C -/ (23709.0 : ℝ)) * 100 - (/- printed n d.pct_vetoed 1 -/ (81.4 : ℝ))| < 0.05) := by norm_num [abs_lt, abs_le]

theorem ksi1_below_power_floor :
    ¬ ((/- fact ksi1.n.I -/ (4417.0 : ℝ)) < (/- fact ksi1.rule.floor -/ (5000.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi1_bite_below_bar_as_printed :
    ¬ (((/- fact ksi1.bite.ratio -/ (2.537836636850293 : ℝ)) - 1) / (/- fact ksi1.bite.sigma -/ (0.5750854271806286 : ℝ)) < (/- fact ksi1.rule.bite_z -/ (3.0 : ℝ)) ∧ |((/- fact ksi1.bite.ratio -/ (2.537836636850293 : ℝ)) - 1) / (/- fact ksi1.bite.sigma -/ (0.5750854271806286 : ℝ)) - (/- printed a d.bite_z None -/ (2.7 : ℝ))| < 0.05) := by norm_num [abs_lt, abs_le]

theorem ksi1_k2_per_cell_above_tolerance :
    ¬ ((/- fact ksi1.k2.per_cell -/ (0.021480261000446532 : ℝ)) * 100 > (/- fact ksy1.rule.k2_tol_pct -/ (2.0 : ℝ)) ∧ (/- fact ksy1.k2.stacked -/ (0.007985599487556394 : ℝ)) * 100 < (/- fact ksy1.rule.k2_tol_pct -/ (2.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hf_not_nested_in_f30 :
    ¬ ((/- fact ksy1add.HF_not_f30 -/ (24141.0 : ℝ)) = (/- fact count.HF_not_f30 -/ (24141.0 : ℝ)) ∧ (/- fact ksy1add.HF_not_f20 -/ (16324.0 : ℝ)) = (/- fact count.HF_not_f20 -/ (16324.0 : ℝ)) ∧ (/- fact ksy1add.n_HF -/ (40667.0 : ℝ)) = (/- fact count.n_HF -/ (40667.0 : ℝ)) ∧ (/- fact count.HF_and_f30 -/ (16526.0 : ℝ)) + (/- fact count.HF_not_f30 -/ (24141.0 : ℝ)) = (/- fact count.n_HF -/ (40667.0 : ℝ)) ∧ (/- fact count.n_HF -/ (40667.0 : ℝ)) = (/- fact ksy1.n.HF -/ (40667.0 : ℝ)) ∧ (/- fact count.n_f30 -/ (57265.0 : ℝ)) = (/- fact ksy1.n.f30 -/ (57265.0 : ℝ)) ∧ (/- fact ksy1.bin4.f30.n -/ (20021.0 : ℝ)) < (/- fact ksy1.bin4.HF.n -/ (24554.0 : ℝ)) ∧ (/- fact ksy1add.f20.all -/ (93020.0 : ℝ)) = (/- fact ksy1.n.f20 -/ (93020.0 : ℝ)) ∧ (/- fact ksy1add.f20.bin1 -/ (18437.0 : ℝ)) + (/- fact ksy1add.f20.bin2 -/ (20736.0 : ℝ)) + (/- fact ksy1add.f20.bin3 -/ (24974.0 : ℝ)) + (/- fact ksy1add.f20.bin4 -/ (28865.0 : ℝ)) ≤ (/- fact ksy1.n.f20 -/ (93020.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hfg1_footings_agree_on_split :
    ¬ (|(/- fact hfg1.canonical.split.data -/ (-0.14526392461573462 : ℝ)) - (/- fact hfg1.alt.split.data -/ (-0.14538287426736354 : ℝ))| < 0.001 ∧ |(/- fact hfg1.canonical.split.model -/ (-0.03414126066304317 : ℝ)) - (/- fact hfg1.alt.split.model -/ (-0.033952237792761394 : ℝ))| < 0.001) := by norm_num [abs_lt, abs_le]

theorem ksy1_addendum_sigma_as_computed :
    ¬ (|(/- fact ksy1.canonical.HF.D -/ (-0.1794051852787778 : ℝ)) / (/- fact ksy1.canonical.HF.D_sig -/ (0.02624668608167229 : ℝ)) - (/- fact ksy1add.drop_sig.canonical -/ (-6.84 : ℝ))| < 0.005 ∧ |(/- fact ksy1.alt.HF.D -/ (-0.17933511206012492 : ℝ)) / (/- fact ksy1.alt.HF.D_sig -/ (0.02624636997640776 : ℝ)) - (/- fact ksy1add.drop_sig.alt -/ (-6.83 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem hfg1_sets_as_ksy1 :
    ¬ ((/- fact hfg1.n.HF230 -/ (40667.0 : ℝ)) = (/- fact ksy1.n.HF -/ (40667.0 : ℝ)) ∧ (/- fact hfg1.n.W10 -/ (181477.0 : ℝ)) = (/- fact ksy1.n.W10 -/ (181477.0 : ℝ)) ∧ (/- fact hfg1.n.HF460 -/ (19347.0 : ℝ)) < (/- fact hfg1.n.HF345 -/ (26826.0 : ℝ)) ∧ (/- fact hfg1.n.HF345 -/ (26826.0 : ℝ)) < (/- fact hfg1.n.HF230 -/ (40667.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hf_kept_per_bin_as_printed :
    ¬ (|(/- fact ksy1.bin1.HF.n -/ (2791.0 : ℝ)) / (/- fact ksy1.bin1.HF.nW10 -/ (50822.0 : ℝ)) * 100 - (/- printed n d.bin1.keep 1 -/ (5.5 : ℝ))| < 0.05 ∧ |(/- fact ksy1.bin2.HF.n -/ (3824.0 : ℝ)) / (/- fact ksy1.bin2.HF.nW10 -/ (41748.0 : ℝ)) * 100 - (/- printed n d.bin2.keep 1 -/ (9.2 : ℝ))| < 0.05 ∧ |(/- fact ksy1.bin3.HF.n -/ (9493.0 : ℝ)) / (/- fact ksy1.bin3.HF.nW10 -/ (43721.0 : ℝ)) * 100 - (/- printed n d.bin3.keep 1 -/ (21.7 : ℝ))| < 0.05 ∧ |(/- fact ksy1.bin4.HF.n -/ (24554.0 : ℝ)) / (/- fact ksy1.bin4.HF.nW10 -/ (45140.0 : ℝ)) * 100 - (/- printed n d.bin4.keep 1 -/ (54.4 : ℝ))| < 0.05 ∧ (/- fact ksy1.n.W10 -/ (181477.0 : ℝ)) - ((/- fact ksy1.bin1.HF.nW10 -/ (50822.0 : ℝ)) + (/- fact ksy1.bin2.HF.nW10 -/ (41748.0 : ℝ)) + (/- fact ksy1.bin3.HF.nW10 -/ (43721.0 : ℝ)) + (/- fact ksy1.bin4.HF.nW10 -/ (45140.0 : ℝ))) = (/- printed n d.w10_outside_bins 0 -/ (46 : ℝ)) ∧ (/- fact ksy1.n.HF -/ (40667.0 : ℝ)) - ((/- fact ksy1.bin1.HF.n -/ (2791.0 : ℝ)) + (/- fact ksy1.bin2.HF.n -/ (3824.0 : ℝ)) + (/- fact ksy1.bin3.HF.n -/ (9493.0 : ℝ)) + (/- fact ksy1.bin4.HF.n -/ (24554.0 : ℝ))) = (/- printed n d.hf_outside_bins 0 -/ (5 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi1_matched_fractions_as_printed :
    ¬ (|(/- fact ksi1.n.matched_any -/ (32492.0 : ℝ)) / (/- fact ksi1.n.W10 -/ (181477.0 : ℝ)) * 100 - (/- printed n d.pct_matched_any 1 -/ (17.9 : ℝ))| < 0.05 ∧ |(/- fact ksi1.n.M -/ (27588.0 : ℝ)) / (/- fact ksi1.n.W10 -/ (181477.0 : ℝ)) * 100 - (/- printed n d.pct_M 1 -/ (15.2 : ℝ))| < 0.05 ∧ |(/- fact ksi1.n.S_sat -/ (3879.0 : ℝ)) / (/- fact ksi1.n.M -/ (27588.0 : ℝ)) * 100 - (/- printed n d.pct_sat_in_M 1 -/ (14.1 : ℝ))| < 0.05) := by norm_num [abs_lt, abs_le]

theorem hf_lines_of_sight_underdense :
    ¬ ((/- fact iso1.excess_mb.HF -/ (-214000000000.0 : ℝ)) < 0 ∧ 0 < (/- fact iso1.excess_mb.W10 -/ (27800000000.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi1_inner_groups_pass :
    ¬ (|(/- fact ksi1.canonical.M.G100_sig -/ (0.5368150959306074 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.canonical.M.G200_sig -/ (-0.06442878539355228 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.canonical.M.G300_sig -/ (0.42371933882206747 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.canonical.C.G100_sig -/ (0.3994999988450366 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.canonical.C.G200_sig -/ (0.24511369563846006 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.canonical.C.G300_sig -/ (-0.9148695859472785 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.canonical.I.G100_sig -/ (-0.3184625986564664 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.canonical.I.G200_sig -/ (-0.3701500080750069 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.canonical.I.G300_sig -/ (0.20989051945762235 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.alt.M.G100_sig -/ (-0.17233488214589238 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.alt.M.G200_sig -/ (-0.5092824202274872 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.alt.M.G300_sig -/ (0.28561556976097685 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.alt.C.G100_sig -/ (-0.24739491050340137 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.alt.C.G200_sig -/ (-0.12896431737804256 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.alt.C.G300_sig -/ (-1.0421971673693635 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.alt.I.G100_sig -/ (-0.5948863781462326 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.alt.I.G200_sig -/ (-0.5053393132960106 : ℝ))| ≤ 2 ∧ |(/- fact ksi1.alt.I.G300_sig -/ (0.15417192813621966 : ℝ))| ≤ 2) := by norm_num [abs_lt, abs_le]

theorem ksi2_largest_split_and_half_range_as_printed :
    ¬ (|(/- fact ksi2.SKY.canonical.D -/ (-0.055854779428710505 : ℝ)) / (/- fact ksi2.SKY.canonical.D_sig -/ (0.04797986605540283 : ℝ))| < (/- printed a d.max_split_z None -/ (1.2 : ℝ)) + 0.05 ∧ |(/- fact ksi2.SKY.alt.D -/ (-0.05597764437429212 : ℝ)) / (/- fact ksi2.SKY.alt.D_sig -/ (0.04802387597571811 : ℝ))| < (/- printed a d.max_split_z None -/ (1.2 : ℝ)) + 0.05 ∧ |(/- fact ksi2.BRIGHT.canonical.D -/ (-0.04747508849498344 : ℝ)) / (/- fact ksi2.BRIGHT.canonical.D_sig -/ (0.04527843457227407 : ℝ))| < (/- printed a d.max_split_z None -/ (1.2 : ℝ)) + 0.05 ∧ |(/- fact ksi2.BRIGHT.alt.D -/ (-0.04697371508152634 : ℝ)) / (/- fact ksi2.BRIGHT.alt.D_sig -/ (0.04532633158643102 : ℝ))| < (/- printed a d.max_split_z None -/ (1.2 : ℝ)) + 0.05 ∧ |(/- fact ksi2.ZED.canonical.D -/ (-0.054285328221228946 : ℝ)) / (/- fact ksi2.ZED.canonical.D_sig -/ (0.055746365874854154 : ℝ))| < (/- printed a d.max_split_z None -/ (1.2 : ℝ)) + 0.05 ∧ |(/- fact ksi2.ZED.alt.D -/ (-0.05377455422995192 : ℝ)) / (/- fact ksi2.ZED.alt.D_sig -/ (0.055834356439400615 : ℝ))| < (/- printed a d.max_split_z None -/ (1.2 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.SKY.canonical.half1.g1m_sig -/ (4.218071956328214 : ℝ)) ∧ (/- fact ksi2.SKY.canonical.half1.g1m_sig -/ (4.218071956328214 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.SKY.canonical.half2.g1m_sig -/ (6.316901101127057 : ℝ)) ∧ (/- fact ksi2.SKY.canonical.half2.g1m_sig -/ (6.316901101127057 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.SKY.alt.half1.g1m_sig -/ (4.136359617996736 : ℝ)) ∧ (/- fact ksi2.SKY.alt.half1.g1m_sig -/ (4.136359617996736 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.SKY.alt.half2.g1m_sig -/ (6.237142481908802 : ℝ)) ∧ (/- fact ksi2.SKY.alt.half2.g1m_sig -/ (6.237142481908802 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.BRIGHT.canonical.half1.g1m_sig -/ (4.411206572539359 : ℝ)) ∧ (/- fact ksi2.BRIGHT.canonical.half1.g1m_sig -/ (4.411206572539359 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.BRIGHT.canonical.half2.g1m_sig -/ (6.2801734144681705 : ℝ)) ∧ (/- fact ksi2.BRIGHT.canonical.half2.g1m_sig -/ (6.2801734144681705 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.BRIGHT.alt.half1.g1m_sig -/ (4.340541474284699 : ℝ)) ∧ (/- fact ksi2.BRIGHT.alt.half1.g1m_sig -/ (4.340541474284699 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.BRIGHT.alt.half2.g1m_sig -/ (6.191028191440619 : ℝ)) ∧ (/- fact ksi2.BRIGHT.alt.half2.g1m_sig -/ (6.191028191440619 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.ZED.canonical.half1.g1m_sig -/ (2.512674116393066 : ℝ)) ∧ (/- fact ksi2.ZED.canonical.half1.g1m_sig -/ (2.512674116393066 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.ZED.canonical.half2.g1m_sig -/ (7.086018185850536 : ℝ)) ∧ (/- fact ksi2.ZED.canonical.half2.g1m_sig -/ (7.086018185850536 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.ZED.alt.half1.g1m_sig -/ (2.4660069345052658 : ℝ)) ∧ (/- fact ksi2.ZED.alt.half1.g1m_sig -/ (2.4660069345052658 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05 ∧ (/- printed a d.min_half_sig None -/ (2.5 : ℝ)) - 0.05 ≤ (/- fact ksi2.ZED.alt.half2.g1m_sig -/ (6.982774031659999 : ℝ)) ∧ (/- fact ksi2.ZED.alt.half2.g1m_sig -/ (6.982774031659999 : ℝ)) < (/- printed a d.max_half_sig None -/ (7.1 : ℝ)) + 0.05) := by norm_num [abs_lt, abs_le]

theorem ksi1_no_power_gap_unseeable_canonical :
    ¬ ((/- fact ksi1.rule.gap -/ (0.185 : ℝ)) ≤ 2 * (/- fact ksi1.canonical.DI_sig -/ (0.1773151740150982 : ℝ)) ∧ |2 * (/- fact ksi1.canonical.DI_sig -/ (0.1773151740150982 : ℝ)) - (/- printed n d.canonical.twoDI 2 -/ (0.35 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem ksi1_delta_C_as_printed_canonical :
    ¬ ((/- fact ksi1.canonical.DC -/ (-0.11251112276380885 : ℝ)) < 0 ∧ |(/- fact ksi1.canonical.DC -/ (-0.11251112276380885 : ℝ)) / (/- fact ksi1.canonical.DC_sig -/ (0.05441289931808977 : ℝ)) - (-(/- printed a d.canonical.DCz None -/ (2.1 : ℝ)))| < 0.05 ∧ (/- fact ksi1.canonical.DC -/ (-0.11251112276380885 : ℝ)) / (/- fact ksi1.canonical.DC_sig -/ (0.05441289931808977 : ℝ)) > -3) := by norm_num [abs_lt, abs_le]

theorem ksi1_matched_within_two_sigma_canonical :
    ¬ (|(/- fact ksi1.canonical.M.g1m_sig -/ (-0.38498334050958954 : ℝ))| ≤ 2 ∧ (/- fact ksy1.canonical.W10.g1m_sig -/ (7.471295062296834 : ℝ)) > 2) := by norm_num [abs_lt, abs_le]

theorem ksi1_w10_minus_matched_as_printed_canonical :
    ¬ (|((/- fact ksy1.canonical.W10.g1m -/ (0.1845015291748589 : ℝ)) - (/- fact ksi1.canonical.M.g1m -/ (-0.025887678028646482 : ℝ))) - (/- printed n d.canonical.w10_minus_M 2 -/ (0.21 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem nested_selections_fall_canonical :
    ¬ ((/- fact ksy1.canonical.f30.g1m -/ (0.08300675659773833 : ℝ)) < (/- fact ksy1.canonical.f20.g1m -/ (0.14612706258903288 : ℝ)) ∧ (/- fact ksy1.canonical.f20.g1m -/ (0.14612706258903288 : ℝ)) < (/- fact ksy1.canonical.W10.g1m -/ (0.1845015291748589 : ℝ)) ∧ (/- fact ksy1.canonical.HF.g1m -/ (0.005096343896081105 : ℝ)) < (/- fact ksy1.canonical.f30.g1m -/ (0.08300675659773833 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hfg1_split_adds_up_canonical :
    ¬ (|(/- fact hfg1.canonical.split.data -/ (-0.14526392461573462 : ℝ)) + (/- fact hfg1.canonical.split.model -/ (-0.03414126066304317 : ℝ)) - (/- fact hfg1.canonical.split.D -/ (-0.1794051852787778 : ℝ))| < 0.0005 ∧ |(/- fact hfg1.canonical.split.D -/ (-0.1794051852787778 : ℝ)) - (/- fact ksy1.canonical.HF.D -/ (-0.1794051852787778 : ℝ))| < 0.0005 ∧ (/- fact hfg1.canonical.split.model -/ (-0.03414126066304317 : ℝ)) < 0 ∧ |(/- fact hfg1.canonical.split.model -/ (-0.03414126066304317 : ℝ)) / (/- fact hfg1.canonical.split.D -/ (-0.1794051852787778 : ℝ)) * 100 - (/- printed n d.canonical.model_pct 0 -/ (19 : ℝ))| < 0.5) := by norm_num [abs_lt, abs_le]

theorem hfg1_neighbour_term_larger_for_HF_canonical :
    ¬ ((/- fact hfg1.canonical.a1.G1M.HF -/ (-0.023035035894214302 : ℝ)) < (/- fact hfg1.canonical.a1.G1M.W10 -/ (-0.0016191374653177493 : ℝ)) ∧ (/- fact hfg1.canonical.a1.G3M.HF -/ (-0.13594591580383125 : ℝ)) < (/- fact hfg1.canonical.a1.G3M.W10 -/ (-0.012337587848092246 : ℝ)) ∧ (/- fact hfg1.canonical.a1.G3M.HF -/ (-0.13594591580383125 : ℝ)) < (/- fact hfg1.canonical.a1.G1M.HF -/ (-0.023035035894214302 : ℝ)) ∧ (/- fact hfg1.canonical.a1.G1M.W10 -/ (-0.0016191374653177493 : ℝ)) < 0) := by norm_num [abs_lt, abs_le]

theorem hfg1_outer_pass_and_fails_canonical :
    ¬ (|(/- fact hfg1.canonical.G1M_sig -/ (0.8109233393557594 : ℝ))| ≤ 2 ∧ |(/- fact hfg1.canonical.G3M_sig -/ (0.5367806094538076 : ℝ))| ≤ 2 ∧ |(/- fact hfg1.canonical.G200_sig -/ (-0.031201691794263447 : ℝ))| ≤ 2 ∧ |(/- fact hfg1.canonical.G300_sig -/ (-0.1192564387810152 : ℝ))| ≤ 2 ∧ (/- fact hfg1.canonical.p -/ (0.0012786390934322845 : ℝ)) < 0.01) := by norm_num [abs_lt, abs_le]

theorem hfg1_depth_converged_canonical :
    ¬ (|(/- fact hfg1.canonical.HF345.D -/ (0.011400541234322305 : ℝ))| ≤ 2 * (/- fact hfg1.canonical.HF345.D_sig -/ (0.025036154690935262 : ℝ)) ∧ |(/- fact hfg1.canonical.HF460.D -/ (-0.00927525871689307 : ℝ))| ≤ 2 * (/- fact hfg1.canonical.HF460.D_sig -/ (0.03932490842626404 : ℝ)) ∧ (/- fact hfg1.canonical.HF345.chi2 -/ (45.5838561279099 : ℝ)) < (/- fact hfg1.canonical.chi2 -/ (82.99931581608021 : ℝ)) ∧ (/- fact hfg1.canonical.HF460.chi2 -/ (49.305459123637405 : ℝ)) < (/- fact hfg1.canonical.chi2 -/ (82.99931581608021 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi2_smallest_visible_difference_as_printed_canonical :
    ¬ (|2 * (/- fact ksi2.SKY.canonical.D_sig -/ (0.04797986605540283 : ℝ)) - (/- printed n d.canonical.SKY.twoD 2 -/ (0.10 : ℝ))| < 0.005 ∧ |2 * (/- fact ksi2.BRIGHT.canonical.D_sig -/ (0.04527843457227407 : ℝ)) - (/- printed n d.canonical.BRIGHT.twoD 2 -/ (0.09 : ℝ))| < 0.005 ∧ |2 * (/- fact ksi2.ZED.canonical.D_sig -/ (0.055746365874854154 : ℝ)) - (/- printed n d.canonical.ZED.twoD 2 -/ (0.11 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem ladder_HF_passes_and_drops_canonical :
    ¬ (|(/- fact ksy1.canonical.HF.g1m_sig -/ (0.1272903314516125 : ℝ))| ≤ 2 ∧ (/- fact ksy1.canonical.HF.D -/ (-0.1794051852787778 : ℝ)) < -(/- fact ksy1.rule.nsig_line -/ (2.0 : ℝ)) * (/- fact ksy1.canonical.HF.D_sig -/ (0.02624668608167229 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ladder_f20_sigma_distance_as_printed_canonical :
    ¬ (|(/- fact ksy1.canonical.f20.D -/ (-0.03837446658582602 : ℝ)) / (/- fact ksy1.canonical.f20.D_sig -/ (0.02492784157189999 : ℝ)) - (/- printed s d.canonical.f20.Dz None -/ (-1.5 : ℝ))| < 0.05) := by norm_num [abs_lt, abs_le]

theorem ladder_f30_sigma_distance_as_printed_canonical :
    ¬ (|(/- fact ksy1.canonical.f30.D -/ (-0.10149477257712057 : ℝ)) / (/- fact ksy1.canonical.f30.D_sig -/ (0.04436096844277724 : ℝ)) - (/- printed s d.canonical.f30.Dz None -/ (-2.3 : ℝ))| < 0.05) := by norm_num [abs_lt, abs_le]

theorem ladder_HF_sigma_distance_as_printed_canonical :
    ¬ (|(/- fact ksy1.canonical.HF.D -/ (-0.1794051852787778 : ℝ)) / (/- fact ksy1.canonical.HF.D_sig -/ (0.02624668608167229 : ℝ)) - (/- printed s d.canonical.HF.Dz None -/ (-6.8 : ℝ))| < 0.05) := by norm_num [abs_lt, abs_le]

theorem nulls_within_three_sigma_canonical :
    ¬ (|(/- fact ksy1.canonical.null.D -/ (-0.0041748086827488595 : ℝ))| < 3 * (/- fact ksy1.canonical.null.sigma -/ (0.030540417592158947 : ℝ)) ∧ |(/- fact ksi1.canonical.null.delta -/ (0.19333016306588885 : ℝ))| < 3 * (/- fact ksi1.canonical.null.sigma -/ (0.1320138107560324 : ℝ)) ∧ |(/- fact ksi2.null.canonical.D -/ (0.039387021350202334 : ℝ))| < 3 * (/- fact ksi2.null.canonical.sigma -/ (0.03984133997608286 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem t2_random_bound_as_printed_canonical :
    ¬ (|(/- fact ksy1.t2.canonical.amp -/ (-0.005533676912996166 : ℝ))| < 2 * (/- fact ksy1.t2.canonical.sigma -/ (0.1666610084511447 : ℝ)) ∧ |2 * (/- fact ksy1.t2.canonical.sigma -/ (0.1666610084511447 : ℝ)) / (/- fact ksy1.t2.canonical.gap -/ (1.1928234695150812 : ℝ)) - (/- printed n d.canonical.t2bound 2 -/ (0.28 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem hf_gate_still_fails_canonical :
    ¬ ((/- fact ksy1.canonical.HFadd.p -/ (3.9383882891812725e-05 : ℝ)) < 0.01 ∧ |(/- fact ksy1.canonical.HFadd.G1M_sig -/ (0.258102708658397 : ℝ))| ≤ 2 ∧ |(/- fact ksy1.canonical.HFadd.G3M_sig -/ (0.3131232911522577 : ℝ))| ≤ 2) := by norm_num [abs_lt, abs_le]

theorem ksi2_sky_same_in_both_halves_canonical :
    ¬ (|(/- fact ksi2.SKY.canonical.D -/ (-0.055854779428710505 : ℝ))| ≤ 2 * (/- fact ksi2.SKY.canonical.D_sig -/ (0.04797986605540283 : ℝ)) ∧ 2 < (/- fact ksi2.SKY.canonical.half1.g1m_sig -/ (4.218071956328214 : ℝ)) ∧ 2 < (/- fact ksi2.SKY.canonical.half2.g1m_sig -/ (6.316901101127057 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi2_bright_same_in_both_halves_canonical :
    ¬ (|(/- fact ksi2.BRIGHT.canonical.D -/ (-0.04747508849498344 : ℝ))| ≤ 2 * (/- fact ksi2.BRIGHT.canonical.D_sig -/ (0.04527843457227407 : ℝ)) ∧ 2 < (/- fact ksi2.BRIGHT.canonical.half1.g1m_sig -/ (4.411206572539359 : ℝ)) ∧ 2 < (/- fact ksi2.BRIGHT.canonical.half2.g1m_sig -/ (6.2801734144681705 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi2_zed_same_in_both_halves_canonical :
    ¬ (|(/- fact ksi2.ZED.canonical.D -/ (-0.054285328221228946 : ℝ))| ≤ 2 * (/- fact ksi2.ZED.canonical.D_sig -/ (0.055746365874854154 : ℝ)) ∧ 2 < (/- fact ksi2.ZED.canonical.half1.g1m_sig -/ (2.512674116393066 : ℝ)) ∧ 2 < (/- fact ksi2.ZED.canonical.half2.g1m_sig -/ (7.086018185850536 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi1_no_power_gap_unseeable_alt :
    ¬ ((/- fact ksi1.rule.gap -/ (0.185 : ℝ)) ≤ 2 * (/- fact ksi1.alt.DI_sig -/ (0.17769077293421925 : ℝ)) ∧ |2 * (/- fact ksi1.alt.DI_sig -/ (0.17769077293421925 : ℝ)) - (/- printed n d.alt.twoDI 2 -/ (0.36 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem ksi1_delta_C_as_printed_alt :
    ¬ ((/- fact ksi1.alt.DC -/ (-0.11235741382704531 : ℝ)) < 0 ∧ |(/- fact ksi1.alt.DC -/ (-0.11235741382704531 : ℝ)) / (/- fact ksi1.alt.DC_sig -/ (0.05437258703730003 : ℝ)) - (-(/- printed a d.alt.DCz None -/ (2.1 : ℝ)))| < 0.05 ∧ (/- fact ksi1.alt.DC -/ (-0.11235741382704531 : ℝ)) / (/- fact ksi1.alt.DC_sig -/ (0.05437258703730003 : ℝ)) > -3) := by norm_num [abs_lt, abs_le]

theorem ksi1_matched_within_two_sigma_alt :
    ¬ (|(/- fact ksi1.alt.M.g1m_sig -/ (-0.4326871831685951 : ℝ))| ≤ 2 ∧ (/- fact ksy1.alt.W10.g1m_sig -/ (7.358244308606443 : ℝ)) > 2) := by norm_num [abs_lt, abs_le]

theorem ksi1_w10_minus_matched_as_printed_alt :
    ¬ (|((/- fact ksy1.alt.W10.g1m -/ (0.1811721399048982 : ℝ)) - (/- fact ksi1.alt.M.g1m -/ (-0.028994310266513775 : ℝ))) - (/- printed n d.alt.w10_minus_M 2 -/ (0.21 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem nested_selections_fall_alt :
    ¬ ((/- fact ksy1.alt.f30.g1m -/ (0.07983872864078453 : ℝ)) < (/- fact ksy1.alt.f20.g1m -/ (0.1428781605004804 : ℝ)) ∧ (/- fact ksy1.alt.f20.g1m -/ (0.1428781605004804 : ℝ)) < (/- fact ksy1.alt.W10.g1m -/ (0.1811721399048982 : ℝ)) ∧ (/- fact ksy1.alt.HF.g1m -/ (0.0018370278447732593 : ℝ)) < (/- fact ksy1.alt.f30.g1m -/ (0.07983872864078453 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hfg1_split_adds_up_alt :
    ¬ (|(/- fact hfg1.alt.split.data -/ (-0.14538287426736354 : ℝ)) + (/- fact hfg1.alt.split.model -/ (-0.033952237792761394 : ℝ)) - (/- fact hfg1.alt.split.D -/ (-0.17933511206012492 : ℝ))| < 0.0005 ∧ |(/- fact hfg1.alt.split.D -/ (-0.17933511206012492 : ℝ)) - (/- fact ksy1.alt.HF.D -/ (-0.17933511206012492 : ℝ))| < 0.0005 ∧ (/- fact hfg1.alt.split.model -/ (-0.033952237792761394 : ℝ)) < 0 ∧ |(/- fact hfg1.alt.split.model -/ (-0.033952237792761394 : ℝ)) / (/- fact hfg1.alt.split.D -/ (-0.17933511206012492 : ℝ)) * 100 - (/- printed n d.alt.model_pct 0 -/ (19 : ℝ))| < 0.5) := by norm_num [abs_lt, abs_le]

theorem hfg1_neighbour_term_larger_for_HF_alt :
    ¬ ((/- fact hfg1.alt.a1.G1M.HF -/ (-0.022800035301960217 : ℝ)) < (/- fact hfg1.alt.a1.G1M.W10 -/ (-0.0015336318867485432 : ℝ)) ∧ (/- fact hfg1.alt.a1.G3M.HF -/ (-0.13682907683242435 : ℝ)) < (/- fact hfg1.alt.a1.G3M.W10 -/ (-0.012560218607647666 : ℝ)) ∧ (/- fact hfg1.alt.a1.G3M.HF -/ (-0.13682907683242435 : ℝ)) < (/- fact hfg1.alt.a1.G1M.HF -/ (-0.022800035301960217 : ℝ)) ∧ (/- fact hfg1.alt.a1.G1M.W10 -/ (-0.0015336318867485432 : ℝ)) < 0) := by norm_num [abs_lt, abs_le]

theorem hfg1_outer_pass_and_fails_alt :
    ¬ (|(/- fact hfg1.alt.G1M_sig -/ (0.7339753156499474 : ℝ))| ≤ 2 ∧ |(/- fact hfg1.alt.G3M_sig -/ (0.5195985452016441 : ℝ))| ≤ 2 ∧ |(/- fact hfg1.alt.G200_sig -/ (-0.5697695476113567 : ℝ))| ≤ 2 ∧ |(/- fact hfg1.alt.G300_sig -/ (-0.34302406679484226 : ℝ))| ≤ 2 ∧ (/- fact hfg1.alt.p -/ (0.0027128958025616203 : ℝ)) < 0.01) := by norm_num [abs_lt, abs_le]

theorem hfg1_depth_converged_alt :
    ¬ (|(/- fact hfg1.alt.HF345.D -/ (0.011399291381279323 : ℝ))| ≤ 2 * (/- fact hfg1.alt.HF345.D_sig -/ (0.025031771253178212 : ℝ)) ∧ |(/- fact hfg1.alt.HF460.D -/ (-0.00950250520766846 : ℝ))| ≤ 2 * (/- fact hfg1.alt.HF460.D_sig -/ (0.039325753508965194 : ℝ)) ∧ (/- fact hfg1.alt.HF345.chi2 -/ (44.23048397473301 : ℝ)) < (/- fact hfg1.alt.chi2 -/ (79.73507866378375 : ℝ)) ∧ (/- fact hfg1.alt.HF460.chi2 -/ (47.83296920202814 : ℝ)) < (/- fact hfg1.alt.chi2 -/ (79.73507866378375 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi2_smallest_visible_difference_as_printed_alt :
    ¬ (|2 * (/- fact ksi2.SKY.alt.D_sig -/ (0.04802387597571811 : ℝ)) - (/- printed n d.alt.SKY.twoD 2 -/ (0.10 : ℝ))| < 0.005 ∧ |2 * (/- fact ksi2.BRIGHT.alt.D_sig -/ (0.04532633158643102 : ℝ)) - (/- printed n d.alt.BRIGHT.twoD 2 -/ (0.09 : ℝ))| < 0.005 ∧ |2 * (/- fact ksi2.ZED.alt.D_sig -/ (0.055834356439400615 : ℝ)) - (/- printed n d.alt.ZED.twoD 2 -/ (0.11 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem ladder_HF_passes_and_drops_alt :
    ¬ (|(/- fact ksy1.alt.HF.g1m_sig -/ (0.046054213246370275 : ℝ))| ≤ 2 ∧ (/- fact ksy1.alt.HF.D -/ (-0.17933511206012492 : ℝ)) < -(/- fact ksy1.rule.nsig_line -/ (2.0 : ℝ)) * (/- fact ksy1.alt.HF.D_sig -/ (0.02624636997640776 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ladder_f20_sigma_distance_as_printed_alt :
    ¬ (|(/- fact ksy1.alt.f20.D -/ (-0.03829397940441778 : ℝ)) / (/- fact ksy1.alt.f20.D_sig -/ (0.02492414524863928 : ℝ)) - (/- printed s d.alt.f20.Dz None -/ (-1.5 : ℝ))| < 0.05) := by norm_num [abs_lt, abs_le]

theorem ladder_f30_sigma_distance_as_printed_alt :
    ¬ (|(/- fact ksy1.alt.f30.D -/ (-0.10133341126411366 : ℝ)) / (/- fact ksy1.alt.f30.D_sig -/ (0.04435416606273708 : ℝ)) - (/- printed s d.alt.f30.Dz None -/ (-2.3 : ℝ))| < 0.05) := by norm_num [abs_lt, abs_le]

theorem ladder_HF_sigma_distance_as_printed_alt :
    ¬ (|(/- fact ksy1.alt.HF.D -/ (-0.17933511206012492 : ℝ)) / (/- fact ksy1.alt.HF.D_sig -/ (0.02624636997640776 : ℝ)) - (/- printed s d.alt.HF.Dz None -/ (-6.8 : ℝ))| < 0.05) := by norm_num [abs_lt, abs_le]

theorem nulls_within_three_sigma_alt :
    ¬ (|(/- fact ksy1.alt.null.D -/ (-0.00440348271638924 : ℝ))| < 3 * (/- fact ksy1.alt.null.sigma -/ (0.030563227994801247 : ℝ)) ∧ |(/- fact ksi1.alt.null.delta -/ (0.1936009333783633 : ℝ))| < 3 * (/- fact ksi1.alt.null.sigma -/ (0.13203939937126788 : ℝ)) ∧ |(/- fact ksi2.null.alt.D -/ (0.03900826019350029 : ℝ))| < 3 * (/- fact ksi2.null.alt.sigma -/ (0.03990220247763084 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem t2_random_bound_as_printed_alt :
    ¬ (|(/- fact ksy1.t2.alt.amp -/ (-0.005533676912996166 : ℝ))| < 2 * (/- fact ksy1.t2.alt.sigma -/ (0.1666610084511447 : ℝ)) ∧ |2 * (/- fact ksy1.t2.alt.sigma -/ (0.1666610084511447 : ℝ)) / (/- fact ksy1.t2.alt.gap -/ (1.181578110514891 : ℝ)) - (/- printed n d.alt.t2bound 2 -/ (0.28 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem hf_gate_still_fails_alt :
    ¬ ((/- fact ksy1.alt.HFadd.p -/ (0.00010258396466148676 : ℝ)) < 0.01 ∧ |(/- fact ksy1.alt.HFadd.G1M_sig -/ (0.17650618241075483 : ℝ))| ≤ 2 ∧ |(/- fact ksy1.alt.HFadd.G3M_sig -/ (0.2923820945555081 : ℝ))| ≤ 2) := by norm_num [abs_lt, abs_le]

theorem ksi2_sky_same_in_both_halves_alt :
    ¬ (|(/- fact ksi2.SKY.alt.D -/ (-0.05597764437429212 : ℝ))| ≤ 2 * (/- fact ksi2.SKY.alt.D_sig -/ (0.04802387597571811 : ℝ)) ∧ 2 < (/- fact ksi2.SKY.alt.half1.g1m_sig -/ (4.136359617996736 : ℝ)) ∧ 2 < (/- fact ksi2.SKY.alt.half2.g1m_sig -/ (6.237142481908802 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi2_bright_same_in_both_halves_alt :
    ¬ (|(/- fact ksi2.BRIGHT.alt.D -/ (-0.04697371508152634 : ℝ))| ≤ 2 * (/- fact ksi2.BRIGHT.alt.D_sig -/ (0.04532633158643102 : ℝ)) ∧ 2 < (/- fact ksi2.BRIGHT.alt.half1.g1m_sig -/ (4.340541474284699 : ℝ)) ∧ 2 < (/- fact ksi2.BRIGHT.alt.half2.g1m_sig -/ (6.191028191440619 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi2_zed_same_in_both_halves_alt :
    ¬ (|(/- fact ksi2.ZED.alt.D -/ (-0.05377455422995192 : ℝ))| ≤ 2 * (/- fact ksi2.ZED.alt.D_sig -/ (0.055834356439400615 : ℝ)) ∧ 2 < (/- fact ksi2.ZED.alt.half1.g1m_sig -/ (2.4660069345052658 : ℝ)) ∧ 2 < (/- fact ksi2.ZED.alt.half2.g1m_sig -/ (6.982774031659999 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem hf_canonical_inner_group_fails :
    ¬ (2 < (/- fact ksy1.canonical.HFadd.G100_sig -/ (2.561910767025171 : ℝ)) ∧ (/- fact ksy1.alt.HFadd.G100_sig -/ (1.5771059915081616 : ℝ)) < 2) := by norm_num [abs_lt, abs_le]

theorem ksi2_sky_halves_add_to_w10 :
    ¬ ((/- fact ksi2.SKY.n1 -/ (90804.0 : ℝ)) + (/- fact ksi2.SKY.n2 -/ (90673.0 : ℝ)) = (/- fact ksy1.n.W10 -/ (181477.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi2_bright_halves_add_to_w10 :
    ¬ ((/- fact ksi2.BRIGHT.n1 -/ (64720.0 : ℝ)) + (/- fact ksi2.BRIGHT.n2 -/ (116757.0 : ℝ)) = (/- fact ksy1.n.W10 -/ (181477.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ksi2_zed_halves_add_to_w10 :
    ¬ ((/- fact ksi2.ZED.n1 -/ (48768.0 : ℝ)) + (/- fact ksi2.ZED.n2 -/ (132709.0 : ℝ)) = (/- fact ksy1.n.W10 -/ (181477.0 : ℝ))) := by norm_num [abs_lt, abs_le]

end KIL1
