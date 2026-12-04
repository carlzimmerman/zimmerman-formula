/-
FBL1: Lean certificate for the comparisons the FBL1 note states, and nothing else.
Every number is a fact read from the cited lanes' committed files by FBL1_build.py (marked /- fact ID -/); FBL1_audit.py checks each against
FBL1_facts.json. It certifies the stated comparisons (groups beyond the 2-sigma line, Z above 2, orderings, signs).
It certifies nothing about the physics or the lanes' code.
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace FBL1

theorem iso1_beyond_half_mpc_short_c :
    ¬ ((/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact iso1.c.g05_sig -/ (7.5 : ℝ)) ∧ (/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact iso1.c.g13_sig -/ (6.4 : ℝ)) ∧ (/- fact rule.zero -/ (0.0 : ℝ)) < (/- fact iso1.c.g05 -/ (0.185 : ℝ)) ∧ (/- fact rule.zero -/ (0.0 : ℝ)) < (/- fact iso1.c.g13 -/ (0.273 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem iso1_chi2_far_above_dof_c :
    ¬ ((/- fact rule.chi2_mult -/ (3.0 : ℝ)) * (/- fact rule.dof -/ (48.0 : ℝ)) < (/- fact iso1.c.chi2 -/ (199.1 : ℝ)) ∧ (/- fact rule.chi2_mult -/ (3.0 : ℝ)) * (/- fact rule.dof -/ (48.0 : ℝ)) < (/- fact iso1.fav.c.chi2 -/ (186.2 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem shortfall_grew_through_the_chain_c :
    ¬ ((/- fact fbr1.pre.c.g05 -/ (0.077 : ℝ)) < (/- fact fbr1.aud.c.g05 -/ (0.142 : ℝ)) ∧ (/- fact fbr1.aud.c.g05 -/ (0.142 : ℝ)) < (/- fact iso1.c.g05 -/ (0.185 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem fbr1_every_stage_beyond_line_c :
    ¬ ((/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact fbr1.pre.c.g05_sig -/ (3.3 : ℝ)) ∧ (/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact fbr1.aud.c.g05_sig -/ (6.2 : ℝ)) ∧ (/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact fbr1.fav.c.g05_sig -/ (5.7 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_fit_inadequate_c :
    ¬ (2 * (/- fact rule.dof -/ (48.0 : ℝ)) < (/- fact osk1.c.chi2 -/ (131.2 : ℝ)) ∧ (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact osk1.c.mlo -/ (1.399 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_overshoots_inside_c :
    ¬ ((/- fact osk1.c.g015 -/ (-0.052 : ℝ)) < (/- fact rule.zero -/ (0.0 : ℝ)) ∧ (/- fact osk1.c.g028 -/ (-0.062 : ℝ)) < (/- fact rule.zero -/ (0.0 : ℝ)) ∧ (/- fact osk1.c.g015_sig -/ (-2.3 : ℝ)) < -(/- fact rule.group_line -/ (2.0 : ℝ)) ∧ (/- fact osk1.c.g028_sig -/ (-2.7 : ℝ)) < -(/- fact rule.group_line -/ (2.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_still_short_outside_c :
    ¬ ((/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact osk1.c.g05_sig -/ (2.4 : ℝ)) ∧ (/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact osk1.c.g13_sig -/ (3.6 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_clusters_not_repaired_c :
    ¬ ((/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact osk1.z.c.f034.h672 -/ (2.59 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact osk1.z.c.f0615.h672 -/ (2.26 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact osk1.zhi.c.f034.h672 -/ (2.37 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact osk1.zhi.c.f0615.h672 -/ (2.03 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_clusters_moved_c :
    ¬ ((/- fact osk1.z.c.f034.h672 -/ (2.59 : ℝ)) < (/- fact osk1.z.m1.f034.h672 -/ (4.41 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_mass_budget_exceeded_c :
    ¬ ((/- fact rule.zero -/ (0.0 : ℝ)) < (/- fact osk1.budget.c.TA -/ (18.1 : ℝ)) ∧ (/- fact osk1.budget.c.TA -/ (18.1 : ℝ)) < (/- fact osk1.budget.c.TB -/ (31.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem crl1_upper_bound_worse_c :
    ¬ ((/- fact iso1.c.g05 -/ (0.185 : ℝ)) < (/- fact crl1.U.c.g05 -/ (0.194 : ℝ)) ∧ (/- fact iso1.c.chi2 -/ (199.1 : ℝ)) < (/- fact crl1.U.c.chi2 -/ (216.2 : ℝ)) ∧ (/- fact iso1.c.chi2 -/ (199.1 : ℝ)) < (/- fact crl1.M.c.chi2 -/ (214.7 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem crl1_outer_moves_little_c :
    ¬ ((/- fact iso1.c.g13 -/ (0.273 : ℝ)) - (/- fact crl1.U.c.g13 -/ (0.254 : ℝ)) ≤ (/- fact crl1.g13_move_max -/ (0.02 : ℝ)) ∧ (/- fact rule.zero -/ (0.0 : ℝ)) < (/- fact crl1.U.c.g13 -/ (0.254 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem crl1_best_fraction_fails_c :
    ¬ ((/- fact rule.chi2_mult -/ (3.0 : ℝ)) * (/- fact rule.dof -/ (48.0 : ℝ)) < (/- fact crl1.best.c.chi2 -/ (198.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_generous_shift_every_cell_above_line_c :
    ¬ ((/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.shiftgen.c.f034h672 -/ (2.69 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.shiftgen.c.f034h686 -/ (2.47 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.shiftgen.c.f0615h672 -/ (2.39 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.shiftgen.c.f0615h686 -/ (2.18 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_strict_above_generous_c :
    ¬ ((/- fact rtg13.shiftgen.c.f034h672 -/ (2.69 : ℝ)) < (/- fact rtg13.shiftstr.c.f034h672 -/ (3.56 : ℝ)) ∧ (/- fact rtg13.shiftgen.c.f034h686 -/ (2.47 : ℝ)) < (/- fact rtg13.shiftstr.c.f034h686 -/ (3.23 : ℝ)) ∧ (/- fact rtg13.shiftgen.c.f0615h672 -/ (2.39 : ℝ)) < (/- fact rtg13.shiftstr.c.f0615h672 -/ (3.28 : ℝ)) ∧ (/- fact rtg13.shiftgen.c.f0615h686 -/ (2.18 : ℝ)) < (/- fact rtg13.shiftstr.c.f0615h686 -/ (2.96 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_widened_h672_above_line_c :
    ¬ ((/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.widengen.c.f034h672 -/ (2.22 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.widengen.c.f0615h672 -/ (2.06 : ℝ)) ∧ (/- fact rtg13.widengen.c.f0615h686 -/ (2.0 : ℝ)) ≤ (/- fact rule.z_line -/ (2.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem iso1_beyond_half_mpc_short_a :
    ¬ ((/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact iso1.a.g05_sig -/ (7.4 : ℝ)) ∧ (/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact iso1.a.g13_sig -/ (6.4 : ℝ)) ∧ (/- fact rule.zero -/ (0.0 : ℝ)) < (/- fact iso1.a.g05 -/ (0.181 : ℝ)) ∧ (/- fact rule.zero -/ (0.0 : ℝ)) < (/- fact iso1.a.g13 -/ (0.272 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem iso1_chi2_far_above_dof_a :
    ¬ ((/- fact rule.chi2_mult -/ (3.0 : ℝ)) * (/- fact rule.dof -/ (48.0 : ℝ)) < (/- fact iso1.a.chi2 -/ (195.8 : ℝ)) ∧ (/- fact rule.chi2_mult -/ (3.0 : ℝ)) * (/- fact rule.dof -/ (48.0 : ℝ)) < (/- fact iso1.fav.a.chi2 -/ (189.4 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem shortfall_grew_through_the_chain_a :
    ¬ ((/- fact fbr1.pre.a.g05 -/ (0.074 : ℝ)) < (/- fact fbr1.aud.a.g05 -/ (0.139 : ℝ)) ∧ (/- fact fbr1.aud.a.g05 -/ (0.139 : ℝ)) < (/- fact iso1.a.g05 -/ (0.181 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem fbr1_every_stage_beyond_line_a :
    ¬ ((/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact fbr1.pre.a.g05_sig -/ (3.2 : ℝ)) ∧ (/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact fbr1.aud.a.g05_sig -/ (6.0 : ℝ)) ∧ (/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact fbr1.fav.a.g05_sig -/ (5.6 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_fit_inadequate_a :
    ¬ (2 * (/- fact rule.dof -/ (48.0 : ℝ)) < (/- fact osk1.a.chi2 -/ (135.2 : ℝ)) ∧ (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact osk1.a.mlo -/ (1.379 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_overshoots_inside_a :
    ¬ ((/- fact osk1.a.g015 -/ (-0.064 : ℝ)) < (/- fact rule.zero -/ (0.0 : ℝ)) ∧ (/- fact osk1.a.g028 -/ (-0.063 : ℝ)) < (/- fact rule.zero -/ (0.0 : ℝ)) ∧ (/- fact osk1.a.g015_sig -/ (-2.8 : ℝ)) < -(/- fact rule.group_line -/ (2.0 : ℝ)) ∧ (/- fact osk1.a.g028_sig -/ (-2.8 : ℝ)) < -(/- fact rule.group_line -/ (2.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_still_short_outside_a :
    ¬ ((/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact osk1.a.g05_sig -/ (2.6 : ℝ)) ∧ (/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact osk1.a.g13_sig -/ (3.7 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_clusters_not_repaired_a :
    ¬ ((/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact osk1.z.a.f034.h672 -/ (2.67 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact osk1.z.a.f0615.h672 -/ (2.34 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact osk1.zhi.a.f034.h672 -/ (2.45 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact osk1.zhi.a.f0615.h672 -/ (2.11 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_clusters_moved_a :
    ¬ ((/- fact osk1.z.a.f034.h672 -/ (2.67 : ℝ)) < (/- fact osk1.z.m1.f034.h672 -/ (4.41 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem osk1_mass_budget_exceeded_a :
    ¬ ((/- fact rule.zero -/ (0.0 : ℝ)) < (/- fact osk1.budget.a.TA -/ (19.5 : ℝ)) ∧ (/- fact osk1.budget.a.TA -/ (19.5 : ℝ)) < (/- fact osk1.budget.a.TB -/ (28.7 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem crl1_upper_bound_worse_a :
    ¬ ((/- fact iso1.a.g05 -/ (0.181 : ℝ)) < (/- fact crl1.U.a.g05 -/ (0.191 : ℝ)) ∧ (/- fact iso1.a.chi2 -/ (195.8 : ℝ)) < (/- fact crl1.U.a.chi2 -/ (212.8 : ℝ)) ∧ (/- fact iso1.a.chi2 -/ (195.8 : ℝ)) < (/- fact crl1.M.a.chi2 -/ (211.3 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem crl1_outer_moves_little_a :
    ¬ ((/- fact iso1.a.g13 -/ (0.272 : ℝ)) - (/- fact crl1.U.a.g13 -/ (0.254 : ℝ)) ≤ (/- fact crl1.g13_move_max -/ (0.02 : ℝ)) ∧ (/- fact rule.zero -/ (0.0 : ℝ)) < (/- fact crl1.U.a.g13 -/ (0.254 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem crl1_best_fraction_fails_a :
    ¬ ((/- fact rule.chi2_mult -/ (3.0 : ℝ)) * (/- fact rule.dof -/ (48.0 : ℝ)) < (/- fact crl1.best.a.chi2 -/ (195.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_generous_shift_every_cell_above_line_a :
    ¬ ((/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.shiftgen.a.f034h672 -/ (2.65 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.shiftgen.a.f034h686 -/ (2.43 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.shiftgen.a.f0615h672 -/ (2.36 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.shiftgen.a.f0615h686 -/ (2.15 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_strict_above_generous_a :
    ¬ ((/- fact rtg13.shiftgen.a.f034h672 -/ (2.65 : ℝ)) < (/- fact rtg13.shiftstr.a.f034h672 -/ (3.51 : ℝ)) ∧ (/- fact rtg13.shiftgen.a.f034h686 -/ (2.43 : ℝ)) < (/- fact rtg13.shiftstr.a.f034h686 -/ (3.18 : ℝ)) ∧ (/- fact rtg13.shiftgen.a.f0615h672 -/ (2.36 : ℝ)) < (/- fact rtg13.shiftstr.a.f0615h672 -/ (3.23 : ℝ)) ∧ (/- fact rtg13.shiftgen.a.f0615h686 -/ (2.15 : ℝ)) < (/- fact rtg13.shiftstr.a.f0615h686 -/ (2.91 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_widened_h672_above_line_a :
    ¬ ((/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.widengen.a.f034h672 -/ (2.18 : ℝ)) ∧ (/- fact rule.z_line -/ (2.0 : ℝ)) < (/- fact rtg13.widengen.a.f0615h672 -/ (2.03 : ℝ)) ∧ (/- fact rtg13.widengen.a.f0615h686 -/ (1.96 : ℝ)) ≤ (/- fact rule.z_line -/ (2.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_widened_easy_h686_just_below_line :
    ¬ ((/- fact rtg13.widengen.c.f0615h686_exact -/ (1.996 : ℝ)) < (/- fact rule.z_line -/ (2.0 : ℝ)) ∧ (/- fact rtg13.widengen.a.f0615h686 -/ (1.96 : ℝ)) < (/- fact rule.z_line -/ (2.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_widened_h672_margin_c :
    ¬ ((/- fact rtg13.widen_margin_lo -/ (0.03 : ℝ)) ≤ (/- fact rtg13.widengen.c.f0615h672 -/ (2.06 : ℝ)) - (/- fact rule.z_line -/ (2.0 : ℝ)) ∧ (/- fact rtg13.widengen.c.f0615h672 -/ (2.06 : ℝ)) - (/- fact rule.z_line -/ (2.0 : ℝ)) ≤ (/- fact rtg13.widen_margin_hi -/ (0.06 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_widened_h672_margin_a :
    ¬ ((/- fact rtg13.widen_margin_lo -/ (0.03 : ℝ)) ≤ (/- fact rtg13.widengen.a.f0615h672 -/ (2.03 : ℝ)) - (/- fact rule.z_line -/ (2.0 : ℝ)) ∧ (/- fact rtg13.widengen.a.f0615h672 -/ (2.03 : ℝ)) - (/- fact rule.z_line -/ (2.0 : ℝ)) ≤ (/- fact rtg13.widen_margin_hi -/ (0.06 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem fbr1_favourable_outer_group_short :
    ¬ ((/- fact rule.zero -/ (0.0 : ℝ)) < (/- fact fbr1.fav.c.g13 -/ (0.14 : ℝ)) ∧ (/- fact rule.group_line -/ (2.0 : ℝ)) < (/- fact fbr1.fav.c.g13_sig -/ (3.7 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_carriers_must_grow_to_reach_line :
    ¬ ((/- fact rule.one -/ (1.0 : ℝ)) < (/- fact rtg13.scale.shift.easy_lo -/ (1.09 : ℝ)) ∧ (/- fact rtg13.scale.shift.easy_hi -/ (1.11 : ℝ)) < (/- fact rtg13.scale.shift.head -/ (1.4 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rtg13_base_equals_osk1_base :
    ¬ (|(/- fact rtg13.z0.c -/ (4.408 : ℝ)) - (/- fact osk1.z.m1.f034.h672 -/ (4.41 : ℝ))| < 0.005) := by norm_num [abs_lt, abs_le]

theorem fbr1_krr1_truncated_further_short :
    ¬ ((/- fact fbr1.pre.c.g05 -/ (0.077 : ℝ)) < (/- fact fbr1.krr.c.g05 -/ (0.766 : ℝ)) ∧ (/- fact fbr1.fav.c.g05 -/ (0.139 : ℝ)) < (/- fact fbr1.unc.c.g05 -/ (0.343 : ℝ))) := by norm_num [abs_lt, abs_le]

end FBL1
