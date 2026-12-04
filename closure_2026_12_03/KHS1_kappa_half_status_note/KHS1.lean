/-
KHS1: Lean certificate for the comparisons the KHS1 note states, and nothing else.
Every number is a fact read from the cited lanes' committed files by KHS1_build.py (marked /- fact ID -/); KHS1_audit.py checks each against
KHS1_facts.json. It certifies the stated comparisons (each printed kappa differs from 1/2, counts add up, orderings,
sigma distances within rounding). It certifies nothing about the physics or the lanes' code.
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace KHS1

theorem kfp1_R1_not_half_and_in_range :
    (/- fact kfp1.R1.kappa -/ (1.7725 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact kfp1.range_lo -/ (0.2821 : ℝ)) ≤ (/- fact kfp1.R1.kappa -/ (1.7725 : ℝ)) ∧ (/- fact kfp1.R1.kappa -/ (1.7725 : ℝ)) ≤ (/- fact kfp1.range_hi -/ (2.8944 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kfp1_R2_not_half_and_in_range :
    (/- fact kfp1.R2.kappa -/ (1.4472 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact kfp1.range_lo -/ (0.2821 : ℝ)) ≤ (/- fact kfp1.R2.kappa -/ (1.4472 : ℝ)) ∧ (/- fact kfp1.R2.kappa -/ (1.4472 : ℝ)) ≤ (/- fact kfp1.range_hi -/ (2.8944 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kfp1_R3_not_half_and_in_range :
    (/- fact kfp1.R3.kappa -/ (2.8944 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact kfp1.range_lo -/ (0.2821 : ℝ)) ≤ (/- fact kfp1.R3.kappa -/ (2.8944 : ℝ)) ∧ (/- fact kfp1.R3.kappa -/ (2.8944 : ℝ)) ≤ (/- fact kfp1.range_hi -/ (2.8944 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kfp1_R4_not_half_and_in_range :
    (/- fact kfp1.R4.kappa -/ (0.9213 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact kfp1.range_lo -/ (0.2821 : ℝ)) ≤ (/- fact kfp1.R4.kappa -/ (0.9213 : ℝ)) ∧ (/- fact kfp1.R4.kappa -/ (0.9213 : ℝ)) ≤ (/- fact kfp1.range_hi -/ (2.8944 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kfp1_R5_not_half_and_in_range :
    (/- fact kfp1.R5.kappa -/ (0.2821 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact kfp1.range_lo -/ (0.2821 : ℝ)) ≤ (/- fact kfp1.R5.kappa -/ (0.2821 : ℝ)) ∧ (/- fact kfp1.R5.kappa -/ (0.2821 : ℝ)) ≤ (/- fact kfp1.range_hi -/ (2.8944 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kfp1_R6_not_half_and_in_range :
    (/- fact kfp1.R6.kappa -/ (1.4472 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact kfp1.range_lo -/ (0.2821 : ℝ)) ≤ (/- fact kfp1.R6.kappa -/ (1.4472 : ℝ)) ∧ (/- fact kfp1.R6.kappa -/ (1.4472 : ℝ)) ≤ (/- fact kfp1.range_hi -/ (2.8944 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kfp1_R7_not_half_and_in_range :
    (/- fact kfp1.R7.kappa -/ (1.0233 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact kfp1.range_lo -/ (0.2821 : ℝ)) ≤ (/- fact kfp1.R7.kappa -/ (1.0233 : ℝ)) ∧ (/- fact kfp1.R7.kappa -/ (1.0233 : ℝ)) ≤ (/- fact kfp1.range_hi -/ (2.8944 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem closed_form_kfp1_R1_kappa :
    |(/- fact kfp1.R1.kappa -/ (1.7725 : ℝ)) ^ 2 - Real.pi| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem closed_form_kfp1_R2_kappa :
    |3 * (/- fact kfp1.R2.kappa -/ (1.4472 : ℝ)) ^ 2 - 2 * Real.pi| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem closed_form_kfp1_R3_kappa :
    |3 * (/- fact kfp1.R3.kappa -/ (2.8944 : ℝ)) ^ 2 - 8 * Real.pi| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem closed_form_kfp1_R4_kappa :
    |3 * Real.pi * (/- fact kfp1.R4.kappa -/ (0.9213 : ℝ)) ^ 2 - 8| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem closed_form_kfp1_R5_kappa :
    |4 * Real.pi * (/- fact kfp1.R5.kappa -/ (0.2821 : ℝ)) ^ 2 - 1| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem closed_form_kfp1_R6_kappa :
    |3 * (/- fact kfp1.R6.kappa -/ (1.4472 : ℝ)) ^ 2 - 2 * Real.pi| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem closed_form_kfp1_R7_kappa :
    |3 * (/- fact kfp1.R7.kappa -/ (1.0233 : ℝ)) ^ 2 - Real.pi| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem closed_form_kvr1_R07_kappa_c :
    |3 * (/- fact kvr1.R07.kappa.c -/ (5.7888 : ℝ)) ^ 2 - 32 * Real.pi| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem closed_form_kvr1_R19_kappa_c :
    |3 * (/- fact kvr1.R19.kappa.c -/ (2.0467 : ℝ)) ^ 2 - 4 * Real.pi| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem closed_form_kav1_exp_c :
    |(/- fact kav1.exp.c -/ (3.545 : ℝ)) ^ 2 - 4 * Real.pi| < 0.003 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem kfp1_full_sky_is_R1 :
    (/- fact kfp1.C3.kappa -/ (1.7725 : ℝ)) = (/- fact kfp1.R1.kappa -/ (1.7725 : ℝ)) ∧ (/- fact kfp1.C3.kappa -/ (1.7725 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kfp1_range_excludes_half_only_by_value :
    (/- fact kfp1.range_lo -/ (0.2821 : ℝ)) < (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact rule.half -/ (0.5 : ℝ)) < (/- fact kfp1.range_hi -/ (2.8944 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kfp1_relativistic_speed_below_c :
    (/- fact kfp1.K3.v -/ (0.7454 : ℝ)) < (/- fact rule.one -/ (1.0 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kfp1_sqrt5_over_3 :
    |(/- fact kfp1.K3.v -/ (0.7454 : ℝ)) ^ 2 - 5 / 9| < 0.0002 := by norm_num [abs_lt, abs_le]

theorem kfp1_audit_clean_and_lean_ran :
    (/- fact kfp1.audit_failed -/ (0.0 : ℝ)) = 0 ∧ (/- fact kfp1.lean_exit -/ (0.0 : ℝ)) = 0 ∧ (/- fact kfp1.mutant_exit -/ (1.0 : ℝ)) ≠ 0 ∧ (/- fact kfp1.n_theorems -/ (32.0 : ℝ)) = 32 := by norm_num [abs_lt, abs_le]

theorem half_within_two_sigma_canonical :
    ((/- fact rule.half -/ (0.5 : ℝ)) - (/- fact meas.c -/ (0.417 : ℝ))) / (/- fact meas.c_err -/ (0.095 : ℝ)) < (/- fact rule.two -/ (2.0 : ℝ)) ∧ |((/- fact rule.half -/ (0.5 : ℝ)) - (/- fact meas.c -/ (0.417 : ℝ))) / (/- fact meas.c_err -/ (0.095 : ℝ)) - (/- fact pas.sig.c -/ (0.87 : ℝ))| < (/- fact rule.round -/ (0.006 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem half_within_two_sigma_alt :
    ((/- fact rule.half -/ (0.5 : ℝ)) - (/- fact meas.a -/ (0.345 : ℝ))) / (/- fact meas.a_err -/ (0.078 : ℝ)) < (/- fact rule.two -/ (2.0 : ℝ)) ∧ |((/- fact rule.half -/ (0.5 : ℝ)) - (/- fact meas.a -/ (0.345 : ℝ))) / (/- fact meas.a_err -/ (0.078 : ℝ)) - (/- fact pas.sig.a -/ (1.99 : ℝ))| < (/- fact rule.round -/ (0.006 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kvr1_R01_not_half :
    (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R01.kappa.c -/ (1.4472 : ℝ)) ∧ (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R01.kappa.a -/ (1.1975 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kvr1_R06_not_half :
    (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R06.kappa.c -/ (2.8944 : ℝ)) ∧ (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R06.kappa.a -/ (2.395 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kvr1_R07_not_half :
    (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R07.kappa.c -/ (5.7888 : ℝ)) ∧ (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R07.kappa.a -/ (4.79 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kvr1_R17_not_half :
    (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R17.kappa.c -/ (1.4472 : ℝ)) ∧ (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R17.kappa.a -/ (1.1975 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kvr1_R19_not_half :
    (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R19.kappa.c -/ (2.0467 : ℝ)) ∧ (/- fact rule.one -/ (1.0 : ℝ)) < (/- fact kvr1.R19.kappa.a -/ (1.6935 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kvr1_classes_add_to_nineteen :
    (/- fact kvr1.n_det -/ (5.0 : ℝ)) + 1 + (/- fact kvr1.n_menu -/ (5.0 : ℝ)) + (/- fact kvr1.n_trade -/ (4.0 : ℝ)) + (/- fact kvr1.n_no_number -/ (4.0 : ℝ)) = (/- fact kvr1.n_rules -/ (19.0 : ℝ)) ∧ (/- fact kvr1.n_rules -/ (19.0 : ℝ)) = 19 := by norm_num [abs_lt, abs_le]

theorem kvr1_not_independent_row_not_half :
    (/- fact kvr1.R09.kappa.c -/ (2.8944 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kvr1_menu_options_bracket_half :
    (/- fact kvr1.verlinde.c_lo -/ (0.4824 : ℝ)) < (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact rule.half -/ (0.5 : ℝ)) < (/- fact kvr1.verlinde.c_hi -/ (0.583 : ℝ)) ∧ (/- fact rule.half -/ (0.5 : ℝ)) < (/- fact kvr1.cube.c -/ (0.707 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kav1_rar_kernel_misses :
    (/- fact kav1.rar.c -/ (0.984 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact kav1.rar.a -/ (0.814 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kav1_exponential_carrier_misses :
    (/- fact kav1.exp.c -/ (3.545 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) ∧ (/- fact kav1.exp.a -/ (2.934 : ℝ)) ≠ (/- fact rule.half -/ (0.5 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kav1_needed_delta_is_32pi :
    |32 * Real.pi - (/- fact kav1.delta_need -/ (100.5 : ℝ))| < 0.06 := by rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

theorem kav1_rar_short_by_printed_factor :
    |(/- fact kav1.delta_need -/ (100.5 : ℝ)) / (/- fact kav1.delta_rar -/ (26.0 : ℝ)) - (/- fact kav1.delta_factor -/ (3.9 : ℝ))| < 0.05 ∧ (/- fact kav1.delta_rar -/ (26.0 : ℝ)) < (/- fact kav1.delta_need -/ (100.5 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kav1_checks_all_pass :
    (/- fact kav1.checks_pass -/ (20.0 : ℝ)) = (/- fact kav1.checks_all -/ (20.0 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kme1_half_landings_split :
    (/- fact kme1.n_half_consistent -/ (5.0 : ℝ)) + (/- fact kme1.n_half_inconsistent -/ (337.0 : ℝ)) = (/- fact kme1.n_half_all -/ (342.0 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kme1_all_five_trivialA :
    (/- fact kme1.n_trivialA -/ (5.0 : ℝ)) = (/- fact kme1.n_half_consistent -/ (5.0 : ℝ)) ∧ (/- fact kme1.n_nontrivial -/ (0.0 : ℝ)) = 0 ∧ (/- fact kme1.n_surplus -/ (0.0 : ℝ)) = 0 := by norm_num [abs_lt, abs_le]

theorem kme1_consistent_subset :
    (/- fact kme1.n_consistent -/ (538.0 : ℝ)) < (/- fact kme1.n_mutants -/ (151200.0 : ℝ)) ∧ (/- fact kme1.n_half_consistent -/ (5.0 : ℝ)) < (/- fact kme1.n_consistent -/ (538.0 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kme1_half_not_special :
    (/- fact kme1.n_half_consistent -/ (5.0 : ℝ)) < (/- fact kme1.null_mean -/ (5.28 : ℝ)) ∧ (/- fact kme1.decoy_half -/ (5.0 : ℝ)) < (/- fact kme1.decoy_2 -/ (10.0 : ℝ)) ∧ (/- fact kme1.decoy_2 -/ (10.0 : ℝ)) < (/- fact kme1.decoy_1 -/ (15.0 : ℝ)) ∧ (/- fact kme1.frozen_level -/ (0.0027 : ℝ)) < (/- fact kme1.null_p -/ (0.42 : ℝ)) := by norm_num [abs_lt, abs_le]

theorem kme1_lean_ran :
    (/- fact kme1.lean_exit -/ (0.0 : ℝ)) = 0 ∧ (/- fact kme1.mutant_exit -/ (1.0 : ℝ)) ≠ 0 := by norm_num [abs_lt, abs_le]

end KHS1
