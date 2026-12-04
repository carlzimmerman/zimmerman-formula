/-
DR4FIRST1: Lean certificate for the arithmetic of the comparisons the DR4FIRST1 note prints, and nothing else.
Every literal is a number printed in the note (copied verbatim from the lane's RESULT.md), a half unit of a printed
last digit, or 0, 1, -1, 2, 100. Each theorem is preceded by the lane it belongs to (`-- lane ID`). It certifies that
printed sigma distances, ratios and differences are consistent with their printed inputs under rounding, and the
printed threshold comparisons. It certifies nothing about the physics, the lanes' code or their twins.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
-/
import Mathlib

namespace DR4FIRST1

-- lane QAC1: printed 3.92 is consistent with (2.668 - 2.199) / 0.120 under half a unit of every printed last digit
theorem QAC1_d_formB_canonical :
    ¬ ((((2.668 : ℝ) - (0.0005 : ℝ)) - ((2.199 : ℝ) + (0.0005 : ℝ))) / ((0.120 : ℝ) + (0.0005 : ℝ)) ≤ ((3.92 : ℝ) + (0.005 : ℝ)) ∧ ((3.92 : ℝ) - (0.005 : ℝ)) ≤ (((2.668 : ℝ) + (0.0005 : ℝ)) - ((2.199 : ℝ) - (0.0005 : ℝ))) / ((0.120 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane QAC1: printed 3.08 is consistent with (2.668 - 2.299) / 0.120 under half a unit of every printed last digit
theorem QAC1_d_formB_alt :
    ¬ ((((2.668 : ℝ) - (0.0005 : ℝ)) - ((2.299 : ℝ) + (0.0005 : ℝ))) / ((0.120 : ℝ) + (0.0005 : ℝ)) ≤ ((3.08 : ℝ) + (0.005 : ℝ)) ∧ ((3.08 : ℝ) - (0.005 : ℝ)) ≤ (((2.668 : ℝ) + (0.0005 : ℝ)) - ((2.299 : ℝ) - (0.0005 : ℝ))) / ((0.120 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane QAC1: printed 1.25 is consistent with (2.668 - 2.519) / 0.120 under half a unit of every printed last digit
theorem QAC1_d_lcdm :
    ¬ ((((2.668 : ℝ) - (0.0005 : ℝ)) - ((2.519 : ℝ) + (0.0005 : ℝ))) / ((0.120 : ℝ) + (0.0005 : ℝ)) ≤ ((1.25 : ℝ) + (0.005 : ℝ)) ∧ ((1.25 : ℝ) - (0.005 : ℝ)) ≤ (((2.668 : ℝ) + (0.0005 : ℝ)) - ((2.519 : ℝ) - (0.0005 : ℝ))) / ((0.120 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane QAC1: 3 <= 3.92 as printed
theorem QAC1_formB_canonical_at_least_3 :
    ¬ ((3 : ℝ) ≤ (3.92 : ℝ)) := by
  norm_num [abs_lt]

-- lane QAC1: 3 <= 3.08 as printed
theorem QAC1_formB_alt_at_least_3 :
    ¬ ((3 : ℝ) ≤ (3.08 : ℝ)) := by
  norm_num [abs_lt]

-- lane QAC1: 1.25 <= 2 as printed
theorem QAC1_lcdm_at_most_2 :
    ¬ ((1.25 : ℝ) ≤ (2 : ℝ)) := by
  norm_num [abs_lt]

-- lane KZD1: printed 2.8 is consistent with (1.362 - 1.237) / 0.046 under half a unit of every printed last digit
theorem KZD1_H_above_halo_band :
    ¬ ((((1.362 : ℝ) - (0.0005 : ℝ)) - ((1.237 : ℝ) + (0.0005 : ℝ))) / ((0.046 : ℝ) + (0.0005 : ℝ)) ≤ ((2.8 : ℝ) + (0.05 : ℝ)) ∧ ((2.8 : ℝ) - (0.05 : ℝ)) ≤ (((1.362 : ℝ) + (0.0005 : ℝ)) - ((1.237 : ℝ) - (0.0005 : ℝ))) / ((0.046 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane KZD1: printed 3.2 is consistent with (1.362 - 1.216) / 0.046 under half a unit of every printed last digit
theorem KZD1_H_above_RMv :
    ¬ ((((1.362 : ℝ) - (0.0005 : ℝ)) - ((1.216 : ℝ) + (0.0005 : ℝ))) / ((0.046 : ℝ) + (0.0005 : ℝ)) ≤ ((3.2 : ℝ) + (0.05 : ℝ)) ∧ ((3.2 : ℝ) - (0.05 : ℝ)) ≤ (((1.362 : ℝ) + (0.0005 : ℝ)) - ((1.216 : ℝ) - (0.0005 : ℝ))) / ((0.046 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane KZD1: 1.362 - 1.237 < 0.18 for every value within rounding
theorem KZD1_parallax_shift_above_halo_gap :
    ¬ (((1.362 : ℝ) + (0.0005 : ℝ)) - ((1.237 : ℝ) - (0.0005 : ℝ)) < (0.18 : ℝ)) := by
  norm_num [abs_lt]

-- lane KZD1: 1.362 - 1.216 < 0.18 for every value within rounding
theorem KZD1_parallax_shift_above_RMv_gap :
    ¬ (((1.362 : ℝ) + (0.0005 : ℝ)) - ((1.216 : ℝ) - (0.0005 : ℝ)) < (0.18 : ℝ)) := by
  norm_num [abs_lt]

-- lane KZD1: 0.18 < 0.27 as printed
theorem KZD1_estimator_shift_above_parallax_shift :
    ¬ ((0.18 : ℝ) < (0.27 : ℝ)) := by
  norm_num [abs_lt]

-- lane OCR1: printed 2.82 is consistent with (+0.090 - -0.0866) / 0.063 under half a unit of every printed last digit
theorem OCR1_dB_canonical :
    ¬ ((((0.090 : ℝ) - (0.0005 : ℝ)) - (((-0.0866) : ℝ) + (0.00005 : ℝ))) / ((0.063 : ℝ) + (0.0005 : ℝ)) ≤ ((2.82 : ℝ) + (0.005 : ℝ)) ∧ ((2.82 : ℝ) - (0.005 : ℝ)) ≤ (((0.090 : ℝ) + (0.0005 : ℝ)) - (((-0.0866) : ℝ) - (0.00005 : ℝ))) / ((0.063 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane OCR1: printed 2.72 is consistent with (+0.090 - -0.0806) / 0.063 under half a unit of every printed last digit
theorem OCR1_dB_alt :
    ¬ ((((0.090 : ℝ) - (0.0005 : ℝ)) - (((-0.0806) : ℝ) + (0.00005 : ℝ))) / ((0.063 : ℝ) + (0.0005 : ℝ)) ≤ ((2.72 : ℝ) + (0.005 : ℝ)) ∧ ((2.72 : ℝ) - (0.005 : ℝ)) ≤ (((0.090 : ℝ) + (0.0005 : ℝ)) - (((-0.0806) : ℝ) - (0.00005 : ℝ))) / ((0.063 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane OCR1: printed 3.27 is consistent with (+0.090 - -0.1151) / 0.063 under half a unit of every printed last digit
theorem OCR1_dL :
    ¬ ((((0.090 : ℝ) - (0.0005 : ℝ)) - (((-0.1151) : ℝ) + (0.00005 : ℝ))) / ((0.063 : ℝ) + (0.0005 : ℝ)) ≤ ((3.27 : ℝ) + (0.005 : ℝ)) ∧ ((3.27 : ℝ) - (0.005 : ℝ)) ≤ (((0.090 : ℝ) + (0.0005 : ℝ)) - (((-0.1151) : ℝ) - (0.00005 : ℝ))) / ((0.063 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane OCR1: 2 < 2.82 as printed
theorem OCR1_dB_canonical_above_2 :
    ¬ ((2 : ℝ) < (2.82 : ℝ)) := by
  norm_num [abs_lt]

-- lane OCR1: 2 < 2.72 as printed
theorem OCR1_dB_alt_above_2 :
    ¬ ((2 : ℝ) < (2.72 : ℝ)) := by
  norm_num [abs_lt]

-- lane OCR1: 3 <= 3.27 as printed
theorem OCR1_dL_at_least_3 :
    ¬ ((3 : ℝ) ≤ (3.27 : ℝ)) := by
  norm_num [abs_lt]

-- lane OCR1: printed 0.25 is consistent with 1 * +0.090 + -1 * -0.157 under half a unit of every printed last digit
theorem OCR1_HR_minus_HB :
    ¬ ((((0.090 : ℝ) - (0.0005 : ℝ)) + (-1 : ℝ) * (((-0.157) : ℝ) + (0.0005 : ℝ))) ≤ ((0.25 : ℝ) + (0.005 : ℝ)) ∧ ((0.25 : ℝ) - (0.005 : ℝ)) ≤ (((0.090 : ℝ) + (0.0005 : ℝ)) + (-1 : ℝ) * (((-0.157) : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane OCR1: printed 3.0 is consistent with (+0.090 - -0.157) / sqrt(0.063^2 + 0.053^2) under half a unit of every printed last digit (squared form)
theorem OCR1_HR_minus_HB_sigma :
    ¬ ((((0.090 : ℝ) - (0.0005 : ℝ)) - (((-0.157) : ℝ) + (0.0005 : ℝ))) * (((0.090 : ℝ) - (0.0005 : ℝ)) - (((-0.157) : ℝ) + (0.0005 : ℝ))) ≤ ((3.0 : ℝ) + (0.05 : ℝ)) * ((3.0 : ℝ) + (0.05 : ℝ)) * (((0.063 : ℝ) + (0.0005 : ℝ)) * ((0.063 : ℝ) + (0.0005 : ℝ)) + ((0.053 : ℝ) + (0.0005 : ℝ)) * ((0.053 : ℝ) + (0.0005 : ℝ))) ∧ ((3.0 : ℝ) - (0.05 : ℝ)) * ((3.0 : ℝ) - (0.05 : ℝ)) * (((0.063 : ℝ) - (0.0005 : ℝ)) * ((0.063 : ℝ) - (0.0005 : ℝ)) + ((0.053 : ℝ) - (0.0005 : ℝ)) * ((0.053 : ℝ) - (0.0005 : ℝ))) ≤ (((0.090 : ℝ) + (0.0005 : ℝ)) - (((-0.157) : ℝ) - (0.0005 : ℝ))) * (((0.090 : ℝ) + (0.0005 : ℝ)) - (((-0.157) : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane BMS1: printed 4 % is consistent with 100 * (1 - 0.958) under rounding
theorem BMS1_r_four_percent_below :
    ¬ (((1 : ℝ) - ((0.958 : ℝ) + (0.0005 : ℝ))) * (100 : ℝ) ≤ ((4 : ℝ) + (0.5 : ℝ)) ∧ ((4 : ℝ) - (0.5 : ℝ)) ≤ ((1 : ℝ) - ((0.958 : ℝ) - (0.0005 : ℝ))) * (100 : ℝ)) := by
  norm_num [abs_lt]

-- lane BMS1: printed 7,194 is consistent with 1 * 7,416 + -1 * 222 under half a unit of every printed last digit
theorem BMS1_veto_count :
    ¬ (((7416 : ℝ) + (-1 : ℝ) * (222 : ℝ)) ≤ (7194 : ℝ) ∧ (7194 : ℝ) ≤ ((7416 : ℝ) + (-1 : ℝ) * (222 : ℝ))) := by
  norm_num [abs_lt]

-- lane BMS1: printed -0.00 is consistent with (1.1375 - 1.1375) / 0.0475 under half a unit of every printed last digit
theorem BMS1_veto_shift_canonical :
    ¬ ((((1.1375 : ℝ) - (0.00005 : ℝ)) - ((1.1375 : ℝ) + (0.00005 : ℝ))) / ((0.0475 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.00) : ℝ) + (0.005 : ℝ)) ∧ (((-0.00) : ℝ) - (0.005 : ℝ)) ≤ (((1.1375 : ℝ) + (0.00005 : ℝ)) - ((1.1375 : ℝ) - (0.00005 : ℝ))) / ((0.0475 : ℝ) - (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane BMS1: printed -0.10 is consistent with (1.1525 - 1.1575) / 0.0487 under half a unit of every printed last digit
theorem BMS1_veto_shift_alt :
    ¬ ((((1.1525 : ℝ) - (0.00005 : ℝ)) - ((1.1575 : ℝ) + (0.00005 : ℝ))) / ((0.0487 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.10) : ℝ) + (0.005 : ℝ)) ∧ (((-0.10) : ℝ) - (0.005 : ℝ)) ≤ (((1.1525 : ℝ) + (0.00005 : ℝ)) - ((1.1575 : ℝ) - (0.00005 : ℝ))) / ((0.0487 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane RPC1: 0.95 <= 1.070 as printed
theorem RPC1_thermal_inside_window :
    ¬ ((0.95 : ℝ) ≤ (1.070 : ℝ)) := by
  norm_num [abs_lt]

-- lane RPC1: 0.955 <= 1.05 as printed
theorem RPC1_flat_inside_window :
    ¬ ((0.955 : ℝ) ≤ (1.05 : ℝ)) := by
  norm_num [abs_lt]

-- lane RPC1: printed 3 is consistent with (1.058 - 1) / 0.019 under half a unit of every printed last digit
theorem RPC1_mix_about_3_sigma_above_1 :
    ¬ ((((1.058 : ℝ) - (0.0005 : ℝ)) - (1 : ℝ)) / ((0.019 : ℝ) + (0.0005 : ℝ)) ≤ ((3 : ℝ) + (0.5 : ℝ)) ∧ ((3 : ℝ) - (0.5 : ℝ)) ≤ (((1.058 : ℝ) + (0.0005 : ℝ)) - (1 : ℝ)) / ((0.019 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane RPC1: (a - b) / s < 2 for every a, b, s within half a unit of the printed 1.058, 1.05, 0.019
theorem RPC1_mix_within_2_sigma_of_edge :
    ¬ ((((1.058 : ℝ) + (0.0005 : ℝ)) - ((1.05 : ℝ) - (0.005 : ℝ))) / ((0.019 : ℝ) - (0.0005 : ℝ)) < (2 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4UG1: printed +2.32 is consistent with (+0.109 - 0) / 0.047 under half a unit of every printed last digit
theorem DR4UG1_canonical_from_newton :
    ¬ ((((0.109 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.047 : ℝ) + (0.0005 : ℝ)) ≤ ((2.32 : ℝ) + (0.005 : ℝ)) ∧ ((2.32 : ℝ) - (0.005 : ℝ)) ≤ (((0.109 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.047 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4UG1: printed +2.75 is consistent with (+0.102 - 0) / 0.037 under half a unit of every printed last digit
theorem DR4UG1_alt_from_newton :
    ¬ ((((0.102 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.037 : ℝ) + (0.0005 : ℝ)) ≤ ((2.75 : ℝ) + (0.005 : ℝ)) ∧ ((2.75 : ℝ) - (0.005 : ℝ)) ≤ (((0.102 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.037 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4UG1: printed +0.77 is consistent with (+0.109 - 0.0725) / 0.047 under half a unit of every printed last digit
theorem DR4UG1_canonical_from_ceiling :
    ¬ ((((0.109 : ℝ) - (0.0005 : ℝ)) - ((0.0725 : ℝ) + (0.00005 : ℝ))) / ((0.047 : ℝ) + (0.0005 : ℝ)) ≤ ((0.77 : ℝ) + (0.005 : ℝ)) ∧ ((0.77 : ℝ) - (0.005 : ℝ)) ≤ (((0.109 : ℝ) + (0.0005 : ℝ)) - ((0.0725 : ℝ) - (0.00005 : ℝ))) / ((0.047 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4UG1: printed +0.33 is consistent with (+0.102 - 0.0900) / 0.037 under half a unit of every printed last digit
theorem DR4UG1_alt_from_ceiling :
    ¬ ((((0.102 : ℝ) - (0.0005 : ℝ)) - ((0.0900 : ℝ) + (0.00005 : ℝ))) / ((0.037 : ℝ) + (0.0005 : ℝ)) ≤ ((0.33 : ℝ) + (0.005 : ℝ)) ∧ ((0.33 : ℝ) - (0.005 : ℝ)) ≤ (((0.102 : ℝ) + (0.0005 : ℝ)) - ((0.0900 : ℝ) - (0.00005 : ℝ))) / ((0.037 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4UG1: printed -0.66 is consistent with (+0.109 - 0.140) / 0.047 under half a unit of every printed last digit
theorem DR4UG1_canonical_from_250pc :
    ¬ ((((0.109 : ℝ) - (0.0005 : ℝ)) - ((0.140 : ℝ) + (0.0005 : ℝ))) / ((0.047 : ℝ) - (0.0005 : ℝ)) ≤ (((-0.66) : ℝ) + (0.005 : ℝ)) ∧ (((-0.66) : ℝ) - (0.005 : ℝ)) ≤ (((0.109 : ℝ) + (0.0005 : ℝ)) - ((0.140 : ℝ) - (0.0005 : ℝ))) / ((0.047 : ℝ) + (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4UG1: printed -1.52 is consistent with (+0.102 - 0.159) / 0.037 under half a unit of every printed last digit
theorem DR4UG1_alt_from_250pc :
    ¬ ((((0.102 : ℝ) - (0.0005 : ℝ)) - ((0.159 : ℝ) + (0.0005 : ℝ))) / ((0.037 : ℝ) - (0.0005 : ℝ)) ≤ (((-1.52) : ℝ) + (0.005 : ℝ)) ∧ (((-1.52) : ℝ) - (0.005 : ℝ)) ≤ (((0.102 : ℝ) + (0.0005 : ℝ)) - ((0.159 : ℝ) - (0.0005 : ℝ))) / ((0.037 : ℝ) + (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4UG1: +2.32 < 3 as printed
theorem DR4UG1_canonical_below_3 :
    ¬ ((2.32 : ℝ) < (3 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4UG1: +2.75 < 3 as printed
theorem DR4UG1_alt_below_3 :
    ¬ ((2.75 : ℝ) < (3 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4UG1: 2 <= +2.32 as printed
theorem DR4UG1_canonical_not_within_2 :
    ¬ ((2 : ℝ) ≤ (2.32 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4UG1: 2 <= +2.75 as printed
theorem DR4UG1_alt_not_within_2 :
    ¬ ((2 : ℝ) ≤ (2.75 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4ML1: printed 5.3 is consistent with (+0.040 - 0) / 0.007 under half a unit of every printed last digit
theorem DR4ML1_rise_U_plus_V :
    ¬ ((((0.040 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.007 : ℝ) + (0.0005 : ℝ)) ≤ ((5.3 : ℝ) + (0.05 : ℝ)) ∧ ((5.3 : ℝ) - (0.05 : ℝ)) ≤ (((0.040 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.007 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4ML1: printed 2.0 is consistent with (+0.021 - 0) / 0.011 under half a unit of every printed last digit
theorem DR4ML1_rise_U :
    ¬ ((((0.021 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.011 : ℝ) + (0.0005 : ℝ)) ≤ ((2.0 : ℝ) + (0.05 : ℝ)) ∧ ((2.0 : ℝ) - (0.05 : ℝ)) ≤ (((0.021 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.011 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4ML1: printed 5.5 is consistent with (+0.055 - 0) / 0.010 under half a unit of every printed last digit
theorem DR4ML1_rise_V :
    ¬ ((((0.055 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.010 : ℝ) + (0.0005 : ℝ)) ≤ ((5.5 : ℝ) + (0.05 : ℝ)) ∧ ((5.5 : ℝ) - (0.05 : ℝ)) ≤ (((0.055 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.010 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4ML1: printed +2.34 is consistent with (+0.091 - 0) / 0.039 under half a unit of every printed last digit
theorem DR4ML1_U_after_from_newton_canonical :
    ¬ ((((0.091 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.039 : ℝ) + (0.0005 : ℝ)) ≤ ((2.34 : ℝ) + (0.005 : ℝ)) ∧ ((2.34 : ℝ) - (0.005 : ℝ)) ≤ (((0.091 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.039 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4ML1: printed +3.14 is consistent with (+0.092 - 0) / 0.029 under half a unit of every printed last digit
theorem DR4ML1_V_after_from_newton_canonical :
    ¬ ((((0.092 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.029 : ℝ) + (0.0005 : ℝ)) ≤ ((3.14 : ℝ) + (0.005 : ℝ)) ∧ ((3.14 : ℝ) - (0.005 : ℝ)) ≤ (((0.092 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.029 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane WMC1: printed +0.0633 is consistent with 1 * +0.0611 + -1 * -0.0022 under half a unit of every printed last digit
theorem WMC1_reduction :
    ¬ ((((0.0611 : ℝ) - (0.00005 : ℝ)) + (-1 : ℝ) * (((-0.0022) : ℝ) + (0.00005 : ℝ))) ≤ ((0.0633 : ℝ) + (0.00005 : ℝ)) ∧ ((0.0633 : ℝ) - (0.00005 : ℝ)) ≤ (((0.0611 : ℝ) + (0.00005 : ℝ)) + (-1 : ℝ) * (((-0.0022) : ℝ) - (0.00005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane WMC1: printed 6.2 is consistent with (+0.0633 - 0) / 0.0102 under half a unit of every printed last digit
theorem WMC1_reduction_sigma :
    ¬ ((((0.0633 : ℝ) - (0.00005 : ℝ)) - (0 : ℝ)) / ((0.0102 : ℝ) + (0.00005 : ℝ)) ≤ ((6.2 : ℝ) + (0.05 : ℝ)) ∧ ((6.2 : ℝ) - (0.05 : ℝ)) ≤ (((0.0633 : ℝ) + (0.00005 : ℝ)) - (0 : ℝ)) / ((0.0102 : ℝ) - (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane WMC1: 7 < 8 as printed
theorem WMC1_T1_below_mark :
    ¬ ((7 : ℝ) < (8 : ℝ)) := by
  norm_num [abs_lt]

-- lane WMC1: 3 < 8 as printed
theorem WMC1_T2_below_mark :
    ¬ ((3 : ℝ) < (8 : ℝ)) := by
  norm_num [abs_lt]

-- lane ASX1: printed +11.2 is consistent with (+0.097 - 0) / 0.009 under half a unit of every printed last digit
theorem ASX1_excess_noise_z :
    ¬ ((((0.097 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.009 : ℝ) + (0.0005 : ℝ)) ≤ ((11.2 : ℝ) + (0.05 : ℝ)) ∧ ((11.2 : ℝ) - (0.05 : ℝ)) ≤ (((0.097 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.009 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane ASX1: printed +7.8 is consistent with (+0.076 - 0) / 0.010 under half a unit of every printed last digit
theorem ASX1_ipd_harmonic_z :
    ¬ ((((0.076 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.010 : ℝ) + (0.0005 : ℝ)) ≤ ((7.8 : ℝ) + (0.05 : ℝ)) ∧ ((7.8 : ℝ) - (0.05 : ℝ)) ≤ (((0.076 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.010 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane ASX1: printed +7.8 is consistent with (+0.089 - 0) / 0.012 under half a unit of every printed last digit
theorem ASX1_sig35_z :
    ¬ ((((0.089 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.012 : ℝ) + (0.0005 : ℝ)) ≤ ((7.8 : ℝ) + (0.05 : ℝ)) ∧ ((7.8 : ℝ) - (0.05 : ℝ)) ≤ (((0.089 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.012 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane ASX1: printed +7.1 is consistent with (+0.086 - 0) / 0.012 under half a unit of every printed last digit
theorem ASX1_red_chi2_z :
    ¬ ((((0.086 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.012 : ℝ) + (0.0005 : ℝ)) ≤ ((7.1 : ℝ) + (0.05 : ℝ)) ∧ ((7.1 : ℝ) - (0.05 : ℝ)) ≤ (((0.086 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.012 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane ASX1: 3.82 < 4.7 as printed
theorem ASX1_sig24_above_line :
    ¬ ((3.82 : ℝ) < (4.7 : ℝ)) := by
  norm_num [abs_lt]

-- lane ASX1: 3.3 < 3.82 as printed
theorem ASX1_ampl35_below_line :
    ¬ ((3.3 : ℝ) < (3.82 : ℝ)) := by
  norm_num [abs_lt]

-- lane ASX1: |-0.2| < 3.82 as printed
theorem ASX1_k1_flat :
    ¬ (|((-0.2) : ℝ)| < (3.82 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4UX2: printed 3.7 is consistent with (+0.088 - 0) / 0.024 under half a unit of every printed last digit
theorem DR4UX2_combined_far_above_newton :
    ¬ ((((0.088 : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.024 : ℝ) + (0.0005 : ℝ)) ≤ ((3.7 : ℝ) + (0.05 : ℝ)) ∧ ((3.7 : ℝ) - (0.05 : ℝ)) ≤ (((0.088 : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.024 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4UX2: printed 2.05 is consistent with (+0.109 - -0.026) / sqrt(0.026^2 + 0.060^2) under half a unit of every printed last digit (squared form)
theorem DR4UX2_far_pools_differ :
    ¬ ((((0.109 : ℝ) - (0.0005 : ℝ)) - (((-0.026) : ℝ) + (0.0005 : ℝ))) * (((0.109 : ℝ) - (0.0005 : ℝ)) - (((-0.026) : ℝ) + (0.0005 : ℝ))) ≤ ((2.05 : ℝ) + (0.005 : ℝ)) * ((2.05 : ℝ) + (0.005 : ℝ)) * (((0.026 : ℝ) + (0.0005 : ℝ)) * ((0.026 : ℝ) + (0.0005 : ℝ)) + ((0.060 : ℝ) + (0.0005 : ℝ)) * ((0.060 : ℝ) + (0.0005 : ℝ))) ∧ ((2.05 : ℝ) - (0.005 : ℝ)) * ((2.05 : ℝ) - (0.005 : ℝ)) * (((0.026 : ℝ) - (0.0005 : ℝ)) * ((0.026 : ℝ) - (0.0005 : ℝ)) + ((0.060 : ℝ) - (0.0005 : ℝ)) * ((0.060 : ℝ) - (0.0005 : ℝ))) ≤ (((0.109 : ℝ) + (0.0005 : ℝ)) - (((-0.026) : ℝ) - (0.0005 : ℝ))) * (((0.109 : ℝ) + (0.0005 : ℝ)) - (((-0.026) : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4UX2: 9 < 12 as printed
theorem DR4UX2_TWV2_below_mark :
    ¬ ((9 : ℝ) < (12 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4UX2: 11 < 18 as printed
theorem DR4UX2_TWM_below_mark :
    ¬ ((11 : ℝ) < (18 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4SC1: -0.03 < +0.73 as printed
theorem DR4SC1_fixed_beats_boost_canonical_D :
    ¬ (((-0.03) : ℝ) < (0.73 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4SC1: +0.06 < +0.91 as printed
theorem DR4SC1_fixed_beats_boost_canonical_G :
    ¬ ((0.06 : ℝ) < (0.91 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4SC1: -0.00 < +0.71 as printed
theorem DR4SC1_fixed_beats_boost_alt_D :
    ¬ (((-0.00) : ℝ) < (0.71 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4SC1: +0.11 < +0.88 as printed
theorem DR4SC1_fixed_beats_boost_alt_G :
    ¬ ((0.11 : ℝ) < (0.88 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4SC1: -0.15 < +0.73 as printed
theorem DR4SC1_fixed_beats_companions_canonical_D :
    ¬ (((-0.15) : ℝ) < (0.73 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4SC1: -0.18 < +0.91 as printed
theorem DR4SC1_fixed_beats_companions_canonical_G :
    ¬ (((-0.18) : ℝ) < (0.91 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4SC1: -0.35 < +0.71 as printed
theorem DR4SC1_fixed_beats_companions_alt_D :
    ¬ (((-0.35) : ℝ) < (0.71 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4SC1: -0.23 < +0.88 as printed
theorem DR4SC1_fixed_beats_companions_alt_G :
    ¬ (((-0.23) : ℝ) < (0.88 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4NF1: printed +0.181 is consistent with 1 * 1.1525 + -1 * 0.9798 + -1 * 0.9750 + 1 * 0.9830 under half a unit of every printed last digit
theorem DR4NF1_gap_canonical :
    ¬ ((((1.1525 : ℝ) - (0.00005 : ℝ)) + (-1 : ℝ) * ((0.9798 : ℝ) + (0.00005 : ℝ)) + (-1 : ℝ) * ((0.9750 : ℝ) + (0.00005 : ℝ)) + ((0.9830 : ℝ) - (0.00005 : ℝ))) ≤ ((0.181 : ℝ) + (0.0005 : ℝ)) ∧ ((0.181 : ℝ) - (0.0005 : ℝ)) ≤ (((1.1525 : ℝ) + (0.00005 : ℝ)) + (-1 : ℝ) * ((0.9798 : ℝ) - (0.00005 : ℝ)) + (-1 : ℝ) * ((0.9750 : ℝ) - (0.00005 : ℝ)) + ((0.9830 : ℝ) + (0.00005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4NF1: printed +0.151 is consistent with 1 * 1.1475 + -1 * 0.9812 + -1 * 1.0025 + 1 * 0.9875 under half a unit of every printed last digit
theorem DR4NF1_gap_alt :
    ¬ ((((1.1475 : ℝ) - (0.00005 : ℝ)) + (-1 : ℝ) * ((0.9812 : ℝ) + (0.00005 : ℝ)) + (-1 : ℝ) * ((1.0025 : ℝ) + (0.00005 : ℝ)) + ((0.9875 : ℝ) - (0.00005 : ℝ))) ≤ ((0.151 : ℝ) + (0.0005 : ℝ)) ∧ ((0.151 : ℝ) - (0.0005 : ℝ)) ≤ (((1.1475 : ℝ) + (0.00005 : ℝ)) + (-1 : ℝ) * ((0.9812 : ℝ) - (0.00005 : ℝ)) + (-1 : ℝ) * ((1.0025 : ℝ) - (0.00005 : ℝ)) + ((0.9875 : ℝ) + (0.00005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4NF1: printed -1.15 is consistent with (-0.050 - 0) / 0.044 under half a unit of every printed last digit
theorem DR4NF1_slope_z_canonical :
    ¬ (((((-0.050) : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.044 : ℝ) - (0.0005 : ℝ)) ≤ (((-1.15) : ℝ) + (0.005 : ℝ)) ∧ (((-1.15) : ℝ) - (0.005 : ℝ)) ≤ ((((-0.050) : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.044 : ℝ) + (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4NF1: printed -1.28 is consistent with (-0.041 - 0) / 0.032 under half a unit of every printed last digit
theorem DR4NF1_slope_z_alt :
    ¬ (((((-0.041) : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.032 : ℝ) - (0.0005 : ℝ)) ≤ (((-1.28) : ℝ) + (0.005 : ℝ)) ∧ (((-1.28) : ℝ) - (0.005 : ℝ)) ≤ ((((-0.041) : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.032 : ℝ) + (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4AN2: printed -0.08 is consistent with (-0.004 - 0) / 0.054 under half a unit of every printed last digit
theorem DR4AN2_z_canonical :
    ¬ (((((-0.004) : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.054 : ℝ) - (0.0005 : ℝ)) ≤ (((-0.08) : ℝ) + (0.005 : ℝ)) ∧ (((-0.08) : ℝ) - (0.005 : ℝ)) ≤ ((((-0.004) : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.054 : ℝ) + (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4AN2: printed -0.53 is consistent with (-0.030 - 0) / 0.055 under half a unit of every printed last digit
theorem DR4AN2_z_alt :
    ¬ (((((-0.030) : ℝ) - (0.0005 : ℝ)) - (0 : ℝ)) / ((0.055 : ℝ) - (0.0005 : ℝ)) ≤ (((-0.53) : ℝ) + (0.005 : ℝ)) ∧ (((-0.53) : ℝ) - (0.005 : ℝ)) ≤ ((((-0.030) : ℝ) + (0.0005 : ℝ)) - (0 : ℝ)) / ((0.055 : ℝ) + (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4AN2: |-0.08| < 1 as printed
theorem DR4AN2_z_canonical_below_1 :
    ¬ (|((-0.08) : ℝ)| < (1 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4AN2: |-0.53| < 1 as printed
theorem DR4AN2_z_alt_below_1 :
    ¬ (|((-0.53) : ℝ)| < (1 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4EST1: printed +0.079 is consistent with 1 * +0.198 + -1 * +0.120 under half a unit of every printed last digit
theorem DR4EST1_diff_k1_canonical :
    ¬ ((((0.198 : ℝ) - (0.0005 : ℝ)) + (-1 : ℝ) * ((0.120 : ℝ) + (0.0005 : ℝ))) ≤ ((0.079 : ℝ) + (0.0005 : ℝ)) ∧ ((0.079 : ℝ) - (0.0005 : ℝ)) ≤ (((0.198 : ℝ) + (0.0005 : ℝ)) + (-1 : ℝ) * ((0.120 : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4EST1: printed +3.0 is consistent with (+0.198 - +0.120) / sqrt(0.016^2 + 0.021^2) under half a unit of every printed last digit (squared form)
theorem DR4EST1_diff_k1_canonical_sigma :
    ¬ ((((0.198 : ℝ) - (0.0005 : ℝ)) - ((0.120 : ℝ) + (0.0005 : ℝ))) * (((0.198 : ℝ) - (0.0005 : ℝ)) - ((0.120 : ℝ) + (0.0005 : ℝ))) ≤ ((3.0 : ℝ) + (0.05 : ℝ)) * ((3.0 : ℝ) + (0.05 : ℝ)) * (((0.016 : ℝ) + (0.0005 : ℝ)) * ((0.016 : ℝ) + (0.0005 : ℝ)) + ((0.021 : ℝ) + (0.0005 : ℝ)) * ((0.021 : ℝ) + (0.0005 : ℝ))) ∧ ((3.0 : ℝ) - (0.05 : ℝ)) * ((3.0 : ℝ) - (0.05 : ℝ)) * (((0.016 : ℝ) - (0.0005 : ℝ)) * ((0.016 : ℝ) - (0.0005 : ℝ)) + ((0.021 : ℝ) - (0.0005 : ℝ)) * ((0.021 : ℝ) - (0.0005 : ℝ))) ≤ (((0.198 : ℝ) + (0.0005 : ℝ)) - ((0.120 : ℝ) - (0.0005 : ℝ))) * (((0.198 : ℝ) + (0.0005 : ℝ)) - ((0.120 : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4EST1: printed +0.061 is consistent with 1 * +0.189 + -1 * +0.127 under half a unit of every printed last digit
theorem DR4EST1_diff_k1_alt :
    ¬ ((((0.189 : ℝ) - (0.0005 : ℝ)) + (-1 : ℝ) * ((0.127 : ℝ) + (0.0005 : ℝ))) ≤ ((0.061 : ℝ) + (0.0005 : ℝ)) ∧ ((0.061 : ℝ) - (0.0005 : ℝ)) ≤ (((0.189 : ℝ) + (0.0005 : ℝ)) + (-1 : ℝ) * ((0.127 : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4EST1: printed +2.3 is consistent with (+0.189 - +0.127) / sqrt(0.016^2 + 0.021^2) under half a unit of every printed last digit (squared form)
theorem DR4EST1_diff_k1_alt_sigma :
    ¬ ((((0.189 : ℝ) - (0.0005 : ℝ)) - ((0.127 : ℝ) + (0.0005 : ℝ))) * (((0.189 : ℝ) - (0.0005 : ℝ)) - ((0.127 : ℝ) + (0.0005 : ℝ))) ≤ ((2.3 : ℝ) + (0.05 : ℝ)) * ((2.3 : ℝ) + (0.05 : ℝ)) * (((0.016 : ℝ) + (0.0005 : ℝ)) * ((0.016 : ℝ) + (0.0005 : ℝ)) + ((0.021 : ℝ) + (0.0005 : ℝ)) * ((0.021 : ℝ) + (0.0005 : ℝ))) ∧ ((2.3 : ℝ) - (0.05 : ℝ)) * ((2.3 : ℝ) - (0.05 : ℝ)) * (((0.016 : ℝ) - (0.0005 : ℝ)) * ((0.016 : ℝ) - (0.0005 : ℝ)) + ((0.021 : ℝ) - (0.0005 : ℝ)) * ((0.021 : ℝ) - (0.0005 : ℝ))) ≤ (((0.189 : ℝ) + (0.0005 : ℝ)) - ((0.127 : ℝ) - (0.0005 : ℝ))) * (((0.189 : ℝ) + (0.0005 : ℝ)) - ((0.127 : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4EST1: printed -0.051 is consistent with 1 * +0.085 + -1 * +0.136 under half a unit of every printed last digit
theorem DR4EST1_diff_free_canonical :
    ¬ ((((0.085 : ℝ) - (0.0005 : ℝ)) + (-1 : ℝ) * ((0.136 : ℝ) + (0.0005 : ℝ))) ≤ (((-0.051) : ℝ) + (0.0005 : ℝ)) ∧ (((-0.051) : ℝ) - (0.0005 : ℝ)) ≤ (((0.085 : ℝ) + (0.0005 : ℝ)) + (-1 : ℝ) * ((0.136 : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4EST1: printed -0.9 is consistent with (+0.085 - +0.136) / sqrt(0.029^2 + 0.046^2) under half a unit of every printed last digit (squared form)
theorem DR4EST1_diff_free_canonical_sigma :
    ¬ ((((0.136 : ℝ) - (0.0005 : ℝ)) - ((0.085 : ℝ) + (0.0005 : ℝ))) * (((0.136 : ℝ) - (0.0005 : ℝ)) - ((0.085 : ℝ) + (0.0005 : ℝ))) ≤ ((0.9 : ℝ) + (0.05 : ℝ)) * ((0.9 : ℝ) + (0.05 : ℝ)) * (((0.029 : ℝ) + (0.0005 : ℝ)) * ((0.029 : ℝ) + (0.0005 : ℝ)) + ((0.046 : ℝ) + (0.0005 : ℝ)) * ((0.046 : ℝ) + (0.0005 : ℝ))) ∧ ((0.9 : ℝ) - (0.05 : ℝ)) * ((0.9 : ℝ) - (0.05 : ℝ)) * (((0.029 : ℝ) - (0.0005 : ℝ)) * ((0.029 : ℝ) - (0.0005 : ℝ)) + ((0.046 : ℝ) - (0.0005 : ℝ)) * ((0.046 : ℝ) - (0.0005 : ℝ))) ≤ (((0.136 : ℝ) + (0.0005 : ℝ)) - ((0.085 : ℝ) - (0.0005 : ℝ))) * (((0.136 : ℝ) + (0.0005 : ℝ)) - ((0.085 : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4EST1: printed -0.079 is consistent with 1 * +0.075 + -1 * +0.154 under half a unit of every printed last digit
theorem DR4EST1_diff_free_alt :
    ¬ ((((0.075 : ℝ) - (0.0005 : ℝ)) + (-1 : ℝ) * ((0.154 : ℝ) + (0.0005 : ℝ))) ≤ (((-0.079) : ℝ) + (0.0005 : ℝ)) ∧ (((-0.079) : ℝ) - (0.0005 : ℝ)) ≤ (((0.075 : ℝ) + (0.0005 : ℝ)) + (-1 : ℝ) * ((0.154 : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4EST1: printed -1.4 is consistent with (+0.075 - +0.154) / sqrt(0.028^2 + 0.048^2) under half a unit of every printed last digit (squared form)
theorem DR4EST1_diff_free_alt_sigma :
    ¬ ((((0.154 : ℝ) - (0.0005 : ℝ)) - ((0.075 : ℝ) + (0.0005 : ℝ))) * (((0.154 : ℝ) - (0.0005 : ℝ)) - ((0.075 : ℝ) + (0.0005 : ℝ))) ≤ ((1.4 : ℝ) + (0.05 : ℝ)) * ((1.4 : ℝ) + (0.05 : ℝ)) * (((0.028 : ℝ) + (0.0005 : ℝ)) * ((0.028 : ℝ) + (0.0005 : ℝ)) + ((0.048 : ℝ) + (0.0005 : ℝ)) * ((0.048 : ℝ) + (0.0005 : ℝ))) ∧ ((1.4 : ℝ) - (0.05 : ℝ)) * ((1.4 : ℝ) - (0.05 : ℝ)) * (((0.028 : ℝ) - (0.0005 : ℝ)) * ((0.028 : ℝ) - (0.0005 : ℝ)) + ((0.048 : ℝ) - (0.0005 : ℝ)) * ((0.048 : ℝ) - (0.0005 : ℝ))) ≤ (((0.154 : ℝ) + (0.0005 : ℝ)) - ((0.075 : ℝ) - (0.0005 : ℝ))) * (((0.154 : ℝ) + (0.0005 : ℝ)) - ((0.075 : ℝ) - (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4EST1: 0.62 < 0.80 as printed
theorem DR4EST1_TWM_250pc_canonical_below_mark :
    ¬ ((0.62 : ℝ) < (0.80 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4EST1: 0.67 < 0.80 as printed
theorem DR4EST1_TWM_250pc_alt_below_mark :
    ¬ ((0.67 : ℝ) < (0.80 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4EST1: 0.79 < 0.80 as printed
theorem DR4EST1_TWM_250pc_rb_below_mark :
    ¬ ((0.79 : ℝ) < (0.80 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4RV1: printed 0.015 is consistent with 1 * 1.015 + -1 * 1 under half a unit of every printed last digit
theorem DR4RV1_all_pm_offset :
    ¬ ((((1.015 : ℝ) - (0.0005 : ℝ)) + (-1 : ℝ) * (1 : ℝ)) ≤ ((0.015 : ℝ) + (0.0005 : ℝ)) ∧ ((0.015 : ℝ) - (0.0005 : ℝ)) ≤ (((1.015 : ℝ) + (0.0005 : ℝ)) + (-1 : ℝ) * (1 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4RV1: printed 0.094 is consistent with 2 * 0.047 under half a unit of every printed last digit
theorem DR4RV1_all_twice_rv_error :
    ¬ (((2 : ℝ) * ((0.047 : ℝ) - (0.0005 : ℝ))) ≤ ((0.094 : ℝ) + (0.0005 : ℝ)) ∧ ((0.094 : ℝ) - (0.0005 : ℝ)) ≤ ((2 : ℝ) * ((0.047 : ℝ) + (0.0005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4RV1: 0.015 < 0.094 as printed
theorem DR4RV1_all_no_power :
    ¬ ((0.015 : ℝ) < (0.094 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4RV1: 1.004 - 1 < 2 * 0.048 for every value within rounding
theorem DR4RV1_close_no_power :
    ¬ (((1.004 : ℝ) + (0.0005 : ℝ)) - (1 : ℝ) < (2 : ℝ) * ((0.048 : ℝ) - (0.0005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4RV1: 1.040 - 1 < 2 * 0.23 for every value within rounding
theorem DR4RV1_mid_no_power :
    ¬ (((1.040 : ℝ) + (0.0005 : ℝ)) - (1 : ℝ) < (2 : ℝ) * ((0.23 : ℝ) - (0.005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4KN1: printed 138.15 is consistent with 1 * 70.51 + 1 * 67.64 under half a unit of every printed last digit
theorem DR4KN1_sum_accel :
    ¬ ((((70.51 : ℝ) - (0.005 : ℝ)) + ((67.64 : ℝ) - (0.005 : ℝ))) ≤ ((138.15 : ℝ) + (0.005 : ℝ)) ∧ ((138.15 : ℝ) - (0.005 : ℝ)) ≤ (((70.51 : ℝ) + (0.005 : ℝ)) + ((67.64 : ℝ) + (0.005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4KN1: printed 136.97 is consistent with 1 * 70.16 + 1 * 66.81 under half a unit of every printed last digit
theorem DR4KN1_sum_speed :
    ¬ ((((70.16 : ℝ) - (0.005 : ℝ)) + ((66.81 : ℝ) - (0.005 : ℝ))) ≤ ((136.97 : ℝ) + (0.005 : ℝ)) ∧ ((136.97 : ℝ) - (0.005 : ℝ)) ≤ (((70.16 : ℝ) + (0.005 : ℝ)) + ((66.81 : ℝ) + (0.005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4KN1: printed 140.00 is consistent with 1 * 70.98 + 1 * 69.02 under half a unit of every printed last digit
theorem DR4KN1_sum_sep :
    ¬ ((((70.98 : ℝ) - (0.005 : ℝ)) + ((69.02 : ℝ) - (0.005 : ℝ))) ≤ ((140.00 : ℝ) + (0.005 : ℝ)) ∧ ((140.00 : ℝ) - (0.005 : ℝ)) ≤ (((70.98 : ℝ) + (0.005 : ℝ)) + ((69.02 : ℝ) + (0.005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4KN1: printed -1.18 is consistent with 1 * 136.97 + -1 * 138.15 under half a unit of every printed last digit
theorem DR4KN1_speed_minus_accel :
    ¬ ((((136.97 : ℝ) - (0.005 : ℝ)) + (-1 : ℝ) * ((138.15 : ℝ) + (0.005 : ℝ))) ≤ (((-1.18) : ℝ) + (0.005 : ℝ)) ∧ (((-1.18) : ℝ) - (0.005 : ℝ)) ≤ (((136.97 : ℝ) + (0.005 : ℝ)) + (-1 : ℝ) * ((138.15 : ℝ) - (0.005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4KN1: printed +1.85 is consistent with 1 * 140.00 + -1 * 138.15 under half a unit of every printed last digit
theorem DR4KN1_sep_minus_accel :
    ¬ ((((140.00 : ℝ) - (0.005 : ℝ)) + (-1 : ℝ) * ((138.15 : ℝ) + (0.005 : ℝ))) ≤ ((1.85 : ℝ) + (0.005 : ℝ)) ∧ ((1.85 : ℝ) - (0.005 : ℝ)) ≤ (((140.00 : ℝ) + (0.005 : ℝ)) + (-1 : ℝ) * ((138.15 : ℝ) - (0.005 : ℝ)))) := by
  norm_num [abs_lt]

-- lane DR4KN1: 10 < 15 as printed
theorem DR4KN1_TWN_canonical_over_limit :
    ¬ ((10 : ℝ) < (15 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4KN1: 70 < 80 as printed
theorem DR4KN1_TWX_U_below_limit :
    ¬ ((70 : ℝ) < (80 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4VAR1: printed -0.63 is consistent with (1.1075 - 1.1375) / 0.0475 under half a unit of every printed last digit
theorem DR4VAR1_A16b_canonical :
    ¬ ((((1.1075 : ℝ) - (0.00005 : ℝ)) - ((1.1375 : ℝ) + (0.00005 : ℝ))) / ((0.0475 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.63) : ℝ) + (0.005 : ℝ)) ∧ (((-0.63) : ℝ) - (0.005 : ℝ)) ≤ (((1.1075 : ℝ) + (0.00005 : ℝ)) - ((1.1375 : ℝ) - (0.00005 : ℝ))) / ((0.0475 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4VAR1: printed -0.92 is consistent with (1.1125 - 1.1575) / 0.0487 under half a unit of every printed last digit
theorem DR4VAR1_A16b_alt :
    ¬ ((((1.1125 : ℝ) - (0.00005 : ℝ)) - ((1.1575 : ℝ) + (0.00005 : ℝ))) / ((0.0487 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.92) : ℝ) + (0.005 : ℝ)) ∧ (((-0.92) : ℝ) - (0.005 : ℝ)) ≤ (((1.1125 : ℝ) + (0.00005 : ℝ)) - ((1.1575 : ℝ) - (0.00005 : ℝ))) / ((0.0487 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4VAR1: |-0.63| < 1 as printed
theorem DR4VAR1_A16b_canonical_below_sigma_fit :
    ¬ (|((-0.63) : ℝ)| < (1 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4VAR1: |-0.92| < 1 as printed
theorem DR4VAR1_A16b_alt_below_sigma_fit :
    ¬ (|((-0.92) : ℝ)| < (1 : ℝ)) := by
  norm_num [abs_lt]

-- lane DR4VAR1: printed -0.16 is consistent with (1.1300 - 1.1375) / 0.0475 under half a unit of every printed last digit
theorem DR4VAR1_V17b_canonical :
    ¬ ((((1.1300 : ℝ) - (0.00005 : ℝ)) - ((1.1375 : ℝ) + (0.00005 : ℝ))) / ((0.0475 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.16) : ℝ) + (0.005 : ℝ)) ∧ (((-0.16) : ℝ) - (0.005 : ℝ)) ≤ (((1.1300 : ℝ) + (0.00005 : ℝ)) - ((1.1375 : ℝ) - (0.00005 : ℝ))) / ((0.0475 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4VAR1: printed -0.31 is consistent with (1.1425 - 1.1575) / 0.0487 under half a unit of every printed last digit
theorem DR4VAR1_V17b_alt :
    ¬ ((((1.1425 : ℝ) - (0.00005 : ℝ)) - ((1.1575 : ℝ) + (0.00005 : ℝ))) / ((0.0487 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.31) : ℝ) + (0.005 : ℝ)) ∧ (((-0.31) : ℝ) - (0.005 : ℝ)) ≤ (((1.1425 : ℝ) + (0.00005 : ℝ)) - ((1.1575 : ℝ) - (0.00005 : ℝ))) / ((0.0487 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4VAR1: printed -0.42 is consistent with (1.1175 - 1.1375) / 0.0475 under half a unit of every printed last digit
theorem DR4VAR1_A17six_canonical :
    ¬ ((((1.1175 : ℝ) - (0.00005 : ℝ)) - ((1.1375 : ℝ) + (0.00005 : ℝ))) / ((0.0475 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.42) : ℝ) + (0.005 : ℝ)) ∧ (((-0.42) : ℝ) - (0.005 : ℝ)) ≤ (((1.1175 : ℝ) + (0.00005 : ℝ)) - ((1.1375 : ℝ) - (0.00005 : ℝ))) / ((0.0475 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane DR4VAR1: printed -0.77 is consistent with (1.1200 - 1.1575) / 0.0487 under half a unit of every printed last digit
theorem DR4VAR1_A17six_alt :
    ¬ ((((1.1200 : ℝ) - (0.00005 : ℝ)) - ((1.1575 : ℝ) + (0.00005 : ℝ))) / ((0.0487 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.77) : ℝ) + (0.005 : ℝ)) ∧ (((-0.77) : ℝ) - (0.005 : ℝ)) ≤ (((1.1200 : ℝ) + (0.00005 : ℝ)) - ((1.1575 : ℝ) - (0.00005 : ℝ))) / ((0.0487 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane TWV1: printed 7,194 is consistent with 1 * 7,416 + -1 * 222 under half a unit of every printed last digit
theorem TWV1_V1_count :
    ¬ (((7416 : ℝ) + (-1 : ℝ) * (222 : ℝ)) ≤ (7194 : ℝ) ∧ (7194 : ℝ) ≤ ((7416 : ℝ) + (-1 : ℝ) * (222 : ℝ))) := by
  norm_num [abs_lt]

-- lane TWV1: printed 7,193 is consistent with 1 * 7,416 + -1 * 223 under half a unit of every printed last digit
theorem TWV1_R1_count :
    ¬ (((7416 : ℝ) + (-1 : ℝ) * (223 : ℝ)) ≤ (7193 : ℝ) ∧ (7193 : ℝ) ≤ ((7416 : ℝ) + (-1 : ℝ) * (223 : ℝ))) := by
  norm_num [abs_lt]

-- lane TWV1: printed 3.0 % is consistent with 100 * 222 / 7,416 under rounding
theorem TWV1_V1_share :
    ¬ ((222 : ℝ) / (7416 : ℝ) * (100 : ℝ) ≤ ((3.0 : ℝ) + (0.05 : ℝ)) ∧ ((3.0 : ℝ) - (0.05 : ℝ)) ≤ (222 : ℝ) / (7416 : ℝ) * (100 : ℝ)) := by
  norm_num [abs_lt]

-- lane TWV1: printed -0.16 is consistent with (1.1300 - 1.1375) / 0.0475 under half a unit of every printed last digit
theorem TWV1_R1_canonical_shift :
    ¬ ((((1.1300 : ℝ) - (0.00005 : ℝ)) - ((1.1375 : ℝ) + (0.00005 : ℝ))) / ((0.0475 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.16) : ℝ) + (0.005 : ℝ)) ∧ (((-0.16) : ℝ) - (0.005 : ℝ)) ≤ (((1.1300 : ℝ) + (0.00005 : ℝ)) - ((1.1375 : ℝ) - (0.00005 : ℝ))) / ((0.0475 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane TWV1: printed -0.41 is consistent with (1.1375 - 1.1575) / 0.0487 under half a unit of every printed last digit
theorem TWV1_R1_alt_shift :
    ¬ ((((1.1375 : ℝ) - (0.00005 : ℝ)) - ((1.1575 : ℝ) + (0.00005 : ℝ))) / ((0.0487 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.41) : ℝ) + (0.005 : ℝ)) ∧ (((-0.41) : ℝ) - (0.005 : ℝ)) ≤ (((1.1375 : ℝ) + (0.00005 : ℝ)) - ((1.1575 : ℝ) - (0.00005 : ℝ))) / ((0.0487 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane TWV1: printed -0.10 is consistent with (1.1525 - 1.1575) / 0.0487 under half a unit of every printed last digit
theorem TWV1_V1_alt_shift :
    ¬ ((((1.1525 : ℝ) - (0.00005 : ℝ)) - ((1.1575 : ℝ) + (0.00005 : ℝ))) / ((0.0487 : ℝ) - (0.00005 : ℝ)) ≤ (((-0.10) : ℝ) + (0.005 : ℝ)) ∧ (((-0.10) : ℝ) - (0.005 : ℝ)) ≤ (((1.1525 : ℝ) + (0.00005 : ℝ)) - ((1.1575 : ℝ) - (0.00005 : ℝ))) / ((0.0487 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane TWV1: printed 4,290 is consistent with 1 * 7,416 + -1 * 3,126 under half a unit of every printed last digit
theorem TWV1_I2_count :
    ¬ (((7416 : ℝ) + (-1 : ℝ) * (3126 : ℝ)) ≤ (4290 : ℝ) ∧ (4290 : ℝ) ≤ ((7416 : ℝ) + (-1 : ℝ) * (3126 : ℝ))) := by
  norm_num [abs_lt]

-- lane TWV1: printed 42 % is consistent with 100 * 3,126 / 7,416 under rounding
theorem TWV1_I2_share :
    ¬ ((3126 : ℝ) / (7416 : ℝ) * (100 : ℝ) ≤ ((42 : ℝ) + (0.5 : ℝ)) ∧ ((42 : ℝ) - (0.5 : ℝ)) ≤ (3126 : ℝ) / (7416 : ℝ) * (100 : ℝ)) := by
  norm_num [abs_lt]

-- lane TWV1: printed -1.26 is consistent with (1.0775 - 1.1375) / 0.0475 under half a unit of every printed last digit
theorem TWV1_I2_canonical_shift :
    ¬ ((((1.0775 : ℝ) - (0.00005 : ℝ)) - ((1.1375 : ℝ) + (0.00005 : ℝ))) / ((0.0475 : ℝ) - (0.00005 : ℝ)) ≤ (((-1.26) : ℝ) + (0.005 : ℝ)) ∧ (((-1.26) : ℝ) - (0.005 : ℝ)) ≤ (((1.0775 : ℝ) + (0.00005 : ℝ)) - ((1.1375 : ℝ) - (0.00005 : ℝ))) / ((0.0475 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane TWV1: printed -1.13 is consistent with (1.1025 - 1.1575) / 0.0487 under half a unit of every printed last digit
theorem TWV1_I2_alt_shift :
    ¬ ((((1.1025 : ℝ) - (0.00005 : ℝ)) - ((1.1575 : ℝ) + (0.00005 : ℝ))) / ((0.0487 : ℝ) - (0.00005 : ℝ)) ≤ (((-1.13) : ℝ) + (0.005 : ℝ)) ∧ (((-1.13) : ℝ) - (0.005 : ℝ)) ≤ (((1.1025 : ℝ) + (0.00005 : ℝ)) - ((1.1575 : ℝ) - (0.00005 : ℝ))) / ((0.0487 : ℝ) + (0.00005 : ℝ))) := by
  norm_num [abs_lt]

-- lane TWV1: |-1.26| < 2 as printed
theorem TWV1_I2_canonical_below_2 :
    ¬ (|((-1.26) : ℝ)| < (2 : ℝ)) := by
  norm_num [abs_lt]

-- lane TWV1: |-1.13| < 2 as printed
theorem TWV1_I2_alt_below_2 :
    ¬ (|((-1.13) : ℝ)| < (2 : ℝ)) := by
  norm_num [abs_lt]

end DR4FIRST1
