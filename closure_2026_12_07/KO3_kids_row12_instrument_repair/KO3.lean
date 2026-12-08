/-
KO3 certificate. Folder closure_2026_12_07/KO3_kids_row12_instrument_repair.
Word rule |d| <= 2 PASSES, d > 2 FAILS (data above); like for like Delta = d_B^2 - d_L^2 at +-4; Sidak line 3.745.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
-/
import Mathlib

theorem sidak_line : (1 : ℝ) - (1 - 0.00018) ^ 15 < 0.0027 := by norm_num
theorem kar3_canonical : (9709 / 3125 : ℚ) ≤ (3745 / 1000 : ℚ) := by norm_num
theorem dB_canonical_late_primary : (13667 / 100000 : ℚ) ^ 2 ≤ 4 * (18267 / 100000 : ℚ) ^ 2 := by norm_num
theorem dL_canonical_late_primary : 0 < (42931 / 100000 : ℚ) ∧ 4 * (4567 / 25000 : ℚ) ^ 2 < (42931 / 100000 : ℚ) ^ 2 := by norm_num
theorem dB_canonical_late_B1 : (29793 / 100000 : ℚ) ^ 2 ≤ 4 * (17927 / 100000 : ℚ) ^ 2 := by norm_num
theorem dL_canonical_late_B1 : 0 < (6667 / 12500 : ℚ) ∧ 4 * (2241 / 12500 : ℚ) ^ 2 < (6667 / 12500 : ℚ) ^ 2 := by norm_num
theorem lfl_canonical_late : (13667 / 100000 : ℚ) ^ 2 - (10733 / 25000 : ℚ) ^ 2 ≤ -4 * (4567 / 25000 : ℚ) ^ 2 := by norm_num
theorem dB_canonical_early_primary : 0 < (1087 / 3125 : ℚ) ∧ 4 * (3537 / 50000 : ℚ) ^ 2 < (1087 / 3125 : ℚ) ^ 2 := by norm_num
theorem dL_canonical_early_primary : 0 < (12871 / 20000 : ℚ) ∧ 4 * (3537 / 50000 : ℚ) ^ 2 < (12871 / 20000 : ℚ) ^ 2 := by norm_num
theorem dB_canonical_early_B1 : 0 < (28421 / 100000 : ℚ) ∧ 4 * (7613 / 100000 : ℚ) ^ 2 < (28421 / 100000 : ℚ) ^ 2 := by norm_num
theorem dL_canonical_early_B1 : 0 < (24569 / 50000 : ℚ) ∧ 4 * (7613 / 100000 : ℚ) ^ 2 < (24569 / 50000 : ℚ) ^ 2 := by norm_num
theorem lfl_canonical_early : (17393 / 50000 : ℚ) ^ 2 - (16089 / 25000 : ℚ) ^ 2 ≤ -4 * (3537 / 50000 : ℚ) ^ 2 := by norm_num
theorem kar3_alt : (9709 / 3125 : ℚ) ≤ (3745 / 1000 : ℚ) := by norm_num
theorem dB_alt_late_primary : (13729 / 100000 : ℚ) ^ 2 ≤ 4 * (18267 / 100000 : ℚ) ^ 2 := by norm_num
theorem dL_alt_late_primary : 0 < (21467 / 50000 : ℚ) ∧ 4 * (4567 / 25000 : ℚ) ^ 2 < (21467 / 50000 : ℚ) ^ 2 := by norm_num
theorem dB_alt_late_B1 : (2973 / 10000 : ℚ) ^ 2 ≤ 4 * (17927 / 100000 : ℚ) ^ 2 := by norm_num
theorem dL_alt_late_B1 : 0 < (2667 / 5000 : ℚ) ∧ 4 * (2241 / 12500 : ℚ) ^ 2 < (2667 / 5000 : ℚ) ^ 2 := by norm_num
theorem lfl_alt_late : (13729 / 100000 : ℚ) ^ 2 - (21467 / 50000 : ℚ) ^ 2 ≤ -4 * (4567 / 25000 : ℚ) ^ 2 := by norm_num
theorem dB_alt_early_primary : 0 < (87 / 250 : ℚ) ∧ 4 * (3537 / 50000 : ℚ) ^ 2 < (87 / 250 : ℚ) ^ 2 := by norm_num
theorem dL_alt_early_primary : 0 < (32179 / 50000 : ℚ) ∧ 4 * (3537 / 50000 : ℚ) ^ 2 < (32179 / 50000 : ℚ) ^ 2 := by norm_num
theorem dB_alt_early_B1 : 0 < (3541 / 12500 : ℚ) ∧ 4 * (7613 / 100000 : ℚ) ^ 2 < (3541 / 12500 : ℚ) ^ 2 := by norm_num
theorem dL_alt_early_B1 : 0 < (2457 / 5000 : ℚ) ∧ 4 * (7613 / 100000 : ℚ) ^ 2 < (2457 / 5000 : ℚ) ^ 2 := by norm_num
theorem lfl_alt_early : (17401 / 50000 : ℚ) ^ 2 - (32179 / 50000 : ℚ) ^ 2 ≤ -4 * (3537 / 50000 : ℚ) ^ 2 := by norm_num
