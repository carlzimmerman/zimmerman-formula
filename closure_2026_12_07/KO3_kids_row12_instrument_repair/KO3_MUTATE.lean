/-
KO3 certificate (MUTATE: every word flipped, must FAIL). Folder closure_2026_12_07/KO3_kids_row12_instrument_repair.
Word rule |d| <= 2 PASSES, d > 2 FAILS (data above); like for like Delta = d_B^2 - d_L^2 at +-4; Sidak line 3.745.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
-/
import Mathlib

theorem sidak_line : (1 : ℝ) - (1 - 0.00018) ^ 15 < 0.0027 := by norm_num
theorem kar3_canonical : (9709 / 3125 : ℚ) ≤ (3745 / 1000 : ℚ) := by norm_num
theorem dB_canonical_late_primary : 0 < (2733 / 20000 : ℚ) ∧ 4 * (4567 / 25000 : ℚ) ^ 2 < (2733 / 20000 : ℚ) ^ 2 := by norm_num
theorem dL_canonical_late_primary : (42933 / 100000 : ℚ) ^ 2 ≤ 4 * (18267 / 100000 : ℚ) ^ 2 := by norm_num
theorem dB_canonical_late_B1 : 0 < (29791 / 100000 : ℚ) ∧ 4 * (2241 / 12500 : ℚ) ^ 2 < (29791 / 100000 : ℚ) ^ 2 := by norm_num
theorem dL_canonical_late_B1 : (26669 / 50000 : ℚ) ^ 2 ≤ 4 * (17927 / 100000 : ℚ) ^ 2 := by norm_num
theorem lfl_canonical_late : (6833 / 50000 : ℚ) ^ 2 - (42933 / 100000 : ℚ) ^ 2 ≥ 4 * (4567 / 25000 : ℚ) ^ 2 := by norm_num
theorem dB_canonical_early_primary : (17393 / 50000 : ℚ) ^ 2 ≤ 4 * (7073 / 100000 : ℚ) ^ 2 := by norm_num
theorem dL_canonical_early_primary : (64357 / 100000 : ℚ) ^ 2 ≤ 4 * (7073 / 100000 : ℚ) ^ 2 := by norm_num
theorem dB_canonical_early_B1 : (28423 / 100000 : ℚ) ^ 2 ≤ 4 * (1903 / 25000 : ℚ) ^ 2 := by norm_num
theorem dL_canonical_early_B1 : (2457 / 5000 : ℚ) ^ 2 ≤ 4 * (1903 / 25000 : ℚ) ^ 2 := by norm_num
theorem lfl_canonical_early : (6957 / 20000 : ℚ) ^ 2 - (64357 / 100000 : ℚ) ^ 2 ≥ 4 * (3537 / 50000 : ℚ) ^ 2 := by norm_num
theorem kar3_alt : (9709 / 3125 : ℚ) ≤ (3745 / 1000 : ℚ) := by norm_num
theorem dB_alt_late_primary : 0 < (13727 / 100000 : ℚ) ∧ 4 * (4567 / 25000 : ℚ) ^ 2 < (13727 / 100000 : ℚ) ^ 2 := by norm_num
theorem dL_alt_late_primary : (5367 / 12500 : ℚ) ^ 2 ≤ 4 * (18267 / 100000 : ℚ) ^ 2 := by norm_num
theorem dB_alt_late_B1 : 0 < (929 / 3125 : ℚ) ∧ 4 * (2241 / 12500 : ℚ) ^ 2 < (929 / 3125 : ℚ) ^ 2 := by norm_num
theorem dL_alt_late_B1 : (26671 / 50000 : ℚ) ^ 2 ≤ 4 * (17927 / 100000 : ℚ) ^ 2 := by norm_num
theorem lfl_alt_late : (429 / 3125 : ℚ) ^ 2 - (8587 / 20000 : ℚ) ^ 2 ≥ 4 * (4567 / 25000 : ℚ) ^ 2 := by norm_num
theorem dB_alt_early_primary : (17401 / 50000 : ℚ) ^ 2 ≤ 4 * (7073 / 100000 : ℚ) ^ 2 := by norm_num
theorem dL_alt_early_primary : (1609 / 2500 : ℚ) ^ 2 ≤ 4 * (7073 / 100000 : ℚ) ^ 2 := by norm_num
theorem dB_alt_early_B1 : (2833 / 10000 : ℚ) ^ 2 ≤ 4 * (1903 / 25000 : ℚ) ^ 2 := by norm_num
theorem dL_alt_early_B1 : (24571 / 50000 : ℚ) ^ 2 ≤ 4 * (1903 / 25000 : ℚ) ^ 2 := by norm_num
theorem lfl_alt_early : (34801 / 100000 : ℚ) ^ 2 - (64359 / 100000 : ℚ) ^ 2 ≥ 4 * (3537 / 50000 : ℚ) ^ 2 := by norm_num
