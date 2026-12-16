/- LSI1 certificate: the printed numbers (rounded to 1e-4 from lsi1_grade.json) satisfy the word rule.
   Outer groups fail on both data forms (would-be FAILS), the lane has power, and K3 does not bite (so NOT EVALUABLE). -/
import Mathlib
theorem canonical_abs_G1M_fails : ¬ (¬ (|(-1601/10000 : ℚ) - 1| ≤ 2 * (2872/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem canonical_abs_G3M_fails : ¬ (¬ (|(-16400/10000 : ℚ) - 1| ≤ 2 * (6634/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem canonical_shape_G1M_fails : ¬ (¬ (|(-170/10000 : ℚ) - 1| ≤ 2 * (2663/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem canonical_shape_G3M_fails : ¬ (¬ (|(-8177/10000 : ℚ) - 1| ≤ 2 * (5899/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem canonical_has_power : ¬ (¬ (|(-2080/10000 : ℚ) - 1| < 2 * (2872/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem alt_abs_G1M_fails : ¬ (¬ (|(-1581/10000 : ℚ) - 1| ≤ 2 * (2851/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem alt_abs_G3M_fails : ¬ (¬ (|(-16378/10000 : ℚ) - 1| ≤ 2 * (6626/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem alt_shape_G1M_fails : ¬ (¬ (|(-151/10000 : ℚ) - 1| ≤ 2 * (2842/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem alt_shape_G3M_fails : ¬ (¬ (|(-8674/10000 : ℚ) - 1| ≤ 2 * (6335/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem alt_has_power : ¬ (¬ (|(-2045/10000 : ℚ) - 1| < 2 * (2851/10000 : ℚ))) := by norm_num [abs_lt, abs_le]
theorem k3_twin_does_not_bite : ¬ ((-9437/10000 : ℚ) < 2) := by norm_num [abs_lt, abs_le]
theorem k2_cross_passes : ¬ ((1/100 : ℚ) ≤ (1175/10000 : ℚ)) := by norm_num [abs_lt, abs_le]
