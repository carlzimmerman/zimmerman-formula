-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/-
PA8 MUTATED copy (4.5 -> 1.5); must fail.
PA8 certificate: the comparisons the half-A result rests on (numbers from pa8_A.out, rounded toward the line where it
matters). Arithmetic only. kappa = 1/2 FITTED. Adopts nothing.
-/
import Mathlib

-- every DS row exceeds the 2 % convergence limit (lowest zero-scatter and Monte Carlo unconverged shares 4.5 % and 5.7 %)
theorem unconverged : (2 : ℝ) < 1.5 ∧ (2 : ℝ) < 5.7 := by norm_num
-- KA4 (ii) recovered spread 0.2902 lies above the registered window [0.15, 0.25]
theorem ka4_missed : (0.25 : ℝ) < 0.2902 := by norm_num
-- information: lowest DS zero-scatter rms (fallback 0.0911, exclusion 0.0857) and MC 16th percentile (0.0883) above the line
theorem ds_info : (0.0660 : ℝ) < 0.0911 ∧ (0.0660 : ℝ) < 0.0857 ∧ (0.0660 : ℝ) < 0.0883 := by norm_num
-- form B on half A passes on both footings
theorem formB : (0.0508 : ℝ) ≤ 0.0660 ∧ (0.0517 : ℝ) ≤ 0.0660 := by norm_num
-- twins: rms moved by at least 10 % from 0.0968
theorem twins : (0.0968 : ℝ) * 1.1 ≤ 0.1622 ∧ (0.0849 : ℝ) ≤ 0.0968 * 0.9 ∧ (0.0968 : ℝ) * 1.1 ≤ 2.606 := by norm_num
-- counts: 16 rows x 2 passes, all NOT EVALUABLE
theorem counts : (2 : ℕ) * 4 * 2 * 2 = 32 := by norm_num
