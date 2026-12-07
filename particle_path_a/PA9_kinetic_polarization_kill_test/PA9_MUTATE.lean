-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/-
PA9 MUTATED copy (E S2 alt 0.1723 -> 0.1423); must fail.
PA9 certificate: the words checked from the printed numbers in pa9.out (rounded toward the line where it matters).
Arithmetic only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

-- D passes T2.SPARC under S1 and S2 on both footings (rms <= 0.0660, 0.50 <= U_median <= 0.80)
theorem d_passes : (0.05556 : ℝ) ≤ 0.0660 ∧ (0.05549 : ℝ) ≤ 0.0660 ∧ (0.05590 : ℝ) ≤ 0.0660 ∧ (0.05633 : ℝ) ≤ 0.0660 ∧
    (0.50 : ℝ) ≤ 0.57 ∧ (0.50 : ℝ) ≤ 0.51 ∧ (0.50 : ℝ) ≤ 0.50 := by norm_num
-- U fails under both forms on both footings (|mean| > 0.15)
theorem u_fails : (0.15 : ℝ) < 0.6122 ∧ (0.15 : ℝ) < 0.6131 ∧ (0.15 : ℝ) < 0.6502 ∧ (0.15 : ℝ) < 0.6512 := by norm_num
-- E fails under both forms on both footings
theorem e_fails : (0.15 : ℝ) < 0.1997 ∧ (0.15 : ℝ) < 0.1954 ∧ (0.15 : ℝ) < 0.1775 ∧ (0.15 : ℝ) < 0.1423 := by norm_num
-- C: fails S1 both, S2 canonical; passes S2 alt
theorem c_reads : (0.15 : ℝ) < 0.3469 ∧ (0.15 : ℝ) < 0.3017 ∧ (0.15 : ℝ) < 0.1770 ∧ (0.0894 : ℝ) ≤ 0.15 := by norm_num
-- s = 0 controls: D within 1e-6 of PA7 KA1 (printed equal to 6 decimals)
theorem s0_d : |(0.056047 : ℝ) - 0.056047| < 1e-6 ∧ |(0.055826 : ℝ) - 0.055826| < 1e-6 := by norm_num
-- v* x 3 moves the hot classes by at least 0.001 dex in every form
theorem v3_moves : (0.001 : ℝ) ≤ 0.0090 ∧ (0.001 : ℝ) ≤ 0.1067 ∧ (0.001 : ℝ) ≤ 0.0129 ∧ (0.001 : ℝ) ≤ 0.2667 ∧
    (0.001 : ℝ) ≤ 0.0100 ∧ (0.001 : ℝ) ≤ 0.1175 ∧ (0.001 : ℝ) ≤ 0.0146 ∧ (0.001 : ℝ) ≤ 0.3184 := by norm_num
-- Part 1 real pairs read DIFFERENT (|d| > 0.10 and |d| >= 2 sigma), canonical then alt
theorem p1_pairs : (0.10 : ℝ) < 0.619 ∧ 2 * (0.040 : ℝ) ≤ 0.619 ∧ (0.10 : ℝ) < 0.226 ∧ 2 * (0.099 : ℝ) ≤ 0.226 ∧
    (0.10 : ℝ) < 0.620 ∧ 2 * (0.040 : ℝ) ≤ 0.620 ∧ (0.10 : ℝ) < 0.232 ∧ 2 * (0.098 : ℝ) ≤ 0.232 := by norm_num
-- Part 1 control: single planted-H draw reads DIFFERENT on D-E (so the frozen word is NOT EVALUABLE)
theorem p1_planted_single : (0.10 : ℝ) < 0.283 ∧ 2 * (0.103 : ℝ) ≤ 0.283 := by norm_num
-- D1: planted-H rates above the 5 % line; D-E offset rate under the 50 % line
theorem p1_d1 : (0.05 : ℝ) < 0.245 ∧ (0.05 : ℝ) < 0.145 ∧ (0.340 : ℝ) < 0.50 := by norm_num
-- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
