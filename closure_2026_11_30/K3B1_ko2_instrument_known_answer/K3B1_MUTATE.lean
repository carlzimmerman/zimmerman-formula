/-
K3B1 MUTATE: the wrong words. Every theorem below states a reading the lane does NOT have; the file must fail to compile.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

-- s_tot floor raised (false at s = 0)
theorem stot_ge_wrong (s : ℝ) : (0.06 : ℝ) ≤ Real.sqrt (s ^ 2 + 0.05 ^ 2) := by
  rw [show (0.06 : ℝ) = Real.sqrt (0.06 ^ 2) by rw [Real.sqrt_sq]; norm_num]
  exact Real.sqrt_le_sqrt (by nlinarith [sq_nonneg s])

-- familywise expectation claimed above the line
theorem familywise_wrong : (0.12 : ℝ) < 1 - (0.9973 : ℝ) ^ 15 := by norm_num

-- the frozen C1 failure claimed a pass
theorem c1_wrong : (0.1561 : ℝ) ≤ 0.15 := by norm_num

-- KA-K5a claimed within its line
theorem ka_k5a_wrong : (1.09e-4 : ℝ) ≤ 1e-4 := by norm_num

-- early types claimed LAYOUT CONSISTENT after calibration
theorem dcal_can_early_primary_wrong :
    (0.4866 - 0.1389 - 0.0041 : ℝ) ^ 2 ≤ 4 * ((1.0225 * 0.0501) ^ 2 + 0.05 ^ 2) := by norm_num
theorem dcal_alt_early_B1_wrong :
    (0.5652 - 0.2820 - 0.0075 : ℝ) ^ 2 ≤ 4 * ((1.0348 * 0.0574) ^ 2 + 0.05 ^ 2) := by norm_num

-- late types claimed to miss
theorem dcal_can_late_B1_wrong : 4 * (0.1721 ^ 2 + 0.05 ^ 2) < (0.5712 - 0.2732 : ℝ) ^ 2 := by norm_num
