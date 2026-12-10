import Mathlib

/-!
# SKY1_MUTATE — false twins of SKY1's statements; every one must fail (file exit 1).
* MT1: the held-branch cold-dust energy is positive at Q = 1/2 (false: Q < 1 gives Q^2 - 1 < 0).
* MT2: Q -> 2 - Q preserves |d ln Q| at Q = 1/2 (false: ratio -1/3).
* MT3: SSG1's along-field length with x (x + 1) in place of x (x + 2) (false at x = 1).
* MT4: W at the Legendre point is negative at u = 1 (false: log 2 - 1/2 > 0).
-/

namespace SKY1_MUTATE

theorem MT1 : 0 < (1 : ℝ) * ((1 / 2 : ℝ) ^ 2 - 1) / (2 * 1) := by norm_num

theorem MT2 : (1 / 2 : ℝ) / ((1 / 2 : ℝ) - 2) = -1 := by norm_num

theorem MT3 : (1 / (1 + (1 : ℝ)) ^ 2) / (2 * (1 - 1 / (1 + (1 : ℝ)) ^ 2)) = 1 / (2 * 1 * (1 + 1)) := by norm_num

theorem MT4 : Real.log (1 + 1) - 1 / (1 + 1) < (0 : ℝ) := by
  have := Real.log_two_gt_d9
  norm_num at this ⊢
  linarith

end SKY1_MUTATE
