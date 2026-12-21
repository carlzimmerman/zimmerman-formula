import Mathlib
/-! False twins: each must fail. -/
theorem twin_raw_passes {m : ℝ} (h : m = 0.7845) : 0.93 ≤ m ∧ m ≤ 1.07 := by subst h; constructor <;> norm_num
theorem twin_step_small_far {R : ℝ} (h : 700 ≤ R) : -0.520 * (0.57 - 0.060 * R) < 1 := by norm_num; linarith
