import Mathlib
/-! Altered copies of EMG.lean, proved false. -/
open Real
namespace EMGTwins
/-- twin of equal_point: equality at b = a0/3 (the slip in the first PREMISES) -/
theorem equal_point_third_false : ¬ ∀ g b a : ℝ, 0 < b → g ^ 2 = b * (g + a) → g - b = b → b = a / 3 := by
  intro h; have := h 2 1 2 (by norm_num) (by norm_num) (by norm_num); norm_num at this
/-- twin of extra_lt_ceiling: extra pull under a0/2 -/
theorem ceiling_half_false : ¬ ∀ g b a : ℝ, 0 < b → 0 < a → 0 < g → g ^ 2 = b * (g + a) → g - b < a / 2 := by
  intro h; have := h 3 (9/4) 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  norm_num at this
/-- twin of flat_iff: one pull for all masses at n = -1 -/
theorem flat_minus_one_false : ¬ ∀ M : ℝ, 0 < M → M ^ (-((-1:ℝ) + 2) / 3) = 1 := by
  intro h; have h2 := h 2 (by norm_num)
  have h3 := congrArg log h2
  rw [log_rpow (by norm_num), log_one] at h3
  have h4 : 0 < log (2:ℝ) := log_pos (by norm_num)
  linarith
/-- twin of no_pure_number: the density contrast alone fixes kappa -/
theorem pure_number_false : ¬ ∀ x c V1 V2 : ℝ, 0 < x → 0 < c → sqrt x * (V1 / c) = sqrt x * (V2 / c) := by
  intro h; have := h 1 1 1 2 (by norm_num) (by norm_num); norm_num at this
end EMGTwins
