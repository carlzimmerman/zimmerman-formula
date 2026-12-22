import Mathlib
/-! Altered copies of LIT.lean, each proved false. -/
open Real
namespace LITF

/-- the limit is not a/2 : a = 1, b = 4/3, g = 2 -/
theorem extra_lt_false : ¬ ∀ a b g : ℝ, 0 < a → 0 < b → 0 < g → g ^ 2 = b * (g + a) → g - b < a / 2 := by
  intro h; have := h 1 (4 / 3) 2 (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this

/-- the lower side cannot be a itself -/
theorem extra_gt_false : ¬ ∀ a b g : ℝ, 0 < a → 0 < b → 0 < g → g ^ 2 = b * (g + a) → a < g - b := by
  intro h; have := h 1 (4 / 3) 2 (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this

/-- with 4 pi in place of 2 pi there is no balance -/
theorem balance_false : ¬ ∀ G A s r : ℝ, 0 < G → 0 < r → s ^ 2 = A / (4 * π * G) →
    -(A / r) = -(s / r) * (G * (2 * π * s * r ^ 2) / r ^ 2) := by
  intro h; have hp := pi_pos
  have := h 1 (4 * π) 1 1 one_pos one_pos (by field_simp)
  norm_num at this

/-- one half does not go with 4 pi -/
theorem half_iff_false : ¬ ∀ k L : ℝ, 0 < k → 0 < L → k ^ 2 = 2 * π / L → (k = 1 / 2 ↔ L = 4 * π) := by
  intro h; have hp := pi_pos
  have := (h (1 / 2) (8 * π) (by norm_num) (by positivity) (by field_simp; norm_num)).1 rfl
  linarith

/-- with L >= 25 only, kappa below 0.15 fails -/
theorem paper_number_false : ¬ ∀ k L : ℝ, 0 < k → 25 ≤ L → k ^ 2 = 2 * π / L → k < 0.15 := by
  intro h; have hp := pi_gt_d2
  have := h (1 / 2) (8 * π) (by norm_num) (by linarith) (by field_simp; norm_num); norm_num at this

/-- the sound speed at one half is not c^2 rho/(4 pi m) -/
theorem sound_half_false : ¬ ∀ c G rho m A : ℝ, 0 < G → 0 < m → (1 / 2 * c) ^ 2 * (G * rho) = 2 * π * G * A →
    A / m = c ^ 2 * rho / (4 * π * m) := by
  intro h; have hp := pi_pos
  have := h 1 1 (8 * π) 1 1 one_pos one_pos (by ring)
  rw [div_one, mul_one, eq_div_iff (by positivity)] at this; nlinarith

/-- the bound is not kappa^2 <= pi B -/
theorem growth_bound_false : ¬ ∀ k c G rho A B : ℝ, 0 < c → 0 < G → 0 < rho →
    (k * c) ^ 2 * (G * rho) = 2 * π * G * A → A ≤ B * (rho * c ^ 2) → k ^ 2 ≤ π * B := by
  intro h; have hp := pi_pos
  have := h 1 1 1 (2 * π) 1 (1 / (2 * π)) one_pos one_pos (by positivity) (by ring) (by field_simp; norm_num)
  have e : π * (1 / (2 * π)) = 1 / 2 := by field_simp
  rw [e] at this; norm_num at this

end LITF
