import Mathlib
/-! Altered copies of the statements in HOT.lean, each proved FALSE. -/
open Real
namespace HOTfalse
noncomputable def law (A g : ℝ) : ℝ := g * (1 - exp (-(g / A)))
theorem linear_net : ¬ ∀ n : ℝ, (1 + n) - n = 1 + n := by intro h; have := h 1; norm_num at this
theorem pair_net : ¬ ∀ n m : ℝ, (1 + n) * (1 + m) - n * m = 1 + n := by intro h; have := h 0 1; norm_num at this
theorem pair_cold : ¬ ∀ n : ℝ, (1 + n) * (1 + 0) - n * 0 = 1 := by intro h; have := h 1; norm_num at this
theorem crossed : ¬ ∀ n : ℝ, ((1 + n) * (1 + 0) - n * 0) + (n * (1 + 0) - (1 + n) * 0) = 1 + n := by intro h; have := h 1; norm_num at this
theorem levels : ¬ ∀ q r : ℝ, q < 1 → (1 + r * q) / (1 - q) = 1 + q / (1 - q) := by intro h; have := h (1/2) 1 (by norm_num); norm_num at this
theorem below_newton : ¬ ∀ A g : ℝ, 0 < g → g ≤ law A g := by
  intro h; have := h 1 1 one_pos; unfold law at this; nlinarith [exp_pos (-(1 / 1 : ℝ))]
theorem weak_floor : ¬ ∀ A g : ℝ, 0 < A → 0 < g → g ^ 2 ≤ law A g * A := by
  intro h; have h1 := h 1 1 one_pos one_pos; unfold law at h1; nlinarith [exp_pos (-(1 / 1 : ℝ))]
theorem below_formB : ¬ ∀ A g : ℝ, 0 < A → 0 < g → law A g * (g + A) ≤ g ^ 2 := by
  intro h; have h1 := h 1 1 one_pos one_pos
  have e : exp (-(1 / 1 : ℝ)) * exp 1 = 1 := by rw [← exp_add]; norm_num
  have k : (2.7 : ℝ) < exp 1 := by linarith [exp_one_gt_d9]
  unfold law at h1; nlinarith [exp_pos (-(1 / 1 : ℝ))]
theorem kappa_half : ¬ (2 * (1 + 0) ^ 2 / (3 * π) : ℝ) = 1 / 4 := by
  intro h; rw [div_eq_div_iff (by positivity) (by norm_num)] at h; linarith [pi_gt_three]
theorem r_one_in : ¬ (2 * (1 + 1) ^ 2 / (3 * π) : ℝ) ≤ 0.562 ^ 2 := by
  rw [not_le, lt_div_iff₀ (by positivity)]; nlinarith [pi_lt_d2]
theorem fermi3_long : ¬ 5.15 ≤ 4 / π := by rw [not_le, div_lt_iff₀ pi_pos]; nlinarith [pi_gt_three]
end HOTfalse
#print axioms HOTfalse.linear_net
#print axioms HOTfalse.pair_net
#print axioms HOTfalse.pair_cold
#print axioms HOTfalse.crossed
#print axioms HOTfalse.levels
#print axioms HOTfalse.below_newton
#print axioms HOTfalse.weak_floor
#print axioms HOTfalse.below_formB
#print axioms HOTfalse.kappa_half
#print axioms HOTfalse.r_one_in
#print axioms HOTfalse.fermi3_long
