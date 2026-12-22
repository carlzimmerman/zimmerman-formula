import Mathlib
/-! Altered copies of SBV's statements, each proved false. -/
open Real Set MeasureTheory
namespace SBVT
theorem balance_half : ¬ ∀ ρ P κ : ℝ, 0 < P → -ρ + P = 0 → κ ^ 2 = 4 * π * P / ρ → κ ^ 2 = 1 / 4 := by
  intro H
  have h := H 1 1 (sqrt (4 * π)) one_pos (by norm_num) (by rw [sq_sqrt (by positivity)]; ring)
  rw [sq_sqrt (by positivity)] at h; linarith [pi_gt_three]
theorem cold_ratio_wrong : ¬ ∀ a b s k : ℝ, 0 < a → a < b → 0 < k → -(a * s) + b * k = 0 → k / (s - k) = b / (b - a) := by
  intro H; have := H 1 2 2 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this
theorem ratio_fixed : ¬ ∃ r : ℝ, ∀ h s k : ℝ, 0 < h → 0 < s → 0 < k → h - 2 * s + 3 * k = 0 → s - h - k = 1 → h = r := by
  rintro ⟨r, H⟩
  have h1 := H 1 5 3 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have h2 := H 2 7 4 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  linarith
theorem critical_negative : ¬ ∀ a b h s k : ℝ, 1 < a → a < b → 0 < k → h - a * s + b * k = 0 → h - a ^ 2 * s + b ^ 2 * k = 0 → h - s + k < 0 := by
  intro H; have := H 2 3 3 3 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this
theorem stable_positive_weight : ¬ ∀ p : ℝ → ℝ, p 0 = 0 → MonotoneOn p (Icc 0 1) → 0 < -p 1 := by
  intro H; have := H id rfl (fun _ _ _ _ h => h); norm_num at this
theorem no_shift : ¬ ∀ (e : ℝ → ℝ) (C q : ℝ), (e q + C) - q * deriv (fun x => e x + C) q = e q - q * deriv e q := by
  intro H; have := H (fun _ => 0) 1 0; norm_num at this
theorem stretch_less : ¬ ∀ a b : ℝ, 0 < a → a < b → (b / a) ^ (1 / (b - a)) < 1 := by
  intro H; have := H 1 2 (by norm_num) (by norm_num); norm_num at this
theorem causal_stronger : ¬ ∀ y : ℝ, 0 < y → y ≤ 1 → 3 * y ^ 2 / (1 + y ^ 2) ≤ (1 * y) * y / (1 - ∫ x in y..1, (1:ℝ) * x) := by
  intro H; have := H 1 one_pos le_rfl; norm_num at this
theorem edge_negative_pressure : ¬ ∀ n t A : ℝ, 0 < n → 0 < t → t = 2 * A * n → n * t - A * n ^ 2 < 0 := by
  intro H; have := H 1 2 1 one_pos (by norm_num) (by norm_num); norm_num at this
theorem pull_always : ¬ ∀ ρ p g dp : ℝ, dp = -(ρ + p) * g → dp = 0 := by
  intro H; have := H 1 0 1 (-1) (by norm_num); norm_num at this
end SBVT
#print axioms SBVT.balance_half
#print axioms SBVT.cold_ratio_wrong
#print axioms SBVT.ratio_fixed
#print axioms SBVT.critical_negative
#print axioms SBVT.stable_positive_weight
#print axioms SBVT.no_shift
#print axioms SBVT.stretch_less
#print axioms SBVT.causal_stronger
#print axioms SBVT.edge_negative_pressure
#print axioms SBVT.pull_always
