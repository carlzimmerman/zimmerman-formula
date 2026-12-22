import Mathlib
/-! Twin of PKW4.lean: altered statements, each must fail; below, each is proved false. -/
namespace PKW4M
/-- M1: c <= 1 without asking for positive matter (the contrast) -/
theorem m1 {ι : Type*} (s : Finset ι) (w q2 : ι → ℝ) (hq : ∀ i ∈ s, 0 ≤ q2 i) (hp : 0 < ∑ i ∈ s, w i) :
    (∑ i ∈ s, w i * (1 - q2 i / 3)) / ∑ i ∈ s, w i ≤ 1 := by
  rw [div_le_one hp]; exact Finset.sum_le_sum fun i hi => by nlinarith [hq i hi]
/-- M2: a positive corner C and A is enough for a positive form -/
theorem m2 (a b c x y : ℝ) (ha : 0 < a) (hc : 0 < c) : 0 ≤ a * x ^ 2 + 2 * b * x * y + c * y ^ 2 := by
  nlinarith [sq_nonneg (c * y + b * x), sq_nonneg (a * x + b * y), mul_pos ha hc]
/-- M3: with m = 2 an even medium feels nothing either (C = 2 e) -/
theorem m3 (e y : ℝ) (he : 0 < e) : 2 * e * y ^ 2 = 0 := by nlinarith [sq_nonneg y]
end PKW4M
theorem m1_false : ¬ ∀ (w q2 : Fin 2 → ℝ), (∀ i, 0 ≤ q2 i) → 0 < ∑ i, w i → (∑ i, w i * (1 - q2 i / 3)) / ∑ i, w i ≤ 1 := by
  intro h; have := h ![2, -1] ![0, 3] (by intro i; fin_cases i <;> simp) (by simp [Fin.sum_univ_two]); simp [Fin.sum_univ_two] at this; norm_num at this
theorem m2_false : ¬ ∀ a b c x y : ℝ, 0 < a → 0 < c → 0 ≤ a * x ^ 2 + 2 * b * x * y + c * y ^ 2 := by
  intro h; have := h 1 2 1 1 (-1) (by norm_num) (by norm_num); norm_num at this
theorem m3_false : ¬ ∀ e y : ℝ, 0 < e → 2 * e * y ^ 2 = 0 := by
  intro h; have := h 1 1 (by norm_num); norm_num at this
