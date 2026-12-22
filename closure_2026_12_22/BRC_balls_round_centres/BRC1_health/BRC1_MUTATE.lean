import Mathlib
/-! Twin of BRC1.lean: altered statements, each must fail; below, each is proved false. -/
namespace BRC1M
open Real intervalIntegral
/-- M1: two balls that count the same mass (weight up to 2) still never drive cold matter outward -/
theorem m1 (M o C D : ℝ) (ho : 0 ≤ o) (hM : o ≤ M) (hD : D ≤ 2) : C ≤ C + M - D * o := by
  nlinarith [mul_le_mul_of_nonneg_right hD ho]
/-- M2: the impulse with the wrong constant -/
theorem m2 (e : ℝ) : ∫ x in (0 : ℝ)..e, x ^ (-(1 / 4) : ℝ) = 4 / 5 * e ^ (3 / 4 : ℝ) := by
  rw [integral_rpow (Or.inl (by norm_num)), show (-(1 / 4) + 1 : ℝ) = 3 / 4 by norm_num, zero_rpow (by norm_num)]; ring
/-- M3: a gain of second order also beats any stiffness -/
theorem m3 (a b : ℝ) (ha : 0 < a) (hb : 0 < b) (e : ℝ) (he : 0 < e) : a * e ^ 2 - b * e ^ 2 < 0 := by nlinarith
end BRC1M
theorem m1_false : ¬ ∀ M o C D : ℝ, 0 ≤ o → o ≤ M → D ≤ 2 → C ≤ C + M - D * o := by
  intro h; have := h 1 1 0 2 (by norm_num) (by norm_num) (by norm_num); norm_num at this
theorem m2_false : ¬ ∀ e : ℝ, ∫ x in (0 : ℝ)..e, x ^ (-(1 / 4) : ℝ) = 4 / 5 * e ^ (3 / 4 : ℝ) := by
  intro h; have := h 1
  rw [integral_rpow (Or.inl (by norm_num)), show (-(1 / 4) + 1 : ℝ) = 3 / 4 by norm_num, Real.zero_rpow (by norm_num), Real.one_rpow] at this; norm_num at this
theorem m3_false : ¬ ∀ a b e : ℝ, 0 < a → 0 < b → 0 < e → a * e ^ 2 - b * e ^ 2 < 0 := by
  intro h; have := h 2 1 1 (by norm_num) (by norm_num) (by norm_num); norm_num at this
