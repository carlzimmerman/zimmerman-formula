import Mathlib

/-! Statements that must NOT compile: each is a wrong version of one in HFL2.lean, tried with the same proof. -/

namespace HFL2F
open Real MeasureTheory Set

/-- wrong: the roots add up to at most one -/
theorem F1 (F : ℝ) (h0 : 0 ≤ F) (h1 : F ≤ 1) : √F + √(1 - F) ≤ 1 := by
  have a := Real.sqrt_nonneg F
  have b := Real.sqrt_nonneg (1 - F)
  have c := Real.sq_sqrt h0
  have d := Real.sq_sqrt (by linarith : (0:ℝ) ≤ 1 - F)
  nlinarith [mul_nonneg a b]

/-- wrong: a cut through the middle also gives one -/
theorem F2 (F : ℝ) (h0 : 0 ≤ F) (h1 : F ≤ 1) : √F + √(1 - F) = 1 ↔ F = 0 ∨ F = 1 ∨ F = 1 / 2 := by
  constructor
  · intro h
    have c := Real.sq_sqrt h0
    have d := Real.sq_sqrt (by linarith : (0:ℝ) ≤ 1 - F)
    have e : √F * √(1 - F) = 0 := by nlinarith
    rcases mul_eq_zero.mp e with e | e
    · left; exact (Real.sqrt_eq_zero h0).mp e
    · right; left; have := (Real.sqrt_eq_zero (by linarith : (0:ℝ) ≤ 1 - F)).mp e; linarith
  · rintro (h | h | h) <;> simp [h]

/-- wrong: angle sum 1/4 -/
theorem F3 : ∫ c in (0:ℝ)..1, c * ((3 * c ^ 2 - 1) / 2) = 1 / 4 := by
  have h : ∀ c : ℝ, c * ((3 * c ^ 2 - 1) / 2) = (3 / 2) * c ^ 3 - (1 / 2) * c := fun c => by ring
  simp_rw [h]
  rw [intervalIntegral.integral_sub ((by fun_prop : Continuous fun c : ℝ => (3 / 2) * c ^ 3).intervalIntegrable _ _) ((by fun_prop : Continuous fun c : ℝ => (1 / 2) * c).intervalIntegrable _ _)]
  rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, integral_pow, integral_id]
  norm_num

/-- wrong: the Laplacian of P2/r is -4 P2/r^3 -/
theorem F4 (r : ℝ) (hr : r ≠ 0) : 2 / r ^ 3 + 2 * (-1 / r ^ 2) / r - 2 * (2 + 1) * (1 / r) / r ^ 2 = -4 / r ^ 3 := by
  field_simp; ring

/-- wrong: coefficient 6 for the soft window -/
theorem F5 (q r : ℝ) (hr : r ≠ 0) :
    (-(1 / 4) * (2 / 3) ^ 2 * 18 * (2 / 3) * q) * (6 / r ^ 4 + 2 * (-2 / r ^ 3) / r - 2 * (2 + 1) * (1 / r ^ 2) / r ^ 2) / (1 / r ^ 2) = 6 * q / r ^ 2 := by
  field_simp
  ring

end HFL2F
