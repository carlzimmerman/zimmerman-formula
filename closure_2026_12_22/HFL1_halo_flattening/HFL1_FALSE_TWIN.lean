/-
HFL1, FALSE TWIN. The statements of HFL1.lean with one wrong number each and the same proofs. Every theorem here must FAIL.
  T2: bound 4 Q/r^2 instead of 6     T3: 3 Q/r^2 instead of 4.5     T5: factor 4 instead of 6 in the estimator
-/
import Mathlib

open Real

namespace HFL1False

noncomputable def coef (Q r n n1 : ℝ) : ℝ := 3 * Q / r ^ 2 * (2 + n + n1 / n)

/-- FALSE: 4 instead of 6. -/
theorem T2_bound_FALSE (Q r n n1 : ℝ) (hQ : 0 ≤ Q) (hr : 0 < r) (hn : n < 0) (h1 : n1 / n ≤ 0) :
    coef Q r n n1 ≤ 4 * Q / r ^ 2 := by
  unfold coef
  have hp : 0 ≤ Q / r ^ 2 := by positivity
  have e1 : 3 * Q / r ^ 2 * (2 + n + n1 / n) = Q / r ^ 2 * (3 * (2 + n + n1 / n)) := by ring
  have e2 : 4 * Q / r ^ 2 = Q / r ^ 2 * 4 := by ring
  rw [e1, e2]
  exact mul_le_mul_of_nonneg_left (by linarith) hp

/-- FALSE: 4 instead of 6. -/
theorem T2_strict_FALSE (Q r n n1 : ℝ) (hQ : 0 < Q) (hr : 0 < r) (hn : n < 0) (h1 : n1 / n ≤ 0) :
    coef Q r n n1 < 4 * Q / r ^ 2 := by
  unfold coef
  have hp : 0 < Q / r ^ 2 := by positivity
  have e1 : 3 * Q / r ^ 2 * (2 + n + n1 / n) = Q / r ^ 2 * (3 * (2 + n + n1 / n)) := by ring
  have e2 : 4 * Q / r ^ 2 = Q / r ^ 2 * 4 := by ring
  rw [e1, e2]
  exact mul_lt_mul_of_pos_left (by linarith) hp

/-- FALSE: 3 instead of 4.5. -/
theorem T3_weak_FALSE (Q r : ℝ) : coef Q r (-1 / 2) 0 = 3 * Q / r ^ 2 := by unfold coef; ring

/-- FALSE factor: 4 instead of 6. -/
noncomputable def A (S2 : ℝ → ℝ) (r : ℝ) : ℝ := -S2 r + 4 / r ^ 4 * ∫ x in (0:ℝ)..r, x ^ 3 * S2 x

theorem T5_square_FALSE (k r : ℝ) (hr : 0 < r) : A (fun x => k * x ^ 2) r = 0 := by
  unfold A
  have e : (fun x : ℝ => x ^ 3 * (k * x ^ 2)) = fun x => k * x ^ 5 := by funext x; ring
  rw [e, intervalIntegral.integral_const_mul, integral_pow]
  norm_num
  field_simp
  ring

end HFL1False
