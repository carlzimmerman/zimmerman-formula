import Mathlib
/-! ARX1: the closed form used by the script solves form B's law, and form B's g_N/g never reaches 1. No axiom is declared. -/
namespace ARX1
noncomputable def g (a n : ℝ) : ℝ := (n + Real.sqrt (n ^ 2 + 4 * a * n)) / 2
theorem solves {a n : ℝ} (ha : 0 < a) (hn : 0 < n) : g a n ^ 2 / (a + g a n) = n := by
  have hs : Real.sqrt (n ^ 2 + 4 * a * n) ^ 2 = n ^ 2 + 4 * a * n := Real.sq_sqrt (by positivity)
  have h0 : 0 ≤ Real.sqrt (n ^ 2 + 4 * a * n) := Real.sqrt_nonneg _
  have hp : 0 < a + g a n := by unfold g; positivity
  rw [div_eq_iff hp.ne']; unfold g; nlinarith [hs]
theorem above_newton {a n : ℝ} (ha : 0 < a) (hn : 0 < n) : n < g a n := by
  have : n < Real.sqrt (n ^ 2 + 4 * a * n) := Real.lt_sqrt_of_sq_lt (by nlinarith [mul_pos ha hn])
  unfold g; linarith
end ARX1
#print axioms ARX1.solves
#print axioms ARX1.above_newton
