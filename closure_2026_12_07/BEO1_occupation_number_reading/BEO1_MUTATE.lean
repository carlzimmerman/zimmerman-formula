import Mathlib

/-! BEO1 mutation twin: a false version of I1 (t + 1 in place of t - 1). Must FAIL to compile. -/

theorem I1_rational_twin (t : ℝ) (ht : 1 < t) : 1 / (1 - 1 / t) = 1 + 1 / (t + 1) := by
  have h0 : t ≠ 0 := by linarith
  have h1 : t + 1 ≠ 0 := by linarith
  have h2 : 1 - 1 / t = (t - 1) / t := by field_simp
  rw [h2]
  field_simp
  ring
