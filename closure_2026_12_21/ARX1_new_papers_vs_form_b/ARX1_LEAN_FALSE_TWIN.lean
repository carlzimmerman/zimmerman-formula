import Mathlib
/-! False twin: must fail (the factor 4 replaced by 2). -/
theorem twin {a n : ℝ} (ha : 0 < a) (hn : 0 < n) : ((n + Real.sqrt (n ^ 2 + 2 * a * n)) / 2) ^ 2 / (a + (n + Real.sqrt (n ^ 2 + 2 * a * n)) / 2) = n := by
  have hs : Real.sqrt (n ^ 2 + 2 * a * n) ^ 2 = n ^ 2 + 2 * a * n := Real.sq_sqrt (by positivity)
  have hp : 0 < a + (n + Real.sqrt (n ^ 2 + 2 * a * n)) / 2 := by positivity
  rw [div_eq_iff hp.ne']; nlinarith [hs]
