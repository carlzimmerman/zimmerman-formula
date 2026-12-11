import Mathlib.Analysis.SpecialFunctions.Sqrt
/-! V4K1 MUTATE twin: L2 reversed (claims eps RAISES the growth ratio). False at u > 0, eps > 0. Must fail. -/
theorem eps_raises_growth (m u eps : ℝ) (hm : 0 < m) (hu : 0 ≤ u) (he : 0 ≤ eps) (he1 : eps < 1) :
    m / (m + u) ≤ (m - eps * u) / (m + (1 - eps) * u) := by
  have hD1 : 0 < m + (1 - eps) * u := by nlinarith
  have hD2 : 0 < m + u := by linarith
  rw [div_le_div_iff₀ hD2 hD1]
  nlinarith [mul_nonneg he (mul_nonneg hu hu)]
