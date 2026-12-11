import Mathlib.Analysis.SpecialFunctions.Sqrt
/-! V4K1 MUTATE twin: G3 reversed (claims the pre-constraint kinetic coefficient is negative at eps = 0). Must fail. -/
theorem kinetic_neg (k2 mu2 eps : ℝ) (hk : 0 ≤ k2) (hmu : 0 < mu2) (he1 : eps < 1) :
    (1 - eps) * k2 + mu2 < 0 := by
  nlinarith
