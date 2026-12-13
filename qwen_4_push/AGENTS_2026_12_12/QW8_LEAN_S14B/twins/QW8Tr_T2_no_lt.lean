import QW8Tr_Trace
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- TWIN T2: F1 with `hab : a < b` deleted — the inner-endpoint 1-D trace bound claimed for
every pair `a b`. The true theorem needs `a < b` (the factor `b - a` and the interval
orientation); the proof must FAIL to compile. -/
theorem twin_trace_left_no_lt {u u' : ℝ → ℂ} (hderiv : ∀ x ∈ uIcc a b, HasDerivAt u (u' x) x)
    (hint : IntervalIntegrable u' volume a b) (hcu : Continuous u) (hcu' : Continuous u') :
    ‖u a‖ ^ 2 ≤ 2 * (1 / (b - a)) * (∫ x in a..b, ‖u x‖ ^ 2)
      + 2 * (b - a) * (∫ x in a..b, ‖u' x‖ ^ 2) := by
  exact trace_eval_bound_left (by linarith) hderiv hint hcu hcu'

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
