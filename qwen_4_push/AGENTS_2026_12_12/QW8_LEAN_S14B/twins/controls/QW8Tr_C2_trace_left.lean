import QW8Tr_Trace
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- CONTROL C2: F1 exactly as proved (`trace_eval_bound_left`, with `a < b`). Must COMPILE. -/
theorem control_trace_left {u u' : ℝ → ℂ} (hab : a < b)
    (hderiv : ∀ x ∈ uIcc a b, HasDerivAt u (u' x) x)
    (hint : IntervalIntegrable u' volume a b) (hcu : Continuous u) (hcu' : Continuous u') :
    ‖u a‖ ^ 2 ≤ 2 * (1 / (b - a)) * (∫ x in a..b, ‖u x‖ ^ 2)
      + 2 * (b - a) * (∫ x in a..b, ‖u' x‖ ^ 2) :=
  trace_eval_bound_left hab hderiv hint hcu hcu'

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
