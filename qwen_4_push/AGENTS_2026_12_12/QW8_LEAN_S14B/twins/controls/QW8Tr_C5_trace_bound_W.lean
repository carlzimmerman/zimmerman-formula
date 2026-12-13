import QW8Tr_TraceW
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- CONTROL C5: F6 exactly as proved (`trA_bound`, the graph norm). Must COMPILE. -/
theorem control_trace_bound_W (ha : 0 < a) (hab : a < b) (x : W a b) :
    ‖trA ha hab x‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖x‖ :=
  trA_bound ha hab x

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
