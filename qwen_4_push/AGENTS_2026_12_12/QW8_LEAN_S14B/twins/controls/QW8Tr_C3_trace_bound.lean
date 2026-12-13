import QW8Tr_TraceW
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- CONTROL C3: F5 exactly as proved (`trAfun_bound`, the full constant). Must COMPILE. -/
theorem control_trace_bound (ha : 0 < a) (hab : a < b) (u : SmoothShell b) :
    ‖trAfun (a := a) u‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2
      * ‖gradFun (a := a) u‖ :=
  trAfun_bound ha hab u

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
