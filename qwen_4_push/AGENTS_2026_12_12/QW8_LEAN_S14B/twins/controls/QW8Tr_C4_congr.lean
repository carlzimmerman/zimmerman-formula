import QW8Tr_TraceW
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- CONTROL C4: F4 exactly as proved (`trAfun_congr`, with `a < b`). Must COMPILE. -/
theorem control_congr (ha : 0 < a) (hab : a < b) {u v : SmoothShell b}
    (h : gradFun (a := a) u = gradFun (a := a) v) :
    trAfun (a := a) u = trAfun (a := a) v :=
  trAfun_congr ha hab h

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
