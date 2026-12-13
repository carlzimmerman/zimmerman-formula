import QW8Tr_TraceW
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- TWIN T4: F4 with `hab : a < b` deleted — well-definedness of the trace on gradient
classes claimed for every `a < ...` pair. The shell's gap (which makes the gradient class
remember the function class) needs `a < b`; the proof must FAIL to compile. -/
theorem twin_congr_no_lt (ha : 0 < a) {u v : SmoothShell b}
    (h : gradFun (a := a) u = gradFun (a := a) v) :
    trAfun (a := a) u = trAfun (a := a) v := by
  exact trAfun_congr ha (by linarith) h

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
