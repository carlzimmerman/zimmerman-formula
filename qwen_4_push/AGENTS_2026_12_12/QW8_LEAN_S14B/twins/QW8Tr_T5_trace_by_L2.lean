import QW8Tr_TraceW
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- TWIN T5: the `W`-level trace claimed bounded by the **`L²(Ω)` norm** `‖Jinc x‖` instead
of the graph norm `‖x‖`. This is false: a boundary layer at the inner face has vanishing
`L²(Ω)` mass and trace `1`. The proof must FAIL to compile. -/
theorem twin_trace_by_L2 (ha : 0 < a) (hab : a < b) (x : W a b) :
    ‖trA ha hab x‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖Jinc ha hab x‖ := by
  exact trA_bound ha hab x

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
