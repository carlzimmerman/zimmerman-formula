import S14bT_Close
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT
/-- CONTROL C5: the inclusion bound exactly as proved (`Jinc_bound`), the shell's constant
`b(b−a)/a`. Must COMPILE. -/
theorem control_inclusion_bound (ha : 0 < a) (hab : a < b) (x : W a b) :
    ‖Jinc ha hab x‖ ≤ (b * (b - a) / a) * ‖x‖ :=
  Jinc_bound ha hab x
end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
