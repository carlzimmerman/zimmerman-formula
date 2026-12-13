import S14bT_Close
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT
/-- TWIN T5: the inclusion bound with the constant `b − a` instead of the shell's
`b(b−a)/a` — false for `0 < a < b` (the shell constant is larger). Must FAIL to compile. -/
theorem twin_inclusion_small_constant (ha : 0 < a) (hab : a < b) (x : W a b) :
    ‖Jinc ha hab x‖ ≤ (b - a) * ‖x‖ := by
  have h := Jinc_bound ha hab x
  nlinarith [h, norm_nonneg x, norm_nonneg (Jinc ha hab x)]
end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
