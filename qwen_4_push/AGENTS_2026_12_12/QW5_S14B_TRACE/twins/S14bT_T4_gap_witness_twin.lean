import S14bT_Witness
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT
/-- TWIN T4: the gap constant at the rational witness `a = 1`, `b = 2` asserted as `2` instead
of `4` — false (`gap_constant_witness`). Must FAIL to compile. -/
theorem twin_gap_constant_witness : (2 * (2 - 1) / 1 : ℝ) ^ 2 = 2 := by
  norm_num
end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
