import S14bT_Witness
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT
/-- CONTROL C4: the shell's gap constant at the rational witness `a = 1`, `b = 2`, exactly as
proved (`gap_constant_witness`). Must COMPILE. -/
theorem control_gap_constant_witness : (2 * (2 - 1) / 1 : ℝ) ^ 2 = 4 :=
  gap_constant_witness
end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
