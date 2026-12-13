import S14bT_Trace
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT
/-- CONTROL C3: the smooth core's zero outer-face trace exactly as proved
(`trace_zero_of_core`). Must COMPILE. -/
theorem control_trace_zero_of_core (u : SmoothShell b) (hb : 0 < b) (θ : sphere (0 : X) 1) :
    u.1 (b • (θ : X)) = 0 :=
  trace_zero_of_core u hb θ
end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
