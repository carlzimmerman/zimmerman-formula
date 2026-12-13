import S14bT_Trace
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT
/-- TWIN T2: the outer-face trace bound with the `L²` term deleted — false, the trace bound
carries both the `L²` and the gradient energy (`shell_trace_bound`). Must FAIL to compile. -/
theorem twin_trace_no_L2 (ha : 0 < a) (hab : a < b) {f : X → ℂ} (hf : ContDiff ℝ 1 f)
    (hs : tsupport f ⊆ ball (0 : X) (b + 1)) :
    ∫ θ : sphere (0 : X) 1, ‖f (b • (θ : X))‖ ^ 2 ∂(volume : Measure X).toSphere
      ≤ 2 * (b - a) / a ^ 2 * (∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2) := by
  have h := shell_trace_bound ha hab hf hs
  linarith [h, norm_nonneg (f 0)]
end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
