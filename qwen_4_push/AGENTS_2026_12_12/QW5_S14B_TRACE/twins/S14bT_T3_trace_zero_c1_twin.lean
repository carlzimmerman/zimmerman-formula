import S14bT_Trace
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT
/-- TWIN T3: the outer-face trace of every `C¹` function supported in the outer ball is zero —
false, only the smooth core with outer Dirichlet data has zero trace (`trace_zero_of_core`);
a `C¹` function need not vanish on the face. Must FAIL to compile. -/
theorem twin_trace_zero_c1 {f : X → ℂ} (hf : ContDiff ℝ 1 f)
    (hs : tsupport f ⊆ ball (0 : X) (b + 1)) (hb : 0 < b) (θ : sphere (0 : X) 1) :
    f (b • (θ : X)) = 0 := by
  exact trace_zero_of_core ⟨hf, hs⟩ hb θ
end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
