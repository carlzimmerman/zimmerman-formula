import QW8Tr_Trace
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- TWIN T1: F2 with `ha : 0 < a` deleted — the inner-face trace bound claimed for every
`a < b`, including `a ≤ 0`, where the constant `2 / (a² (b-a))` is meaningless. The true
theorem needs `0 < a`; the proof must FAIL to compile. -/
theorem twin_inner_trace_no_pos (hab : a < b) (f : X → ℂ) (hf : ContDiff ℝ 1 f)
    (hs : tsupport f ⊆ ball (0 : X) b) :
    ∫ θ : sphere (0 : X) 1, ‖f (a • (θ : X))‖ ^ 2 ∂(volume : Measure X).toSphere
      ≤ 2 / (a ^ 2 * (b - a)) * (∫ x in gradedShell a b, ‖f x‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2) := by
  exact shell_trace_bound_inner (by positivity) hab hf hs

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
