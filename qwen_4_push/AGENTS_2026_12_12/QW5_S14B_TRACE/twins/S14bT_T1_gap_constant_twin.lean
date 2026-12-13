import S14bT_Gap
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT
/-- TWIN T1: the shell's gap with the constant `b(b−a)/a` instead of its square — false, the
graded shell's constant is `(b(b−a)/a)²` (`shell_gap`). Must FAIL to compile. -/
theorem twin_gap_no_square (ha : 0 < a) (hab : a < b) {f : X → ℂ}
    (hf : ContDiff ℝ 1 f) (hs : tsupport f ⊆ ball (0 : X) b) :
    ∫ x in gradedShell a b, ‖f x‖ ^ 2
      ≤ (b * (b - a) / a) * ∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2 := by
  have h := shell_gap ha hab hf hs
  nlinarith [h, norm_nonneg (f 0), sq_nonneg (b * (b - a) / a)]
end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
