import S14bT_Gap
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT
/-- CONTROL C1: the shell's gap exactly as proved (`shell_gap`), constant `(b(b−a)/a)²`.
Must COMPILE. -/
theorem control_gap (ha : 0 < a) (hab : a < b) {f : X → ℂ}
    (hf : ContDiff ℝ 1 f) (hs : tsupport f ⊆ ball (0 : X) b) :
    ∫ x in gradedShell a b, ‖f x‖ ^ 2
      ≤ (b * (b - a) / a) ^ 2 * ∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2 :=
  shell_gap ha hab hf hs
end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
