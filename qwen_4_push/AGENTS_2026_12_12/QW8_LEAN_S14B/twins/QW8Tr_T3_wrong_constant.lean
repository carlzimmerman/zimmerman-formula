import QW8Tr_TraceW
noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- TWIN T3: F5 with the constant `sqrt (2 (b-a)) / a²` — the `(a² + b²)` of the proved
constant replaced by `1`. The true bound does not give this one (it is strictly smaller
whenever `a² + b² > 1`); the proof must FAIL to compile. -/
theorem twin_trace_small_constant (ha : 0 < a) (hab : a < b) (u : SmoothShell b) :
    ‖trAfun (a := a) u‖ ≤ Real.sqrt (2 * (b - a)) / a ^ 2 * ‖gradFun (a := a) u‖ := by
  have h := trAfun_bound (a := a) (b := b) ha hab u
  have h2 : Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖gradFun (a := a) u‖
      ≤ Real.sqrt (2 * (b - a)) / a ^ 2 * ‖gradFun (a := a) u‖ := by
    refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
    refine div_le_div_of_nonneg_right ?_ (by positivity)
    exact Real.sqrt_le_sqrt (by nlinarith [sq_nonneg a, sq_nonneg b, sq_nonneg (a - b)])
  exact le_trans h h2

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
