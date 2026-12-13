import QW4S2B_Energy

/-!
# W4 — the frozen twin: the splitting constant tightened from `2*a0` to `a0`.

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only; adopts nothing;
changes no gate word. This twin must FAIL to compile: the constant `2*a0` in T4 is attained
(qw4s2b_math.py: q = 1 on a set of measure 1/2 with a0 = 1 gives LHS = RHS = 1/2), so `a0`
is false. The control file keeps `2*a0` and compiles.
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

variable {α : Type*} [MeasurableSpace α] {μ : Measure α}
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- W4 mutant: `a0` in place of `2*a0` in the small-part splitting bound. -/
theorem split_bounds_w4 (K : SOB1.Coef) {q : α → E}
    (hq : AEStronglyMeasurable q μ)
    (hM : Integrable (fun x => ‖q x‖ ^ 3 / (K.a0 + ‖q x‖)) μ) :
    ∫ x in {x | ‖q x‖ ≤ K.a0}, ‖q x‖ ^ 3 ∂μ ≤
      K.a0 * ∫ x, ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) ∂μ := by
  exact (split_bounds K hq hM).1

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
