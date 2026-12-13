import QW4S2B_Energy

/-!
# C4 control — the splitting constant `2*a0`.

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only; adopts nothing;
changes no gate word. This control must COMPILE: it is the twin W4 with the mutation undone.
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

variable {α : Type*} [MeasurableSpace α] {μ : Measure α}
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem split_bounds_control (K : SOB1.Coef) {q : α → E}
    (hq : AEStronglyMeasurable q μ)
    (hM : Integrable (fun x => ‖q x‖ ^ 3 / (K.a0 + ‖q x‖)) μ) :
    ∫ x in {x | ‖q x‖ ≤ K.a0}, ‖q x‖ ^ 3 ∂μ ≤
      2 * K.a0 * ∫ x, ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) ∂μ :=
  (split_bounds K hq hM).1

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
