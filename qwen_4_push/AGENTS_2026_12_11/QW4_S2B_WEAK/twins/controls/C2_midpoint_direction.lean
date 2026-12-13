import QW4S2B_Energy

/-!
# C2 control — the proved direction of the integrated midpoint gap.

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only; adopts nothing;
changes no gate word. This control must COMPILE: it is the twin W2 with the mutation undone.
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

variable {α : Type*} [MeasurableSpace α] {μ : Measure α}
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem midpoint_integrated_control (K : SOB1.Coef) {p q r : α → E}
    (hp : AEStronglyMeasurable p μ) (hq : AEStronglyMeasurable q μ)
    (hr : AEStronglyMeasurable r μ)
    (hBq : Integrable (fun x => Spine4.S2b.formBBregman K (p x) (q x)) μ)
    (hBr : Integrable (fun x => Spine4.S2b.formBBregman K (p x) (r x)) μ)
    (hBm : Integrable (fun x => Spine4.S2b.formBBregman K (p x)
      ((1 / 2 : ℝ) • (q x + r x))) μ) :
    (K.c / (64 * K.a0 ^ 2)) *
        ∫ x, ‖q x - r x‖ ^ 3 / (K.a0 + ‖q x - r x‖) ∂μ ≤
      ∫ x, ((Spine4.S2b.formBBregman K (p x) (q x) +
        Spine4.S2b.formBBregman K (p x) (r x)) / 2 -
        Spine4.S2b.formBBregman K (p x) ((1 / 2 : ℝ) • (q x + r x))) ∂μ :=
  midpoint_integrated K hp hq hr hBq hBr hBm

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
