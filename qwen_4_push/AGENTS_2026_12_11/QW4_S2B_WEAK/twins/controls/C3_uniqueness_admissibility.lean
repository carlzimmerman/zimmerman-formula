import QW4S2B_Energy

/-!
# C3 control — a.e. uniqueness with the midpoint minimality input kept.

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only; adopts nothing;
changes no gate word. This control must COMPILE: it is the twin W3 with the mutation undone
(the minimality direction `(E1+E2)/2 ≤ Emid` is present).
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

variable {α : Type*} [MeasurableSpace α] {μ : Measure α}
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem minimizer_unique_ae_control (K : SOB1.Coef) {q1 q2 : α → E}
    (hq1 : AEStronglyMeasurable q1 μ) (hq2 : AEStronglyMeasurable q2 μ)
    (hdens : Integrable (fun x => ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖)) μ)
    {C E1 E2 Emid : ℝ} (hC : 0 < C)
    (hgap : C * ∫ x, ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖) ∂μ ≤
      (E1 + E2) / 2 - Emid)
    (hmin : (E1 + E2) / 2 ≤ Emid) :
    (fun x => ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖)) =ᵐ[μ] 0 ∧
      q1 =ᵐ[μ] q2 :=
  minimizer_unique_ae K hq1 hq2 hdens hC hgap hmin

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
