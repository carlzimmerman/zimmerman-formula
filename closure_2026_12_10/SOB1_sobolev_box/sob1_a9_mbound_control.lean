import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.GL

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem bound3_twin {α : Type*} [MeasurableSpace α] {μ : Measure α} {κ a0 : ℝ} (hκ : 0 < κ) (ha : 0 < a0)
    {a b R : α → E}
    (hD : Integrable (fun x => κ * inner ℝ (SOB1.gB a0 (a x + b x) - SOB1.gB a0 (a x)) (b x)) μ)
    (hRb : Integrable (fun x => inner ℝ (R x) (b x)) μ)
    (hRw : Integrable (fun x => ‖R x‖ ^ 2 / wt κ a0 (a x)) μ)
    (hE : ∫ x, κ * inner ℝ (SOB1.gB a0 (a x + b x) - SOB1.gB a0 (a x)) (b x) ∂μ = ∫ x, inner ℝ (R x) (b x) ∂μ)
    (hw : ∀ᵐ x ∂μ, 0 < wt κ a0 (a x)) :
    ∫ x, κ * inner ℝ (SOB1.gB a0 (a x + b x) - SOB1.gB a0 (a x)) (b x) ∂μ ≤ ∫ x, ‖R x‖ ^ 2 / wt κ a0 (a x) ∂μ := by
  have hpt : (fun x => inner ℝ (R x) (b x)) ≤ᵐ[μ]
      fun x => (‖R x‖ ^ 2 / wt κ a0 (a x)) / 2 +
        (κ * inner ℝ (SOB1.gB a0 (a x + b x) - SOB1.gB a0 (a x)) (b x)) / 2 := by
    filter_upwards [hw] with x hx
    have := bound3_pointwise hκ ha (a x) (b x) (R x) hx
    rw [div_div, mul_comm (wt κ a0 (a x)) 2]; linarith
  have hi := integral_mono_ae hRb ((hRw.div_const 2).add (hD.div_const 2)) hpt
  have hsum := integral_add (hRw.div_const 2) (hD.div_const 2)
  simp only [Pi.add_apply] at hi
  rw [hsum, integral_div, integral_div, hE] at hi
  rw [hE]; linarith

end SOB1.GL
