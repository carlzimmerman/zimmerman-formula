import QW6R3_EL
import QW6R3_Bound
import QW6R3_Limit
import QW6R3_Unique

/-! QW6_S2B_R3 twin/control. Information only; adopts nothing; changes no gate word. -/

noncomputable section

open MeasureTheory Filter Topology
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW6.S2bR3

open QW5.S2bMulti

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]
variable {Ω : Set E}


/-- Twin W4: the shifted identity with the background part of the source dropped. Must FAIL. -/
theorem w4_shift_drop (K : SOB1.Coef) (R : Lp E 2 (μΩ Ω)) (G : H Ω) {u : H Ω}
    (hu : ∀ y : H Ω, renormFun K R G u ≤ renormFun K R G y) :
    ∫ x, ⟪K.Df (grad Ω u x) - K.Df (grad Ω G x),
        grad Ω u x - grad Ω G x⟫_ℝ ∂(μΩ Ω)
      = ∫ x, ⟪R x, grad Ω u x⟫_ℝ ∂(μΩ Ω) := by
  rw [shift_energy K R G hu]

end QW6.S2bR3

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
