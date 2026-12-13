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


/-- Twin W1: the sign of the weak equation reversed. Must FAIL. -/
theorem w1_el_wrongsign (K : SOB1.Coef) (ell : H Ω →L[ℝ] ℝ) {u : H Ω}
    (hmin : ∀ y : H Ω, Jfun K ell u ≤ Jfun K ell y) (v : H Ω) :
    subgradFun K u v = -ell v := by
  rw [el_of_min K ell hmin v]

end QW6.S2bR3

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
