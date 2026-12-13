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


/-- Control for W3: the exact coercivity weight of form B's flux. -/
theorem w3_wt_control (K : SOB1.Coef) (a b : E) :
    SOB1.GL.wt (kappa K) K.a0 a * ‖b‖ ^ 2 ≤
      kappa K * ⟪SOB1.gB K.a0 (a + b) - SOB1.gB K.a0 a, b⟫_ℝ :=
  wt_coercive K a b

end QW6.S2bR3

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
