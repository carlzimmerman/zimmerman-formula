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


/-- Control for W6: uniqueness in the decay class, with the decay hypothesis supplied. -/
theorem w6_unique_control {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0)
    {ρ uref u1 u2 : SOB1.R3.E3 → ℝ}
    (h1 : SOB1.R3U.WeakSol (SOB1.R3U.AB hG ha) ρ u1)
    (h2 : SOB1.R3U.WeakSol (SOB1.R3U.AB hG ha) ρ u2)
    (hlim : Tendsto (fun x => u1 x - u2 x) (cocompact (SOB1.R3.E3)) (𝓝 0))
    {K R0 ε : ℝ} (hε : 0 < ε)
    (hdec : ∀ x : SOB1.R3.E3, R0 ≤ ‖x‖ →
      |u1 x - u2 x| * ‖SOB1.R3U.AB hG ha (fderiv ℝ u1 x) -
        SOB1.R3U.AB hG ha (fderiv ℝ u2 x)‖ ≤ K * ‖x‖ ^ (-(2 + ε))) :
    u1 = u2 :=
  SOB1.R3U.formB_unique_R3 hG ha h1 h2 hlim hε hdec

end QW6.S2bR3

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
