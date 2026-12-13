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


/-- Control for W5: Minty's trick identifies the flux with the right sign. -/
theorem w5_minty_control (K : SOB1.Coef) {bn : ℕ → Lp E 2 (μΩ Ω)} {b χ : Lp E 2 (μΩ Ω)}
    (hb : ∀ z : Lp E 2 (μΩ Ω), Tendsto (fun n => ⟪bn n, z⟫_ℝ) atTop (𝓝 ⟪b, z⟫_ℝ))
    (hχ : ∀ z : Lp E 2 (μΩ Ω), Tendsto (fun n => ⟪DfLpMap K (bn n), z⟫_ℝ) atTop (𝓝 ⟪χ, z⟫_ℝ))
    (htight : TightOn K bn b χ) :
    DfLpMap K b = χ :=
  minty_flux K hb hχ htight

end QW6.S2bR3

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
