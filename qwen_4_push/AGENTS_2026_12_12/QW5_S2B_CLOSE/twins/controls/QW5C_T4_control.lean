import QW5C_Poincare

/-! CONTROL T4: the frozen `PoincareTest`, proved. Must COMPILE. -/

noncomputable section
open MeasureTheory
open QW5.S2bBuild
namespace QW5.S2bClose

theorem control_poincare (a b : ℝ) : PoincareTest a b := poincareTest a b

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
