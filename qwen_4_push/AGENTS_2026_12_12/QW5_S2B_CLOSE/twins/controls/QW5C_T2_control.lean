import QW5C_Poincare

/-! CONTROL T2: the frozen `StrictConvexQ`, proved. Must COMPILE. -/

noncomputable section
open MeasureTheory
open QW5.S2bBuild
namespace QW5.S2bClose

theorem control_strict (K : SOB1.Coef) (a b : ℝ) : StrictConvexQ K a b := strictConvexQ K a b

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
