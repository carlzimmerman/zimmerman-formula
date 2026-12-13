import QW5C_Poincare

/-! TWIN T2: `StrictConvexQ` with the midpoint inequality REVERSED. The frozen statement says
the midpoint value is strictly LESS than the average. Must FAIL to compile. -/

noncomputable section
open MeasureTheory
open QW5.S2bBuild
namespace QW5.S2bClose

theorem twin_strict_rev (K : SOB1.Coef) (a b : ℝ) :
    ∀ x y : H a b, x ≠ y →
      (Qfun K x + Qfun K y) / 2 < Qfun K ((1 / 2 : ℝ) • (x + y)) := by
  intro x y hne
  have h := strictConvexQ K a b x y hne
  linarith

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
