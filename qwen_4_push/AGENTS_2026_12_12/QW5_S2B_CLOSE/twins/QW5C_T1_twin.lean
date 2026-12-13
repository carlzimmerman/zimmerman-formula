import QW5C_Mid

/-! TWIN T1: `MidpointGap` with the exact-density coefficient `K.c / K.a0 ^ 2` deleted.
The frozen statement carries that factor; the record's pointwise engine produces it and nothing
else. False for `K.c / K.a0 ^ 2 < 1`. Must FAIL to compile. -/

noncomputable section
open MeasureTheory
open QW5.S2bBuild
namespace QW5.S2bClose

theorem twin_midpoint_no_coef (K : SOB1.Coef) (a b : ℝ) :
    ∀ x y : H a b,
      phidens K (x - y) ≤ (Qfun K x + Qfun K y) / 2 - Qfun K ((1 / 2 : ℝ) • (x + y)) := by
  intro x y
  have h := midpointGap K a b x y
  linarith

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
