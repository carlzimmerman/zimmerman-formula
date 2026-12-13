import QW5C_Poincare

/-! TWIN T4: `PoincareTest` with the exact constant `(b - a) ^ 2` replaced by `(b - a) / 2`.
False (for `b - a > 2` the constant is smaller than `(b-a)^2` and the test class contains
bumps of that width). Must FAIL to compile. -/

noncomputable section
open MeasureTheory
open QW5.S2bBuild
namespace QW5.S2bClose

theorem twin_poincare_constant (a b : ℝ) :
    ∀ u : SmoothCC a b,
      (∫ x, u.1 x ^ 2 ∂(μΩ a b)) ≤ (b - a) / 2 * ∫ x, deriv u.1 x ^ 2 ∂(μΩ a b) := by
  intro u
  have h := poincareTest a b u
  nlinarith [h]

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
