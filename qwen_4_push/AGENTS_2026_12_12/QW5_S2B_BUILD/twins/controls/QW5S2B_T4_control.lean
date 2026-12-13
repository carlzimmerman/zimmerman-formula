import QW5S2B_Poincare
namespace QW5.S2bBuild
/-- CONTROL T4: the frozen Poincare statement, taken as its named hypothesis. Must COMPILE. -/
theorem control_poincare (hP : PoincareCC a b) (u : SmoothCC a b) :
    (∫ x, u.1 x ^ 2 ∂(μΩ a b)) ≤ (b - a) ^ 2 * ∫ x, deriv u.1 x ^ 2 ∂(μΩ a b) :=
  hP u
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
