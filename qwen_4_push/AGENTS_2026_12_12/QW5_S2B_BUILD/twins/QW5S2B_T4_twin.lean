import QW5S2B_Poincare
namespace QW5.S2bBuild
/-- TWIN T4: Poincare with the constant `(b-a)` instead of `(b-a)^2` (false on short intervals).
Must FAIL to compile. -/
theorem twin_poincare_short (hP : PoincareCC a b) (hab : a < b) (u : SmoothCC a b) :
    (∫ x, u.1 x ^ 2 ∂(μΩ a b)) ≤ (b - a) * ∫ x, deriv u.1 x ^ 2 ∂(μΩ a b) := by
  have h := hP u
  nlinarith [h]
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
