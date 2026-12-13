import QW5S2B_Floor
namespace QW5.S2bBuild
/-- TWIN T5: strict convexity of the energy asserted from coercivity alone (false: the gradient
map has a kernel without Poincare). Must FAIL to compile. -/
theorem twin_strict_unconditional (K : SOB1.Coef) (hab : a < b) :
    StrictConvexQ (a := a) (b := b) K := by
  intro x y hxy
  have h := Qfun_coercive K hab ((1 / 2 : ℝ) • (x + y))
  have h2 := Qfun_le K x
  linarith
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
