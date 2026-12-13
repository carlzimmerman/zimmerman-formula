import QW5S2B_Floor
namespace QW5.S2bBuild
/-- CONTROL T5: the frozen strict-convexity statement is a proposition (not asserted). Must
COMPILE. -/
theorem control_strict (K : SOB1.Coef) : StrictConvexQ (a := a) (b := b) K → StrictConvexQ (a := a) (b := b) K :=
  id
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
