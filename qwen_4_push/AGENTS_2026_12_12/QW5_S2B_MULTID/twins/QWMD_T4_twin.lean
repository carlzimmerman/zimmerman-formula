import QWMD_D1
-- TWIN T4: `ExistsUniqueMin` with a STRICT inequality. At `y = x` the strict form is false, and it
-- is not derivable from the lane's `<=` form. Must FAIL.
namespace QW5.S2bMulti
example (K : SOB1.Coef) (a b : ℝ) (ell : H (Set.Ioo a b) →L[ℝ] ℝ) :
    ∃! x : H (Set.Ioo a b), ∀ y : H (Set.Ioo a b),
      Qfun K x - ell x < Qfun K y - ell y :=
  existsUniqueMin_interval K a b ell
end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
