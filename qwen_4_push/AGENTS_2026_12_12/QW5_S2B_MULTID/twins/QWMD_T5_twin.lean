import QWMD_D1
-- TWIN T5: the floor is claimed to be VACUOUS in the coefficient — every `K` gives the zero energy.
-- The lane proves only the minimiser statement; `Qfun K x = 0` for all `x` and all `K` is false
-- (the density is `c fB(|g|/a0) > 0` on non-zero gradients). Must FAIL.
namespace QW5.S2bMulti
example (K : SOB1.Coef) (x : H (Set.Ioo (0 : ℝ) 1)) : Qfun K x = 0 :=
  existsUniqueMin_witness_interval.unique ⟨0, fun _ => le_rfl⟩ x
end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
