import QWMD_Poincare1
-- TWIN T1: the Poincare constant of the interval class is HALF the record's (b-a)^2.
-- The lane's `poincareTest_interval` proves the constant `(b-a)^2`; the halved statement is not
-- derivable from it. This file must FAIL on content.
namespace QW5.S2bMulti
example (a b : ℝ) : PoincareTest (E := ℝ) ((b - a) ^ 2 / 2) (Set.Ioo a b) :=
  poincareTest_interval a b
end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
