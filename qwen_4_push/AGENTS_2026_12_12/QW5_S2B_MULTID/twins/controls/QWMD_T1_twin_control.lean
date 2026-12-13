import QWMD_Poincare1
-- CONTROL T1: the same statement with the record's constant `(b-a)^2`, obtained from the lane.
namespace QW5.S2bMulti
example (a b : ℝ) : PoincareTest (E := ℝ) ((b - a) ^ 2) (Set.Ioo a b) :=
  poincareTest_interval a b
end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
