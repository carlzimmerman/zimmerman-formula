import QWMD_D1
-- CONTROL T5: the proved witness statement for the whole chain (existence AND uniqueness).
namespace QW5.S2bMulti
example :
    ∃! x : H (Set.Ioo (0 : ℝ) 1), ∀ y : H (Set.Ioo (0 : ℝ) 1),
      Qfun coefOne x - (0 : H (Set.Ioo (0 : ℝ) 1) →L[ℝ] ℝ) x ≤
        Qfun coefOne y - (0 : H (Set.Ioo (0 : ℝ) 1) →L[ℝ] ℝ) y :=
  existsUniqueMin_witness_interval
end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
