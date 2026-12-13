import QWMD_PoincareD
-- TWIN T6: the two dimension classes of `PoincareTest` are claimed to be one, i.e. the
-- `n ≥ 3` theorem (exponent `p = 2`) is applied at `n = 2`. The GNS hypothesis
-- `2 < finrank R E` is false at `finrank = 2`, so this MUST FAIL.
open MeasureTheory
namespace QW5.S2bMulti
example : PoincareTest
    ((eLpNormLESNormFDerivOfLeConst ℝ
        (volume : Measure (EuclideanSpace ℝ (Fin 2))) (Metric.ball 0 1) 2 2 : ℝ) ^ 2)
    (Metric.ball (0 : EuclideanSpace ℝ (Fin 2)) 1) :=
  poincareTest_of_three_le (E := EuclideanSpace ℝ (Fin 2)) (by norm_num)
    measurableSet_ball Metric.isBounded_ball
end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
