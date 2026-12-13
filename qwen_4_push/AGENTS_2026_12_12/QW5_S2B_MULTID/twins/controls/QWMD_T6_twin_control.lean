import QWMD_PoincareD
import Mathlib.Analysis.InnerProductSpace.PiL2
-- CONTROL T6: the `n = 2` class through its own theorem, with the Hölder factor
-- `vol(Ω)^(1/2)` present in the constant. This is the twin with its mutation undone.
open MeasureTheory
namespace QW5.S2bMulti
example : PoincareTest
    (((eLpNormLESNormFDerivOfLeConst ℝ
        (volume : Measure (EuclideanSpace ℝ (Fin 2))) (Metric.ball 0 1) 1 2 : ℝ) *
      (volume (Metric.ball (0 : EuclideanSpace ℝ (Fin 2)) 1)).toReal ^ (1 / 2 : ℝ)) ^ 2)
    (Metric.ball (0 : EuclideanSpace ℝ (Fin 2)) 1) :=
  poincareTest_of_finrank_two (E := EuclideanSpace ℝ (Fin 2)) (by
    rw [finrank_euclideanSpace_fin]) measurableSet_ball Metric.isBounded_ball
end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
