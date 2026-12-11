import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.RN

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem neon_ineq_twin (a b : E) :
    1 / 2 * (‖a‖ + ‖b‖) * ‖b‖ ^ 2 ≤ inner ℝ (‖a + b‖ • (a + b) - ‖a‖ • a) b := by
  have := radial_lower (h := id) (fun _ _ _ _ h => h) a b
  simp only [radF, id] at this
  have hb := norm_b_le a b
  have hy := norm_nonneg (a + b)
  nlinarith [sq_nonneg ‖b‖]

end SOB1.RN
