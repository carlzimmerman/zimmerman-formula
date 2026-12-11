import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.GL

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem local_L2_twin {κ a0 : ℝ} (hκ : 0 < κ) (ha : 0 < a0) (a b : E) :
    ‖b‖ ^ 2 ≤ 4 / κ * (κ / 2 * min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) * ‖b‖ ^ 2) + 16 * a0 ^ 2 := by
  have e : 4 / κ * (κ / 2 * min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) * ‖b‖ ^ 2) =
      2 * min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) * ‖b‖ ^ 2 := by field_simp; ring
  rw [e]
  have hmin0 : 0 ≤ min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2 : ℝ) :=
    le_min (by positivity) (by norm_num)
  rcases le_or_gt (4 * a0) ‖b‖ with h | h
  · have hm : 1 / 2 ≤ min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2 : ℝ) := by
      refine le_min ?_ le_rfl
      rw [le_div_iff₀ (by positivity)]; linarith [norm_nonneg a]
    nlinarith [sq_nonneg ‖b‖, sq_nonneg a0]
  · have : ‖b‖ ^ 2 ≤ 16 * a0 ^ 2 := by nlinarith [norm_nonneg b]
    nlinarith [mul_nonneg hmin0 (sq_nonneg ‖b‖)]

end SOB1.GL
