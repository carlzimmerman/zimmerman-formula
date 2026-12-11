import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.RN

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem radial_lower_twin {h : ℝ → ℝ} (hm : MonotoneOn h (Ici 0)) (a b : E) :
    (h ‖a‖ + h ‖a + b‖) * ‖b‖ ^ 2 / 2 ≤ inner ℝ (radF h (a + b) - radF h a) b := by
  rw [radial_identity]
  have hx := norm_nonneg a
  have hy := norm_nonneg (a + b)
  have : 0 ≤ (h ‖a + b‖ - h ‖a‖) * (‖a + b‖ ^ 2 - ‖a‖ ^ 2) := by
    rcases le_total ‖a‖ ‖a + b‖ with hle | hle
    · exact mul_nonneg (sub_nonneg.2 (hm hx hy hle)) (by nlinarith)
    · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.2 (hm hy hx hle)) (by nlinarith)
  linarith

end SOB1.RN
