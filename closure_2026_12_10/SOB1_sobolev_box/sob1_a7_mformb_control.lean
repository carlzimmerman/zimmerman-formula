import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.RN

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem formB_lower_twin {a0 : ℝ} (ha : 0 < a0) (a b : E) :
    1 / 2 * min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) * ‖b‖ ^ 2 ≤ inner ℝ (SOB1.gB a0 (a + b) - SOB1.gB a0 a) b := by
  set h : ℝ → ℝ := fun s => DRV1.muB (s / a0)
  have hm : MonotoneOn h (Ici 0) := fun x hx y hy hxy =>
    SOB1.muB_mono (div_nonneg hx ha.le) (div_nonneg hy ha.le) (div_le_div_of_nonneg_right hxy ha.le)
  have hl := radial_lower hm a b
  have hg : ∀ p : E, SOB1.gB a0 p = radF h p := fun p => rfl
  rw [hg, hg]
  have hx := norm_nonneg a
  have hy := norm_nonneg (a + b)
  have hb := norm_b_le a b
  set s0 := (‖a‖ + ‖b‖) / 4
  have hs0 : 0 ≤ s0 := by positivity
  have hmax : s0 ≤ max ‖a‖ ‖a + b‖ := by
    have := le_max_left ‖a‖ ‖a + b‖
    have := le_max_right ‖a‖ ‖a + b‖
    simp only [s0]; linarith
  have hhm : h s0 ≤ h ‖a‖ + h ‖a + b‖ := by
    have h1 := hm hs0 (le_trans hs0 hmax) hmax
    have n1 : 0 ≤ h ‖a‖ := SOB1.muB_nonneg' (div_nonneg hx ha.le)
    have n2 : 0 ≤ h ‖a + b‖ := SOB1.muB_nonneg' (div_nonneg hy ha.le)
    rcases le_total ‖a‖ ‖a + b‖ with hle | hle
    · rw [max_eq_right hle] at h1; linarith
    · rw [max_eq_left hle] at h1; linarith
  have hlow : min ((‖a‖ + ‖b‖) / (8 * a0)) (1 / 2) ≤ h s0 := by
    have := muB_lower ha hs0
    have e : s0 / (2 * a0) = (‖a‖ + ‖b‖) / (8 * a0) := by simp only [s0]; field_simp; ring
    rw [e] at this; exact this
  have hb2 := sq_nonneg ‖b‖
  nlinarith [mul_le_mul_of_nonneg_right (hlow.trans hhm) hb2]

end SOB1.RN
