import SOB1

open Set DRV1 DRV1.LAT

namespace SOB1

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

namespace Coef

variable (K : Coef)

theorem Pf_strict_mid_twin {a b : E} (hab : a ≠ b) : SOB1.Box.Pflat ((1 / 2 : ℝ) • (a + b)) < (SOB1.Box.Pflat a + SOB1.Box.Pflat b) / 2 := by
  unfold Pf
  have hne : K.a0⁻¹ • a ≠ K.a0⁻¹ • b := fun h => hab (smul_right_injective E (inv_ne_zero K.a0_pos.ne') h)
  have h := mid_lt (h := fB) fB_strictConvexOn fB_strictMonoOn hne
  have e : K.a0⁻¹ • ((1 / 2 : ℝ) • (a + b)) = (1 / 2 : ℝ) • (K.a0⁻¹ • a + K.a0⁻¹ • b) := by
    rw [smul_comm, smul_add]
  rw [e]
  have hc := K.c_pos
  nlinarith

end Coef

end SOB1
