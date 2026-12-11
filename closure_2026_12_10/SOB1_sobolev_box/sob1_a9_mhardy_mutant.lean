import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.GL

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem hardy_critical_twin {L : ℝ} (hL : 1 < L) :
    (∀ r, 0 < r → HasDerivAt (fun s => Real.log (L / s) / Real.sqrt (Real.log L))
        (-1 / (r * Real.sqrt (Real.log L))) r) ∧
      ∫ r in (1 : ℝ)..L, (-1 / (r * Real.sqrt (Real.log L))) ^ 2 * r = 1 / 2 ∧
      Real.log (L / 1) / Real.sqrt (Real.log L) = Real.sqrt (Real.log L) := by
  have hl : 0 < Real.log L := Real.log_pos hL
  have hs : 0 < Real.sqrt (Real.log L) := Real.sqrt_pos.2 hl
  have hss : Real.sqrt (Real.log L) ^ 2 = Real.log L := Real.sq_sqrt hl.le
  refine ⟨fun r hr => ?_, ?_, ?_⟩
  · have h1 : HasDerivAt (fun s => L / s) (-L / r ^ 2) r := by
      have := (hasDerivAt_inv hr.ne').const_mul L
      have e1 : (fun y => L * y⁻¹) = fun s => L / s := funext fun s => (div_eq_mul_inv L s).symm
      rw [e1] at this
      exact this.congr_deriv (by field_simp)
    have h2 := (h1.log (by positivity)).div_const (Real.sqrt (Real.log L))
    refine h2.congr_deriv ?_
    have hL0 : (0:ℝ) < L := by linarith
    field_simp
  · have e : ∀ r ∈ uIcc (1 : ℝ) L, (-1 / (r * Real.sqrt (Real.log L))) ^ 2 * r = r⁻¹ / Real.log L := by
      intro r hr
      have hr0 : 0 < r := by
        rcases uIcc_of_le hL.le ▸ hr with ⟨h, _⟩; linarith
      rw [div_pow, mul_pow, hss]; field_simp
    rw [intervalIntegral.integral_congr e, intervalIntegral.integral_div,
      integral_inv_of_pos one_pos (by linarith), div_one, div_self hl.ne']
  · rw [div_one, div_eq_iff hs.ne', ← sq, hss]

end SOB1.GL
