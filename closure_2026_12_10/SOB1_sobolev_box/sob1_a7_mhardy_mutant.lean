import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.RN

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem hardy_1d_twin {v v' : ℝ → ℝ} (hv : ∀ t, HasDerivAt v (v' t) t) (hc : Continuous v') (h0 : v 0 = 0)
    {T : ℝ} (hT : 0 ≤ T) :
    ∫ t in (0 : ℝ)..T, v t ^ 2 / (1 + t) ^ 2 ≤ 3 * ∫ t in (0 : ℝ)..T, v' t ^ 2 := by
  have hvc : Continuous v := continuous_iff_continuousAt.2 fun t => (hv t).continuousAt
  have hI : uIcc 0 T = Icc 0 T := uIcc_of_le hT
  have hpos : ∀ t ∈ Icc (0 : ℝ) T, 0 < 1 + t := fun t ht => by linarith [ht.1]
  have hden : ContinuousOn (fun t : ℝ => 1 + t) (Icc 0 T) := (continuous_const.add continuous_id).continuousOn
  have cg : ContinuousOn (fun t => v t ^ 2 / (1 + t) ^ 2) (Icc 0 T) :=
    (hvc.pow 2).continuousOn.div (hden.pow 2) fun t ht => by have := hpos t ht; positivity
  have cq : ContinuousOn (fun t => 2 * v t * v' t / (1 + t)) (Icc 0 T) :=
    ((continuous_const.mul hvc).mul hc).continuousOn.div hden fun t ht => (hpos t ht).ne'
  have cJ : Continuous fun t => v' t ^ 2 := hc.pow 2
  have iG : IntervalIntegrable (fun t => v t ^ 2 / (1 + t) ^ 2) volume 0 T := by
    rw [intervalIntegrable_iff_integrableOn_Icc_of_le hT]; exact cg.integrableOn_Icc
  have iQ : IntervalIntegrable (fun t => 2 * v t * v' t / (1 + t)) volume 0 T := by
    rw [intervalIntegrable_iff_integrableOn_Icc_of_le hT]; exact cq.integrableOn_Icc
  have iJ : IntervalIntegrable (fun t => v' t ^ 2) volume 0 T := cJ.intervalIntegrable _ _
  have hd : ∀ t ∈ uIcc 0 T, HasDerivAt (fun t => v t ^ 2 / (1 + t))
      (2 * v t * v' t / (1 + t) - v t ^ 2 / (1 + t) ^ 2) t := by
    intro t ht
    rw [hI] at ht
    have hp := hpos t ht
    have h1 := ((hv t).mul (hv t)).div ((hasDerivAt_id' t).const_add 1) hp.ne'
    have e : (fun x => v x ^ 2 / (1 + x)) = fun x => v x * v x / (1 + x) := by funext x; ring
    rw [e]; exact h1.congr_deriv (by simp only [Pi.mul_apply]; field_simp; ring)
  have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt hd (iQ.sub iG)
  rw [intervalIntegral.integral_sub iQ iG, h0] at hftc
  have hT0 : 0 ≤ v T ^ 2 / (1 + T) := by have := hpos T ⟨hT, le_rfl⟩; positivity
  have hmono : ∫ t in (0 : ℝ)..T, 2 * v t * v' t / (1 + t) ≤
      ∫ t in (0 : ℝ)..T, (1 / 2 * (v t ^ 2 / (1 + t) ^ 2) + 2 * v' t ^ 2) := by
    refine intervalIntegral.integral_mono_on hT iQ ((iG.const_mul _).add (iJ.const_mul _)) fun t ht => ?_
    have hp := hpos t ht
    have e1 : 2 * v t * v' t / (1 + t) = 2 * (v t / (1 + t)) * v' t := by field_simp
    have e2 : v t ^ 2 / (1 + t) ^ 2 = (v t / (1 + t)) ^ 2 := by rw [div_pow]
    rw [e1, e2]
    nlinarith [sq_nonneg (v t / (1 + t) - 2 * v' t)]
  rw [intervalIntegral.integral_add (iG.const_mul _) (iJ.const_mul _), intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul] at hmono
  simp only [zero_pow two_ne_zero, add_zero, zero_div, sub_zero] at hftc
  linarith

end SOB1.RN
