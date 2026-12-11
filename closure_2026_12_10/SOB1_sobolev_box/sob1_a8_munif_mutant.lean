import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.EX

open SOB1.R3 (E3)

theorem uniform_bound_radial_twin {v v' s : ℝ → ℝ} (hv : ∀ t, HasDerivAt v (v' t) t) (hc : Continuous v')
    (hsc : Continuous s) (h0 : v 0 = 0) {T κ : ℝ} (hT : 0 ≤ T) (hκ : 0 < κ)
    (henergy : κ * ∫ t in (0 : ℝ)..T, v' t ^ 2 ≤ ∫ t in (0 : ℝ)..T, s t * v t) :
    ∫ t in (0 : ℝ)..T, v' t ^ 2 ≤ 1 / κ ^ 2 * ∫ t in (0 : ℝ)..T, s t ^ 2 * (1 + t) ^ 2 := by
  have hvc : Continuous v := continuous_iff_continuousAt.2 fun t => (hv t).continuousAt
  have hpos : ∀ t ∈ Icc (0 : ℝ) T, 0 < 1 + t := fun t ht => by linarith [ht.1]
  have hden : ContinuousOn (fun t : ℝ => 1 + t) (Icc 0 T) := (continuous_const.add continuous_id).continuousOn
  have iG : IntervalIntegrable (fun t => v t ^ 2 / (1 + t) ^ 2) volume 0 T := by
    rw [intervalIntegrable_iff_integrableOn_Icc_of_le hT]
    exact ((hvc.pow 2).continuousOn.div (hden.pow 2) fun t ht => pow_ne_zero 2 (hpos t ht).ne').integrableOn_Icc
  have iS : IntervalIntegrable (fun t => s t ^ 2 * (1 + t) ^ 2) volume 0 T :=
    ((hsc.pow 2).mul ((continuous_const.add continuous_id).pow 2)).intervalIntegrable _ _
  have iSV : IntervalIntegrable (fun t => s t * v t) volume 0 T := (hsc.mul hvc).intervalIntegrable _ _
  have hH := SOB1.RN.hardy_1d hv hc h0 hT
  have hmono : ∫ t in (0 : ℝ)..T, s t * v t ≤
      ∫ t in (0 : ℝ)..T, (κ / 8 * (v t ^ 2 / (1 + t) ^ 2) + 2 / κ * (s t ^ 2 * (1 + t) ^ 2)) := by
    refine intervalIntegral.integral_mono_on hT iSV ((iG.const_mul _).add (iS.const_mul _)) fun t ht => ?_
    have hp := hpos t ht
    set w := v t / (1 + t)
    set z := s t * (1 + t)
    have e1 : s t * v t = z * w := by simp only [w, z]; field_simp
    have e2 : v t ^ 2 / (1 + t) ^ 2 = w ^ 2 := by simp only [w]; rw [div_pow]
    have e3 : s t ^ 2 * (1 + t) ^ 2 = z ^ 2 := by simp only [z]; ring
    rw [e1, e2, e3, show κ / 8 * w ^ 2 + 2 / κ * z ^ 2 = (κ ^ 2 * w ^ 2 + 16 * z ^ 2) / (8 * κ) by
      field_simp; ring, le_div_iff₀ (by positivity)]
    nlinarith [sq_nonneg (κ * w - 4 * z)]
  rw [intervalIntegral.integral_add (iG.const_mul _) (iS.const_mul _), intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul] at hmono
  set J := ∫ t in (0 : ℝ)..T, v' t ^ 2
  set S := ∫ t in (0 : ℝ)..T, s t ^ 2 * (1 + t) ^ 2
  have hk : κ * J ≤ 2 * (2 / κ * S) := by nlinarith
  rw [show 4 / κ ^ 2 * S = 2 * (2 / κ * S) / κ by field_simp; ring, le_div_iff₀ hκ]
  linarith

end SOB1.EX
