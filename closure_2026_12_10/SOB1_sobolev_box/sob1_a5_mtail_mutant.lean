import SOB1

open MeasureTheory Real Set Filter Topology Metric

namespace SOB1.R3

local notation "fB" => DRV1.LAT.fB

theorem tail_infinite_energy_twin {c a0 k R0 : ℝ} (hc : 0 < c) (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) (u : E3 → ℝ)
    (htail : ∀ x : E3, R0 ≤ ‖x‖ → k / ‖x‖ ^ 2 ≤ ‖fderiv ℝ u x‖) :
    ¬ Integrable (fun x : E3 => c * fB (‖fderiv ℝ u x‖ / a0)) := by
  intro hI
  set R1 := max R0 (k / a0)
  have hR1 : 0 < R1 := lt_max_of_lt_left hR0
  set I := ∫ x : E3, c * fB (‖fderiv ℝ u x‖ / a0)
  set A := c * k ^ 3 / (3 * a0 ^ 3)
  have hA : 0 < A := by positivity
  have key : ∀ R, R1 ≤ R → 3 * vB * (A * log (R / R1)) ≤ I := by
    intro R hR
    set φ : ℝ → ℝ := fun r => A * r⁻¹ ^ 3
    have hle : ∀ x : E3, (Icc R1 R).indicator φ ‖x‖ ≤ c * fB (‖fderiv ℝ u x‖ / a0) := by
      intro x
      by_cases hx : ‖x‖ ∈ Icc R1 R
      · rw [indicator_of_mem hx]
        have hxp : 0 < ‖x‖ := hR1.trans_le hx.1
        have h1 : k / ‖x‖ ≤ ‖fderiv ℝ u x‖ := htail x ((le_max_left _ _).trans hx.1)
        have h2 : k / (a0 * ‖x‖) ≤ 1 := by
          rw [div_le_one (by positivity)]
          have : k / a0 ≤ ‖x‖ := (le_max_right _ _).trans hx.1
          rw [div_le_iff₀ ha] at this; linarith
        have h3 : k / (a0 * ‖x‖) ≤ ‖fderiv ℝ u x‖ / a0 := by
          rw [div_le_div_iff₀ (by positivity) ha]
          have := (div_le_iff₀ hxp).1 h1
          nlinarith
        have h4 := fB_bounds.1 (mem_Ici.2 (by positivity)) (mem_Ici.2 (by positivity)) h3
        have h5 := fB_bounds.2.2 (k / (a0 * ‖x‖)) ⟨by positivity, h2⟩
        have e : φ ‖x‖ = c * ((k / (a0 * ‖x‖)) ^ 3 / 3) := by
          simp only [φ, A]; field_simp
        rw [e]
        exact mul_le_mul_of_nonneg_left (h5.trans h4) hc.le
      · rw [indicator_of_notMem hx]
        exact mul_nonneg hc.le (fB_nonneg (by positivity))
    have hmono := integral_mono_of_nonneg (Eventually.of_forall fun x => by
        by_cases hx : ‖x‖ ∈ Icc R1 R
        · rw [indicator_of_mem hx]; have : 0 < ‖x‖ := hR1.trans_le hx.1; positivity
        · rw [indicator_of_notMem hx]; simp) hI (Eventually.of_forall hle)
    rw [radial_integral φ hR1 hR] at hmono
    have e : ∫ r in R1..R, r ^ 2 * φ r = A * log (R / R1) := by
      have : ∫ r in R1..R, r ^ 2 * φ r = ∫ r in R1..R, A * r⁻¹ := by
        refine intervalIntegral.integral_congr fun r hr => ?_
        rw [uIcc_of_le hR] at hr
        have : 0 < r := hR1.trans_le hr.1
        simp only [φ]; field_simp
      rw [this, intervalIntegral.integral_const_mul, integral_inv_of_pos hR1 (hR1.trans_le hR)]
    rwa [e] at hmono
  have hv := vB_pos
  set R := R1 * exp (I / (3 * vB * A) + 1)
  have hR : R1 ≤ R := le_mul_of_one_le_right hR1.le (one_le_exp (by
    have : 0 ≤ I := integral_nonneg fun x => mul_nonneg hc.le (fB_nonneg (by positivity))
    positivity))
  have h := key R hR
  rw [show R / R1 = exp (I / (3 * vB * A) + 1) from mul_div_cancel_left₀ _ hR1.ne', log_exp] at h
  have : 3 * vB * (A * (I / (3 * vB * A) + 1)) = I + 3 * vB * A := by field_simp
  rw [this] at h
  have : 0 < 3 * vB * A := by positivity
  linarith

end SOB1.R3
