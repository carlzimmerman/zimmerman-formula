import SOB1

open MeasureTheory Real Set Filter Topology Metric

namespace SOB1.R3

local notation "fB" => DRV1.LAT.fB

theorem unbounded_below_twin {c a0 R0 M : ℝ} (hc : 0 < c) (ha : 0 < a0) (hR0 : 0 < R0) (hM : 0 < M)
    (ρ : E3 → ℝ) (hsupp : ∀ x : E3, R0 < ‖x‖ → ρ x = 0) (hmass : ∫ x, ρ x = M) (C : ℝ) :
    ∃ lam R : ℝ, 0 < lam ∧ R0 < R ∧ (∀ y : E3, R < ‖y‖ → -lam * psi R0 R ‖y‖ = 0) ∧
      Integrable (fun x : E3 => c * fB (‖fderiv ℝ (fun y : E3 => -lam * psi R0 R ‖y‖) x‖ / a0)) ∧
      Efun c a0 ρ (fun y : E3 => -lam * psi R0 R ‖y‖) ≤ -C := by
  have hv := vB_pos
  set lam := sqrt (M * a0 ^ 3 / (4 * vB * c))
  have hlam : 0 < lam := sqrt_pos.2 (by positivity)
  have hlam2 : lam ^ 2 = M * a0 ^ 3 / (4 * vB * c) := sq_sqrt (by positivity)
  set L := 2 * max C 0 / (lam * M) + 1
  have hL : 1 ≤ L := by have : 0 ≤ 2 * max C 0 / (lam * M) := by positivity
                        linarith
  set R := R0 * exp L
  have hRR : R0 < R := lt_mul_of_one_lt_right hR0 (one_lt_exp_iff.2 (by linarith))
  have hLR : log (R / R0) = L := by rw [show R / R0 = exp L from mul_div_cancel_left₀ _ hR0.ne', log_exp]
  set u : E3 → ℝ := fun y => -lam * psi R0 R ‖y‖
  set φ : ℝ → ℝ := fun r => c * fB (lam / (a0 * r))
  -- the density, a.e.
  have hae : (fun x : E3 => c * fB (‖fderiv ℝ u x‖ / a0)) =ᵐ[volume] fun x => (Icc R0 R).indicator φ ‖x‖ := by
    have s1 := measure_eq_zero_iff_ae_notMem.1 (Measure.addHaar_sphere (volume : Measure E3) 0 R0)
    have s2 := measure_eq_zero_iff_ae_notMem.1 (Measure.addHaar_sphere (volume : Measure E3) 0 R)
    filter_upwards [s1, s2] with x h1 h2
    simp only [mem_sphere_iff_norm, sub_zero] at h1 h2
    by_cases hx : ‖x‖ ∈ Icc R0 R
    · have hlo : R0 < ‖x‖ := lt_of_le_of_ne hx.1 (Ne.symm h1)
      have hhi : ‖x‖ < R := lt_of_le_of_ne hx.2 h2
      rw [indicator_of_mem hx, trial_grad hR0 hlam hlo hhi]
      simp only [φ]; congr 2; field_simp
    · rw [indicator_of_notMem hx]
      have : ‖x‖ < R0 ∨ R < ‖x‖ := by
        simp only [mem_Icc, not_and_or, not_le] at hx; exact hx
      rw [trial_grad_zero this hRR, norm_zero, zero_div, fB_zero, mul_zero]
  have hφc : ContinuousOn (fun r => r ^ 2 * φ r) (Icc R0 R) := fun r hr => by
    have hr0 : 0 < r := hR0.trans_le hr.1
    refine ((continuousAt_id.pow 2).mul (continuousAt_const.mul ?_)).continuousWithinAt
    exact (fB_cont (by positivity)).comp (continuousAt_const.div (continuousAt_const.mul continuousAt_id)
      (by positivity))
  have hint : Integrable (fun x : E3 => c * fB (‖fderiv ℝ u x‖ / a0)) := by
    refine Integrable.congr ?_ hae.symm
    rw [integrable_fun_norm_addHaar volume, finrank_euclideanSpace_fin]
    have e : (fun y : ℝ => y ^ (3 - 1) • (Icc R0 R).indicator φ y) = (Icc R0 R).indicator (fun y => y ^ 2 * φ y) := by
      funext y; by_cases hy : y ∈ Icc R0 R <;> simp [hy]
    rw [e]
    exact ((integrable_indicator_iff measurableSet_Icc).2 (hφc.integrableOn_Icc)).integrableOn
  -- the energy bound
  have hE1 : ∫ x : E3, c * fB (‖fderiv ℝ u x‖ / a0) ≤ 2 * vB * c * lam ^ 3 / a0 ^ 3 * L := by
    rw [integral_congr_ae hae, radial_integral φ hR0 hRR.le]
    have hb : ∫ r in R0..R, r ^ 2 * φ r ≤ ∫ r in R0..R, (2 / 3 * c * lam ^ 3 / a0 ^ 3) * r⁻¹ := by
      refine intervalIntegral.integral_mono_on hRR.le (hφc.intervalIntegrable_of_Icc hRR.le)
        (ContinuousOn.intervalIntegrable_of_Icc hRR.le (continuousOn_const.mul
          (continuousOn_inv₀.mono fun r hr => (hR0.trans_le hr.1).ne'))) fun r hr => ?_
      have hr0 : 0 < r := hR0.trans_le hr.1
      have h := fB_bounds.2.1 (lam / (a0 * r)) (by positivity)
      have e : (2 / 3 * c * lam ^ 3 / a0 ^ 3) * r⁻¹ = r ^ 2 * (c * (2 / 3 * (lam / (a0 * r)) ^ 3)) := by
        field_simp
      rw [e]
      exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h hc.le) (sq_nonneg _)
    rw [intervalIntegral.integral_const_mul, integral_inv_of_pos hR0 (hR0.trans hRR), hLR] at hb
    have : 3 * vB * (2 / 3 * c * lam ^ 3 / a0 ^ 3 * L) = 2 * vB * c * lam ^ 3 / a0 ^ 3 * L := by ring
    nlinarith
  have hE2 : ∫ x : E3, ρ x * u x = -lam * L * M := by
    have e : (fun x : E3 => ρ x * u x) = fun x => ρ x * (-lam * L) := by
      funext x
      by_cases hx : ‖x‖ ≤ R0
      · simp only [u, psi, if_pos hx, hLR]
      · rw [hsupp x (not_le.1 hx), zero_mul, zero_mul]
    rw [e, integral_mul_const, hmass]; ring
  refine ⟨lam, R, hlam, hRR, fun y hy => ?_, hint, ?_⟩
  · simp only [psi, if_neg (not_le.2 (hRR.trans hy)), if_neg (not_le.2 hy), mul_zero]
  · unfold Efun
    rw [hE2]
    have h3 : 2 * vB * c * lam ^ 3 / a0 ^ 3 = lam * M / 2 := by
      rw [pow_succ, hlam2]; field_simp; ring
    rw [h3] at hE1
    have hL' : lam * M * L = 2 * max C 0 + lam * M := by
      simp only [L]; field_simp
    have hmx := le_max_left C 0
    nlinarith [mul_pos hlam hM]

end SOB1.R3
