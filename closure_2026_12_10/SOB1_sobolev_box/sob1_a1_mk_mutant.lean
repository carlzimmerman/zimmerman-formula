import SOB1

open MeasureTheory Real Set

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

theorem sigma_complete_twin (σ : Fin (n + 1) → Bool) (f : B.L2Q)
    (h : ∀ k : Mode n, (∀ j, σ j = false → 1 ≤ k j) → ∫ x, B.rawMode σ k x * f x ∂B.μ = 0) : f = 0 := by
  set h1 : Pt n → ℝ := fun x => B.wgt σ x * f x
  have hint : Integrable h1 B.μ :=
    (B.integrable_L2 f).bdd_mul (B.wgt_continuous σ).aestronglyMeasurable
      (Filter.Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact B.wgt_abs_le σ x)
  have hloc : LocallyIntegrableOn h1 B.Q volume := IntegrableOn.locallyIntegrableOn (show IntegrableOn h1 B.Q volume from hint)
  have hzero := B.Q_open_aux.ae_eq_zero_of_integral_contDiff_smul_eq_zero hloc ?_
  · rw [Lp.eq_zero_iff_ae_eq_zero]
    have h2 : ∀ᵐ x ∂B.μ, h1 x = 0 := (ae_restrict_iff' B.Q_meas).2 hzero
    have h3 : ∀ᵐ x ∂B.μ, x ∈ B.Q := ae_restrict_mem B.Q_meas
    filter_upwards [h2, h3] with x hx hxQ
    have := B.wgt_pos σ hxQ
    simp only [h1] at hx
    rcases mul_eq_zero.1 hx with h | h
    · exact absurd h this.ne'
    · simpa using h
  · intro g hg _ hsupp
    have hgc : Continuous g := hg.continuous
    set a : C(B.X, ℝ) := ⟨fun y => g y, hgc.comp continuous_subtype_val⟩
    have hE := B.ell_weight_zero σ f h a
    have hoff : ∀ x, x ∉ B.Q → g x • h1 x = 0 := by
      intro x hx
      have : g x = 0 := image_eq_zero_of_notMem_tsupport fun h' => hx (hsupp h')
      rw [this, zero_smul]
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero hoff]
    change ∫ x, g x • h1 x ∂B.μ = 0
    rw [← hE]
    show _ = ∫ x, (a * B.modeC σ (k0 σ)) (B.proj x) * f x ∂B.μ
    refine integral_congr_ae ?_
    filter_upwards [B.ae_proj] with x hx
    simp only [ContinuousMap.mul_apply, smul_eq_mul, h1, a, modeC, ContinuousMap.coe_mk, hx, wgt]
    ring

end Box

end SOB1
