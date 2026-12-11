import ELV1.Morawetz4

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

theorem hardy_eps_control {ψ : (Fin 3 → ℝ) → ℝ} (hψ : ContDiff ℝ 1 ψ) (hc : HasCompactSupport ψ) {ε : ℝ}
    (hε : 0 < ε) : ∫ x, ψ x ^ 2 / (sq3 x + ε) ≤ 4 * ∫ x, gsq ψ x := by
  set K := tsupport ψ
  have hK : IsCompact K := hc
  have hψc := hψ.continuous
  have hψd := hψ.differentiable one_ne_zero
  have hgp := continuous_pdi hψ
  have hpos : ∀ x, 0 < sq3 x + ε := fun x => by have := sq3_nonneg x; linarith
  have hVc : ∀ k, Continuous (Vf ε k) := fun k => (contDiff_Vf hε k).continuous
  have hdivc : Continuous fun x => 3 / (sq3 x + ε) - 2 * sq3 x / (sq3 x + ε) ^ 2 := by
    have h1 : Continuous fun x => sq3 x + ε := continuous_sq3.add continuous_const
    exact (continuous_const.div h1 fun x => (hpos x).ne').sub
      ((continuous_const.mul continuous_sq3).div (h1.pow 2) fun x => (pow_pos (hpos x) 2).ne')
  have z0 : ∀ x, x ∉ K → ψ x = 0 := fun x hx => image_eq_zero_of_notMem_tsupport hx
  have z1 : ∀ x, x ∉ K → ∀ i, pdi ψ i x = 0 := fun x hx i => pdi_zero_off hx i
  -- the five integrands
  set g1 : (Fin 3 → ℝ) → ℝ := fun x => gsq ψ x
  set g2 : (Fin 3 → ℝ) → ℝ := fun x => ψ x * ∑ i, Vf ε i x * pdi ψ i x
  set g3 : (Fin 3 → ℝ) → ℝ := fun x => ψ x ^ 2 * (sq3 x / (sq3 x + ε) ^ 2) / 4
  set g4 : (Fin 3 → ℝ) → ℝ := fun x => ψ x ^ 2 * (3 / (sq3 x + ε) - 2 * sq3 x / (sq3 x + ε) ^ 2)
  set g5 : (Fin 3 → ℝ) → ℝ := fun x => ψ x ^ 2 / (sq3 x + ε)
  have i1 : Integrable g1 := integrable_of_zero_off hK
    (by unfold g1 gsq; exact (continuous_finsetSum _ fun i _ => (hgp i).pow 2).continuousOn)
    (fun x hx => by simp [g1, gsq, z1 x hx])
  have i2 : Integrable g2 := integrable_of_zero_off hK
    (hψc.mul (continuous_finsetSum _ fun i _ => (hVc i).mul (hgp i))).continuousOn
    (fun x hx => by simp [g2, z0 x hx])
  have i3 : Integrable g3 := integrable_of_zero_off hK
    (((hψc.pow 2).mul (continuous_sq3.div ((continuous_sq3.add continuous_const).pow 2)
      fun x => (pow_pos (hpos x) 2).ne')).div_const 4).continuousOn
    (fun x hx => by simp [g3, z0 x hx])
  have i4 : Integrable g4 := integrable_of_zero_off hK ((hψc.pow 2).mul hdivc).continuousOn
    (fun x hx => by simp [g4, z0 x hx])
  have i5 : Integrable g5 := integrable_of_zero_off hK
    ((hψc.pow 2).div (continuous_sq3.add continuous_const) fun x => (hpos x).ne').continuousOn
    (fun x hx => by simp [g5, z0 x hx])
  -- (a) the pointwise square
  have pa : ∀ x, 0 ≤ g1 x + g2 x + g3 x := by
    intro x
    have hsq : 0 ≤ ∑ i, (pdi ψ i x + ψ x * Vf ε i x / 2) ^ 2 :=
      Finset.sum_nonneg fun i _ => sq_nonneg _
    have hV2 : ∑ i, Vf ε i x ^ 2 = sq3 x / (sq3 x + ε) ^ 2 := by
      unfold Vf sq3; simp only [Fin.sum_univ_three]; field_simp
    have e : ∑ i, (pdi ψ i x + ψ x * Vf ε i x / 2) ^ 2 = g1 x + g2 x + g3 x := by
      simp only [g1, g2, g3, gsq, ← hV2]
      simp only [Fin.sum_univ_succ, Fin.sum_univ_zero]; ring
    linarith
  -- (b) the divergence step
  have pb : ∫ x, g2 x = -(1 / 2) * ∫ x, g4 x := by
    have hT : IsTestU (univ : Set (Fin 3 → ℝ)) (fun x => ψ x * ψ x) :=
      ⟨hψ.mul hψ, hc.mul_left, subset_univ _⟩
    have h := ibpU (subset_refl _) isOpen_univ hT (fun k => (contDiff_Vf hε k).contDiffOn)
    simp only [Measure.restrict_univ] at h
    have e1 : (fun x => ∑ i, Vf ε i x * pdi (fun x => ψ x * ψ x) i x) = fun x => 2 * g2 x := by
      funext x
      simp only [g2, pdi_mul (hψd x) (hψd x), Finset.mul_sum]
      congr 1; funext i; ring
    have e2 : (fun x => (ψ x * ψ x) * divV (Vf ε) x) = g4 := by
      funext x; simp only [g4, divV_Vf hε]; ring
    rw [e1, e2, integral_const_mul] at h
    linarith
  -- (c) the coefficient inequality
  have pc : ∀ x, g5 x / 4 ≤ g4 x / 2 - g3 x := by
    intro x
    have hp := hpos x
    have hs := sq3_nonneg x
    simp only [g3, g4, g5]
    rw [← sub_nonneg]
    have : ψ x ^ 2 * (3 / (sq3 x + ε) - 2 * sq3 x / (sq3 x + ε) ^ 2) / 2 -
        ψ x ^ 2 * (sq3 x / (sq3 x + ε) ^ 2) / 4 - ψ x ^ 2 / (sq3 x + ε) / 4 =
        ψ x ^ 2 * (5 * ε) / (4 * (sq3 x + ε) ^ 2) := by
      field_simp; ring
    rw [this]; positivity
  have s1 : ∫ x, g5 x / 4 ≤ ∫ x, (g4 x / 2 - g3 x) :=
    integral_mono (i5.div_const 4) ((i4.div_const 2).sub i3) pc
  have s2 : ∫ x, (-(g2 x) - g3 x) ≤ ∫ x, g1 x :=
    integral_mono ((show Integrable (fun x => -(g2 x)) from i2.neg).sub i3) i1 (fun x => by have := pa x; linarith)
  rw [integral_div] at s1
  rw [integral_sub (i4.div_const 2) i3, integral_div] at s1
  have e3 := integral_sub (show Integrable (fun x => -(g2 x)) volume from i2.neg) i3
  have e4 : ∫ x, -(g2 x) = -∫ x, g2 x := integral_neg _
  show ∫ x, g5 x ≤ _ * ∫ x, g1 x
  linarith [s1, s2, e3, e4, pb]

end ELV1.D3
