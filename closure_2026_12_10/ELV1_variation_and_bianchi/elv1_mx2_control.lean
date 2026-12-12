import ELV1.Hext7

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

theorem galaxy_exterior_control {a0 k R0 ρ : ℝ} (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) (hρ : 0 < ρ)
    {ψ : (Fin 3 → ℝ) → ℝ} (hψ : IsTestU (ext3 ρ) ψ) :
    ∫ x, gE a0 k R0 ρ / (4 * Real.sqrt (sq3 x) ^ 3 * Real.log (Real.sqrt (sq3 x) / ρ) ^ 2) * ψ x ^ 2 ≤
      ∫ x, ∑ i, ∑ j, galG a0 k R0 i j x * pdi ψ i x * pdi ψ j x := by
  set g := gE a0 k R0 ρ
  have hg : 0 < g := gE_pos ha hk hR0
  have H := hardy_field_medium (subset_refl _) (isOpen_ext3 ρ) hψ (F := FE g ρ) (contDiffOn_FE hρ)
    (w := wE g) (Q := QE g ρ) (continuousOn_wE hρ) (continuousOn_QE hρ)
    (fun x _ => div_nonneg hg.le (Real.sqrt_nonneg _))
    (fun x _ => div_nonneg hg.le (mul_nonneg (sq_nonneg _) (mul_nonneg (sq3_nonneg x) (Real.sqrt_nonneg _))))
    (fun x hx => (FE_sq hρ hx).le) (G := galG a0 k R0) (continuous_galG ha hR0)
    (fun x hx v => (mul_le_mul_of_nonneg_right (wGal_ext ha hk hR0 hρ hx)
      (Finset.sum_nonneg fun _ _ => sq_nonneg _)).trans (galG_lower ha hk.le hR0 x v))
  refine le_of_eq_of_le (integral_congr_ae (Eventually.of_forall fun x => ?_)) H
  by_cases hx : x ∈ ext3 ρ
  · have hs : ρ ^ 2 < sq3 x := hx
    have hs0 : 0 < sq3 x := (by positivity : (0 : ℝ) < ρ ^ 2).trans hs
    have hr0 : 0 < Real.sqrt (sq3 x) := Real.sqrt_pos.2 hs0
    have hr2 : Real.sqrt (sq3 x) ^ 2 = sq3 x := Real.sq_sqrt hs0.le
    have hl : 0 < Real.log (sq3 x / ρ ^ 2) := log_pos_ext hρ hs
    have hL : Real.log (sq3 x / ρ ^ 2) = 2 * Real.log (Real.sqrt (sq3 x) / ρ) := by
      have := Real.log_pow (Real.sqrt (sq3 x) / ρ) 2
      rw [div_pow, hr2] at this
      rw [this]; norm_num
    simp only
    rw [divV_FE hρ hx, QE]
    have hL' : Real.log (Real.sqrt (sq3 x) / ρ) = Real.log (sq3 x / ρ ^ 2) / 2 := by rw [hL]; ring
    rw [hL']
    generalize Real.log (sq3 x / ρ ^ 2) = ℓ at hl ⊢
    generalize Real.sqrt (sq3 x) = r at hr0 hr2 ⊢
    rw [← hr2]
    field_simp
    ring
  · have h0 : ψ x = 0 := image_eq_zero_of_notMem_tsupport fun h => hx (hψ.2.2 h)
    simp [h0]

end ELV1.D3
