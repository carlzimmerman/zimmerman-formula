import ELV1.Grow7

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

variable {K : (Fin 4 → ℝ) → ℝ} {G : Fin 3 → Fin 3 → (Fin 4 → ℝ) → ℝ} {ψ : (Fin 4 → ℝ) → ℝ}

theorem growth_bound_control {k0 ε T : ℝ} (hk0 : 0 < k0) (hε : 0 < ε) (_hT : 0 ≤ T) (hψ : ContDiff ℝ 2 ψ)
    (hKc : Continuous K) (hGc : ∀ i j, Continuous (G i j)) (hK : ∀ z, k0 ≤ K z)
    (hG : ∀ z (v : Fin 3 → ℝ), 0 ≤ ∑ i, ∑ j, G i j z * v i * v j)
    {Ks : Set (Fin 3 → ℝ)} (hKs : IsCompact Ks) (hS : SuppKI (Ioo (-1) (T + 1)) Ks ψ)
    (hcons : ∀ t ∈ Ioo (-1) (T + 1), energy K G ψ t = energy K G ψ 0) :
    ∀ t ∈ Icc 0 T, l2s ψ t ≤ (l2s ψ 0 + 2 * energy K G ψ 0 / (k0 * ε ^ 2)) * Real.exp (ε * t) := by
  set E0 := energy K G ψ 0
  set c := 2 * E0 / (k0 * ε ^ 2) with hc
  have hE0 : 0 ≤ E0 := energy_nonneg (fun z => hk0.le.trans (hK z)) hG 0
  have hc0 : 0 ≤ c := by positivity
  set D : ℝ → ℝ := fun t => ∫ y, 2 * ψ (emb t y) * pdi ψ 0 (emb t y)
  set h : ℝ → ℝ := fun t => (l2s ψ t + c) * Real.exp (-(ε * t))
  set h' : ℝ → ℝ := fun t => D t * Real.exp (-(ε * t)) + (l2s ψ t + c) * (Real.exp (-(ε * t)) * -(ε * 1))
  have hhd : ∀ t ∈ Ioo (-1) (T + 1), HasDerivAt h (h' t) t := fun t ht =>
    ((l2s_hasDeriv hψ hKs hS ht).add_const c).mul (((hasDerivAt_id t).const_mul ε).neg.exp)
  have hneg : ∀ t ∈ Ioo (-1) (T + 1), h' t ≤ 0 := by
    intro t ht
    have hd := l2s_deriv_le hk0 hε hψ hKc hGc hK hG hKs hS ht
    rw [hcons t ht] at hd
    have e1 : 2 / (k0 * ε) * E0 = ε * c := by rw [hc]; field_simp
    rw [e1] at hd
    have e2 : h' t = Real.exp (-(ε * t)) * (D t - ε * l2s ψ t - ε * c) := by simp only [h']; ring
    rw [e2]
    exact mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le (by simp only [D]; linarith)
  intro t ht
  have hle : h t ≤ h 0 := by
    rcases eq_or_lt_of_le ht.1 with h0 | hpos
    · rw [← h0]
    · have hsub : Icc 0 t ⊆ Ioo (-1) (T + 1) := fun w hw =>
        ⟨by linarith [hw.1], by linarith [hw.2, ht.2]⟩
      have hcont : ContinuousOn h (Icc 0 t) := fun w hw =>
        (hhd w (hsub hw)).continuousAt.continuousWithinAt
      obtain ⟨w, hw, hw'⟩ := exists_hasDerivAt_eq_slope h h' hpos hcont
        (fun w hw => hhd w (hsub (Ioo_subset_Icc_self hw)))
      have := hneg w (hsub (Ioo_subset_Icc_self hw))
      rw [hw', div_nonpos_iff] at this
      rcases this with ⟨_, h2⟩ | ⟨h1, _⟩
      · linarith
      · linarith
  simp only [h, mul_zero, neg_zero, Real.exp_zero, mul_one] at hle
  have hx : Real.exp (-(ε * t)) * Real.exp (ε * t) = 1 := by
    rw [← Real.exp_add]; simp
  have := mul_le_mul_of_nonneg_right hle (Real.exp_pos (ε * t)).le
  rw [mul_assoc, hx, mul_one] at this
  linarith

end ELV1.D3
