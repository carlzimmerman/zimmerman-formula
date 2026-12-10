import ELV2.Unique

open Set Filter Topology MeasureTheory Finset

namespace ELV2

variable {n : ℕ}

theorem weak_unique_twin {J : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)} {σ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} {φ₁ φ₂ : (Fin (n + 1) → ℝ) → ℝ} (hab : a ≤ b)
    (hJ : StrictMonoFlux J) (hJc : Continuous J) (h1 : ContDiff ℝ 1 φ₁) (h2 : ContDiff ℝ 1 φ₂)
    (hw1 : IsWeakSol J σ a b φ₁) (hw2 : IsWeakSol J σ a b φ₂)
    (hbd : ∀ x ∈ Icc a b, x ∉ openBox a b → φ₁ x = φ₂ x) :
    ∀ x ∈ Icc a b, φ₁ x = φ₂ x := by
  set ψ : (Fin (n + 1) → ℝ) → ℝ := fun x => φ₁ x - φ₂ x with hψdef
  have hψ : ContDiff ℝ 1 ψ := h1.sub h2
  have hT : IsDirTest a b ψ := ⟨hψ, fun x hx hx' => sub_eq_zero.2 (hbd x hx hx')⟩
  have hgψ : ∀ x, grad ψ x = grad φ₁ x - grad φ₂ x :=
    grad_sub (h1.differentiable one_ne_zero) (h2.differentiable one_ne_zero)
  have hg1 := continuous_grad h1
  have hg2 := continuous_grad h2
  have hgψc := continuous_grad hψ
  set w : (Fin (n + 1) → ℝ) → ℝ := fun x => dot (J (grad φ₁ x) - J (grad φ₂ x)) (grad ψ x) with hwdef
  have hwc : Continuous w := continuous_dot ((hJc.comp hg1).sub (hJc.comp hg2)) hgψc
  have hwpos : ∀ x, grad φ₁ x ≠ grad φ₂ x → 0 < w x := fun x he => by
    simp only [hwdef, hgψ]; exact hJ _ _ he
  have hw0 : ∀ x, 0 ≤ w x := by
    intro x
    by_cases he : grad φ₁ x = grad φ₂ x
    · simp only [hwdef, hgψ, he, sub_self]; simp [dot]
    · exact (hwpos x he).le
  have hint : ∫ x in Icc a b, w x = 0 := by
    have e1 := hw1 ψ hT
    have e2 := hw2 ψ hT
    have i1 : IntegrableOn (fun x => dot (J (grad φ₁ x)) (grad ψ x)) (Icc a b) :=
      (continuous_dot (hJc.comp hg1) hgψc).continuousOn.integrableOn_compact isCompact_Icc
    have i2 : IntegrableOn (fun x => dot (J (grad φ₂ x)) (grad ψ x)) (Icc a b) :=
      (continuous_dot (hJc.comp hg2) hgψc).continuousOn.integrableOn_compact isCompact_Icc
    have hfun : (fun x => w x) =
        fun x => dot (J (grad φ₁ x)) (grad ψ x) - dot (J (grad φ₂ x)) (grad ψ x) := by
      funext x; simp only [hwdef]; exact dot_sub_left _ _ _
    rw [hfun, integral_sub i1 i2, e1, e2, sub_self]
  have hae : w =ᵐ[volume.restrict (Icc a b)] 0 :=
    (setIntegral_eq_zero_iff_of_nonneg_ae (ae_of_all _ hw0)
      (hwc.continuousOn.integrableOn_compact isCompact_Icc)).1 hint
  have hae' : w =ᵐ[volume.restrict (openBox a b)] 0 :=
    ae_restrict_of_ae_restrict_of_subset (openBox_subset a b) hae
  have heq := Measure.eqOn_open_of_ae_eq hae' (isOpen_openBox a b) hwc.continuousOn continuousOn_const
  have hgrad0 : ∀ x ∈ openBox a b, ∀ v, fderiv ℝ ψ x v = 0 := by
    intro x hx
    have hgx : grad φ₁ x = grad φ₂ x := by
      by_contra he
      have h0 := heq hx
      have := hwpos x he
      simp only [Pi.zero_apply] at h0
      linarith
    apply clm_eq_zero
    intro i
    have := congrFun (hgψ x) i
    rw [hgx, sub_self] at this
    simpa [grad, pdi] using this
  intro x hx
  by_cases hxo : x ∈ openBox a b
  · have ha_bd : ψ a = 0 := hT.2 a ⟨le_refl a, hab⟩ (fun h => lt_irrefl _ (h 0 trivial).1)
    have hpo : ∀ t ∈ Ioo (0 : ℝ) 1, a + t • (x - a) ∈ openBox a b := by
      intro t ht i _
      have hxi := hxo i trivial
      simp only [Pi.add_apply, Pi.smul_apply, Pi.sub_apply, smul_eq_mul]
      have hd : 0 < x i - a i := by linarith [hxi.1]
      constructor
      · nlinarith [mul_pos ht.1 hd]
      · nlinarith [mul_lt_mul_of_pos_right ht.2 hd, hxi.2]
    have hpd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => a + t • (x - a)) (x - a) t := by
      intro t
      simpa using ((hasDerivAt_id t).smul_const (x - a)).const_add a
    have hgd : ∀ t ∈ Ioo (0 : ℝ) 1, HasDerivAt (fun t : ℝ => ψ (a + t • (x - a))) 0 t := by
      intro t ht
      have := (hψ.differentiable one_ne_zero (a + t • (x - a))).hasFDerivAt.comp_hasDerivAt t (hpd t)
      rwa [hgrad0 _ (hpo t ht)] at this
    have hgc : ContinuousOn (fun t : ℝ => ψ (a + t • (x - a))) (Icc 0 1) :=
      (hψ.continuous.comp (continuous_const.add (continuous_id.smul continuous_const))).continuousOn
    obtain ⟨c, _, hc⟩ := exists_hasDerivAt_eq_slope (fun t : ℝ => ψ (a + t • (x - a)))
      (fun _ => (0 : ℝ)) zero_lt_one hgc hgd
    simp only [one_smul, zero_smul, add_zero, add_sub_cancel, ha_bd, sub_zero, div_one] at hc
    exact sub_eq_zero.1 hc.symm
  · exact hbd x hx hxo

end ELV2
