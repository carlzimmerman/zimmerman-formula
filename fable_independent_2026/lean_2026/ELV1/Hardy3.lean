import ELV1.Wave4

/-!
# ELV1.Hardy3 — the 3-D Hardy inequality (addendum A3, statement H)

Lane ELV1, addendum A3 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A3.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

For psi C^1 with compact support on R^3 = Fin 3 -> R:

  (1/4) integral of psi^2/|x|^2 <= integral of |grad psi|^2.

* `hardy_eps`: for every eps > 0, integral of psi^2/(|x|^2 + eps) <= 4 integral of |grad psi|^2. Proof: the
  pointwise square |grad psi + psi V/2|^2 >= 0 with the regularised field V = x/(|x|^2 + eps), the divergence step
  integral of V . grad(psi^2) = - integral of psi^2 div V (ELV1 A2 `ibpU` on U = R^3), and
  div V/2 - |V|^2/4 >= 1/(4(|x|^2 + eps)).
* `hardy3`: the limit eps -> 0 by Fatou in lintegral: integral^- of psi^2/|x|^2 <= 4 integral of |grad psi|^2.
* `hardy3_medium`: for a continuous medium with G >= c0 I (c0 > 0),
  integral^- of psi^2/|x|^2 <= (4/c0) integral of G grad psi . grad psi.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

/-- |x|^2 on R^3 -/
noncomputable def sq3 (x : Fin 3 → ℝ) : ℝ := ∑ k, x k ^ 2

/-- the regularised Hardy field V_k = x_k/(|x|^2 + eps) -/
noncomputable def Vf (ε : ℝ) (k : Fin 3) (x : Fin 3 → ℝ) : ℝ := x k / (sq3 x + ε)

theorem sq3_nonneg (x : Fin 3 → ℝ) : 0 ≤ sq3 x := Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem continuous_sq3 : Continuous sq3 := by unfold sq3; fun_prop

theorem contDiff_sq3 : ContDiff ℝ 1 sq3 := by
  unfold sq3
  exact ContDiff.sum fun k _ => (contDiff_apply ℝ ℝ k).pow 2

theorem pdi_sq3 (x : Fin 3 → ℝ) (i : Fin 3) : pdi sq3 i x = 2 * x i := by
  have h : sq3 = fun y : Fin 3 → ℝ => ∑ k, y k ^ 2 := rfl
  rw [h, pdi_sum _ (fun k _ => by fun_prop)]
  simp only [pdi_pow2 (differentiableAt_apply _ _), pdi_coord]
  rw [Finset.sum_eq_single i]
  · simp
  · intro k _ hk; simp [hk]
  · simp

theorem pdi_inv {n : ℕ} {g : (Fin (n + 1) → ℝ) → ℝ} {x : Fin (n + 1) → ℝ} (hg : DifferentiableAt ℝ g x)
    (h0 : g x ≠ 0) (i : Fin (n + 1)) : pdi (fun y => (g y)⁻¹) i x = -(pdi g i x) / g x ^ 2 := by
  have h := (hasDerivAt_inv h0).comp_hasFDerivAt x hg.hasFDerivAt
  unfold pdi
  rw [show (fun y => (g y)⁻¹) = (fun t : ℝ => t⁻¹) ∘ g from rfl, h.fderiv]
  simp only [smul_apply, smul_eq_mul]
  field_simp

theorem pdi_Vf {ε : ℝ} (hε : 0 < ε) (x : Fin 3 → ℝ) (k : Fin 3) :
    pdi (Vf ε k) k x = 1 / (sq3 x + ε) - 2 * x k ^ 2 / (sq3 x + ε) ^ 2 := by
  have hpos : 0 < sq3 x + ε := by have := sq3_nonneg x; linarith
  have hd : DifferentiableAt ℝ (fun y => sq3 y + ε) x :=
    ((contDiff_sq3.differentiable one_ne_zero) x).add_const ε
  have e : Vf ε k = fun y => y k * (sq3 y + ε)⁻¹ := funext fun y => div_eq_mul_inv _ _
  rw [e, pdi_mul (differentiableAt_apply k x)
    (show DifferentiableAt ℝ (fun y => (sq3 y + ε)⁻¹) x from hd.inv hpos.ne'), pdi_coord,
    pdi_inv hd hpos.ne', pdi_add ((contDiff_sq3.differentiable one_ne_zero) x)
      (differentiableAt_const ε), pdi_const, pdi_sq3]
  simp only [Pi.single_eq_same]
  field_simp
  ring

theorem divV_Vf {ε : ℝ} (hε : 0 < ε) (x : Fin 3 → ℝ) :
    divV (Vf ε) x = 3 / (sq3 x + ε) - 2 * sq3 x / (sq3 x + ε) ^ 2 := by
  have e : divV (Vf ε) x = ∑ k, pdi (Vf ε k) k x := rfl
  rw [e]
  simp only [pdi_Vf hε, Fin.sum_univ_three]
  unfold sq3
  simp only [Fin.sum_univ_three]
  ring

theorem contDiff_Vf {ε : ℝ} (hε : 0 < ε) (k : Fin 3) : ContDiff ℝ 1 (Vf ε k) := by
  unfold Vf
  exact (contDiff_apply ℝ ℝ k).div (contDiff_sq3.add contDiff_const)
    (fun x => by have := sq3_nonneg x; linarith)

/-- the regularised Hardy inequality: integral of psi^2/(|x|^2 + eps) <= 4 integral of |grad psi|^2 -/
theorem hardy_eps {ψ : (Fin 3 → ℝ) → ℝ} (hψ : ContDiff ℝ 1 ψ) (hc : HasCompactSupport ψ) {ε : ℝ}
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

/-- H: THE 3-D HARDY INEQUALITY. For psi C^1 with compact support on R^3:
    integral^- of psi^2/|x|^2 <= 4 integral of |grad psi|^2 -/
theorem hardy3 {ψ : (Fin 3 → ℝ) → ℝ} (hψ : ContDiff ℝ 1 ψ) (hc : HasCompactSupport ψ) :
    ∫⁻ x, ENNReal.ofReal (ψ x ^ 2 / sq3 x) ≤ ENNReal.ofReal (4 * ∫ x, gsq ψ x) := by
  set ε : ℕ → ℝ := fun k => 1 / ((k : ℝ) + 1)
  have hε : ∀ k, 0 < ε k := fun k => by positivity
  have hψc := hψ.continuous
  set f : ℕ → (Fin 3 → ℝ) → ENNReal := fun k x => ENNReal.ofReal (ψ x ^ 2 / (sq3 x + ε k))
  have hpos : ∀ k x, 0 < sq3 x + ε k := fun k x => by have := sq3_nonneg x; have := hε k; linarith
  have hfc : ∀ k, Continuous fun x => ψ x ^ 2 / (sq3 x + ε k) := fun k =>
    (hψc.pow 2).div (continuous_sq3.add continuous_const) fun x => (hpos k x).ne'
  have hmeas : ∀ k, Measurable (f k) := fun k => ENNReal.measurable_ofReal.comp (hfc k).measurable
  have hbound : ∀ k, ∫⁻ x, f k x ≤ ENNReal.ofReal (4 * ∫ x, gsq ψ x) := by
    intro k
    have hint : Integrable fun x => ψ x ^ 2 / (sq3 x + ε k) :=
      integrable_of_zero_off (hc : IsCompact (tsupport ψ)) (hfc k).continuousOn
        (fun x hx => by simp [image_eq_zero_of_notMem_tsupport hx])
    rw [← ofReal_integral_eq_lintegral_ofReal hint
      (Eventually.of_forall fun x => div_nonneg (sq_nonneg _) (hpos k x).le)]
    exact ENNReal.ofReal_le_ofReal (hardy_eps hψ hc (hε k))
  have hpt : ∀ x, ENNReal.ofReal (ψ x ^ 2 / sq3 x) ≤ liminf (fun k => f k x) atTop := by
    intro x
    rcases (sq3_nonneg x).lt_or_eq with hs | hs
    · have ht : Tendsto (fun k => f k x) atTop (𝓝 (ENNReal.ofReal (ψ x ^ 2 / sq3 x))) := by
        have he : Tendsto ε atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
        have h2 : Tendsto (fun k => ψ x ^ 2 / (sq3 x + ε k)) atTop (𝓝 (ψ x ^ 2 / (sq3 x + 0))) :=
          tendsto_const_nhds.div (tendsto_const_nhds.add he) (by rw [add_zero]; exact hs.ne')
        rw [add_zero] at h2
        exact (ENNReal.continuous_ofReal.tendsto _).comp h2
      rw [ht.liminf_eq]
    · rw [← hs, div_zero, ENNReal.ofReal_zero]; exact bot_le
  calc ∫⁻ x, ENNReal.ofReal (ψ x ^ 2 / sq3 x) ≤ ∫⁻ x, liminf (fun k => f k x) atTop :=
        lintegral_mono hpt
    _ ≤ liminf (fun k => ∫⁻ x, f k x) atTop := lintegral_liminf_le hmeas
    _ ≤ ENNReal.ofReal (4 * ∫ x, gsq ψ x) :=
        liminf_le_of_frequently_le' (Frequently.of_forall hbound)

/-- H2: HARDY CONTROL IN A UNIFORMLY ELLIPTIC MEDIUM. For a continuous medium G with
    c0 |v|^2 <= sum_ij G_ij(x) v_i v_j (c0 > 0): integral^- of psi^2/|x|^2 <= (4/c0) integral of G grad psi . grad psi -/
theorem hardy3_medium {ψ : (Fin 3 → ℝ) → ℝ} (hψ : ContDiff ℝ 1 ψ) (hc : HasCompactSupport ψ)
    {G : Fin 3 → Fin 3 → (Fin 3 → ℝ) → ℝ} (hGc : ∀ i j, Continuous (G i j)) {c0 : ℝ} (hc0 : 0 < c0)
    (hG : ∀ x (v : Fin 3 → ℝ), c0 * ∑ i, v i ^ 2 ≤ ∑ i, ∑ j, G i j x * v i * v j) :
    ∫⁻ x, ENNReal.ofReal (ψ x ^ 2 / sq3 x) ≤
      ENNReal.ofReal (4 / c0 * ∫ x, ∑ i, ∑ j, G i j x * pdi ψ i x * pdi ψ j x) := by
  refine (hardy3 hψ hc).trans (ENNReal.ofReal_le_ofReal ?_)
  have hgp := continuous_pdi hψ
  have hK : IsCompact (tsupport ψ) := hc
  have i1 : Integrable fun x => c0 * gsq ψ x := (integrable_of_zero_off hK
    (by unfold gsq; exact (continuous_finsetSum _ fun i _ => (hgp i).pow 2).continuousOn)
    (fun x hx => by simp [gsq, pdi_zero_off hx])).const_mul c0
  have i2 : Integrable fun x => ∑ i, ∑ j, G i j x * pdi ψ i x * pdi ψ j x := integrable_of_zero_off hK
    (continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ =>
      ((hGc i j).mul (hgp i)).mul (hgp j)).continuousOn
    (fun x hx => by simp [pdi_zero_off hx])
  have hm := integral_mono i1 i2 (fun x => hG x (fun i => pdi ψ i x))
  rw [integral_const_mul] at hm
  rw [div_mul_eq_mul_div, le_div_iff₀ hc0]
  nlinarith [hm]

end ELV1.D3
