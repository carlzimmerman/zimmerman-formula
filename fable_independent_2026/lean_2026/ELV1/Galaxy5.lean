import ELV1.Hardy3

/-!
# ELV1.Galaxy5 — weighted Hardy for the galaxy medium (addendum A4, item 2: H-f, H-B, H-core)

Lane ELV1, addendum A4 (closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A4.md). Carl's decision
(2026-12-11). Information only; kappa = 1/2, 5.41 and L* FITTED.

* `hardy_field` (H-f): for psi C^1 with compact support in open U, a field F that is C^1 on an open V containing U,
  and w, Q >= 0 continuous on V with |F|^2 <= Q w:
  int (div F - Q) psi^2 <= int w |grad psi|^2.
  `hardy_field_medium`: the same with sum G_ij d_i psi d_j psi on the right, for G >= w I.
* `formB_DJ_lower`, `formB_DJ_upper` (H-B): (|v|/(a0+|v|)) |xi|^2 <= <DJ(v) xi, xi> <= (2|v|/a0) |xi|^2 for form B's
  flux J (A2's `Jv`). `galG`: the galaxy medium, form B linearised about the monopole of SOB1 A7,
  grad Phi_0 = k x/(R0^2 + r^2). `galG_lower`, `galG_upper`: w_gal |xi|^2 <= G xi . xi <= W_gal |xi|^2, with
  g = k r/(R0^2 + r^2), w_gal = g/(a0 + g), W_gal = 2g/a0.
* `galaxy_core` (H-core): for psi supported in the ball r < rho,
  c_core int psi^2 <= int G grad psi . grad psi, with c_core = 9 c'/(4 rho) and
  c' = k/((R0^2 + rho^2)(a0 + k/(2 R0))). The degeneracy w_gal ~ r at the centre does not defeat it.
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

theorem tsupport_sq_subset (ψ : (Fin 3 → ℝ) → ℝ) : tsupport (fun x => ψ x ^ 2) ⊆ tsupport ψ :=
  closure_mono (Function.support_subset_iff'.2 fun x hx => by rw [Function.notMem_support.1 hx]; ring)

theorem isTestU_sq {U : Set (Fin 3 → ℝ)} {ψ : (Fin 3 → ℝ) → ℝ} (hψ : IsTestU U ψ) :
    IsTestU U (fun x => ψ x ^ 2) :=
  ⟨hψ.1.pow 2, HasCompactSupport.intro hψ.2.1 (fun x hx => by rw [image_eq_zero_of_notMem_tsupport hx]; ring),
    (tsupport_sq_subset ψ).trans hψ.2.2⟩

/-- the pointwise inequality behind every field Hardy: 2 psi F.v >= -(w |v|^2 + Q psi^2) when |F|^2 <= Q w -/
theorem field_pointwise {p w Q : ℝ} {F v : Fin 3 → ℝ} (hw : 0 ≤ w) (hQ : 0 ≤ Q)
    (hFQ : ∑ i, F i ^ 2 ≤ Q * w) :
    -(w * ∑ i, v i ^ 2 + Q * p ^ 2) ≤ 2 * p * ∑ i, F i * v i := by
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq univ F v
  have hV : 0 ≤ ∑ i, v i ^ 2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hX : (2 * p * ∑ i, F i * v i) ^ 2 ≤ (w * ∑ i, v i ^ 2 + Q * p ^ 2) ^ 2 := by
    have h1 : (2 * p * ∑ i, F i * v i) ^ 2 ≤ 4 * p ^ 2 * ((∑ i, F i ^ 2) * ∑ i, v i ^ 2) := by
      have := mul_le_mul_of_nonneg_left hcs (by positivity : (0 : ℝ) ≤ 4 * p ^ 2)
      nlinarith [this]
    have h2 : 4 * p ^ 2 * ((∑ i, F i ^ 2) * ∑ i, v i ^ 2) ≤ 4 * (Q * p ^ 2) * (w * ∑ i, v i ^ 2) := by
      have := mul_le_mul_of_nonneg_right hFQ hV
      have := mul_le_mul_of_nonneg_left this (by positivity : (0 : ℝ) ≤ 4 * p ^ 2)
      nlinarith [this]
    nlinarith [sq_nonneg (w * ∑ i, v i ^ 2 - Q * p ^ 2)]
  exact (abs_le_of_sq_le_sq' hX (by positivity)).1

/-- H-f: THE FIELD HARDY INEQUALITY on an open set -/
theorem hardy_field {U V : Set (Fin 3 → ℝ)} (hUV : U ⊆ V) (hV : IsOpen V) {ψ : (Fin 3 → ℝ) → ℝ}
    (hψ : IsTestU U ψ) {F : Fin 3 → (Fin 3 → ℝ) → ℝ} (hF : ∀ i, ContDiffOn ℝ 1 (F i) V)
    {w Q : (Fin 3 → ℝ) → ℝ} (hw : ContinuousOn w V) (hQ : ContinuousOn Q V)
    (hw0 : ∀ x ∈ V, 0 ≤ w x) (hQ0 : ∀ x ∈ V, 0 ≤ Q x)
    (hFQ : ∀ x ∈ V, ∑ i, F i x ^ 2 ≤ Q x * w x) :
    ∫ x, (divV F x - Q x) * ψ x ^ 2 ≤ ∫ x, w x * gsq ψ x := by
  set K := tsupport ψ with hKdef
  have hK : IsCompact K := hψ.2.1
  have hKV : K ⊆ V := hψ.2.2.trans hUV
  have hψc := hψ.1.continuous
  have hψd := hψ.1.differentiable one_ne_zero
  have hgp := continuous_pdi hψ.1
  have hz : ∀ x, x ∉ K → ψ x = 0 := fun x hx => testU_zero_off hx
  have hη := isTestU_sq hψ
  have hibp := ibpU hUV hV hη hF
  have hpη : ∀ i x, pdi (fun x => ψ x ^ 2) i x = 2 * ψ x * pdi ψ i x := fun i x => pdi_pow2 (hψd x) i
  have hL : (∫ x in U, ∑ i, F i x * pdi (fun x => ψ x ^ 2) i x) = ∫ x, 2 * ψ x * ∑ i, F i x * pdi ψ i x := by
    refine (setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => ?_)).trans ?_
    · have hxK : x ∉ K := fun h => hx (hψ.2.2 h)
      simp [hpη, hz x hxK]
    · congr 1; funext x; simp only [hpη, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  have hR : (∫ x in U, ψ x ^ 2 * divV F x) = ∫ x, ψ x ^ 2 * divV F x :=
    setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => by
      rw [hz x (fun h => hx (hψ.2.2 h))]; ring)
  have key : ∫ x, 2 * ψ x * ∑ i, F i x * pdi ψ i x = -∫ x, ψ x ^ 2 * divV F x :=
    hL.symm.trans (hibp.trans (congrArg Neg.neg hR))
  -- continuity on K
  have hFc : ∀ i, ContinuousOn (F i) K := fun i => (hF i).continuousOn.mono hKV
  have hdiv : ContinuousOn (divV F) K := by
    unfold divV
    exact continuousOn_finset_sum _ fun i _ =>
      (((hF i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const).mono hKV
  have i1 : Integrable fun x => 2 * ψ x * ∑ i, F i x * pdi ψ i x :=
    integrable_of_zero_off hK (((continuousOn_const.mul hψc.continuousOn).mul
      (continuousOn_finset_sum _ fun i _ => (hFc i).mul (hgp i).continuousOn)))
      (fun x hx => by rw [hz x hx]; ring)
  have i2 : Integrable fun x => ψ x ^ 2 * divV F x :=
    integrable_of_zero_off hK ((hψc.continuousOn.pow 2).mul hdiv) (fun x hx => by rw [hz x hx]; ring)
  have i3 : Integrable fun x => Q x * ψ x ^ 2 :=
    integrable_of_zero_off hK ((hQ.mono hKV).mul (hψc.continuousOn.pow 2)) (fun x hx => by rw [hz x hx]; ring)
  have i4 : Integrable fun x => w x * gsq ψ x :=
    integrable_of_zero_off hK ((hw.mono hKV).mul (continuousOn_finset_sum _ fun i _ => (hgp i).continuousOn.pow 2))
      (fun x hx => by simp [gsq, pdi_zero_off hx])
  -- pointwise
  have hpt : ∀ x, -(w x * gsq ψ x + Q x * ψ x ^ 2) ≤ 2 * ψ x * ∑ i, F i x * pdi ψ i x := by
    intro x
    by_cases hx : x ∈ K
    · exact field_pointwise (hw0 x (hKV hx)) (hQ0 x (hKV hx)) (hFQ x (hKV hx))
    · simp [hz x hx, gsq, pdi_zero_off hx]
  have hint : ∫ x, -(w x * gsq ψ x + Q x * ψ x ^ 2) ≤ ∫ x, 2 * ψ x * ∑ i, F i x * pdi ψ i x :=
    integral_mono (i4.add i3).neg i1 hpt
  rw [integral_neg, integral_add i4 i3, key] at hint
  have e : ∫ x, (divV F x - Q x) * ψ x ^ 2 = (∫ x, ψ x ^ 2 * divV F x) - ∫ x, Q x * ψ x ^ 2 := by
    rw [← integral_sub i2 i3]; congr 1; funext x; ring
  calc ∫ x, (divV F x - Q x) * ψ x ^ 2 = (∫ x, ψ x ^ 2 * divV F x) - ∫ x, Q x * ψ x ^ 2 := e
    _ ≤ ∫ x, w x * gsq ψ x := by linarith

/-- H-f in medium form: G >= w I -/
theorem hardy_field_medium {U V : Set (Fin 3 → ℝ)} (hUV : U ⊆ V) (hV : IsOpen V) {ψ : (Fin 3 → ℝ) → ℝ}
    (hψ : IsTestU U ψ) {F : Fin 3 → (Fin 3 → ℝ) → ℝ} (hF : ∀ i, ContDiffOn ℝ 1 (F i) V)
    {w Q : (Fin 3 → ℝ) → ℝ} (hw : ContinuousOn w V) (hQ : ContinuousOn Q V)
    (hw0 : ∀ x ∈ V, 0 ≤ w x) (hQ0 : ∀ x ∈ V, 0 ≤ Q x)
    (hFQ : ∀ x ∈ V, ∑ i, F i x ^ 2 ≤ Q x * w x)
    {G : Fin 3 → Fin 3 → (Fin 3 → ℝ) → ℝ} (hGc : ∀ i j, Continuous (G i j))
    (hGw : ∀ x ∈ V, ∀ v : Fin 3 → ℝ, w x * ∑ i, v i ^ 2 ≤ ∑ i, ∑ j, G i j x * v i * v j) :
    ∫ x, (divV F x - Q x) * ψ x ^ 2 ≤ ∫ x, ∑ i, ∑ j, G i j x * pdi ψ i x * pdi ψ j x := by
  refine (hardy_field hUV hV hψ hF hw hQ hw0 hQ0 hFQ).trans ?_
  have hK : IsCompact (tsupport ψ) := hψ.2.1
  have hKV : tsupport ψ ⊆ V := hψ.2.2.trans hUV
  have hgp := continuous_pdi hψ.1
  refine integral_mono_of_nonneg ?_ ?_ ?_
  · exact Eventually.of_forall fun x => by
      by_cases hx : x ∈ tsupport ψ
      · exact mul_nonneg (hw0 x (hKV hx)) (Finset.sum_nonneg fun _ _ => sq_nonneg _)
      · simp [gsq, pdi_zero_off hx]
  · exact integrable_of_zero_off hK (continuousOn_finset_sum _ fun i _ => continuousOn_finset_sum _ fun j _ =>
      (((hGc i j).mul (hgp i)).mul (hgp j)).continuousOn) (fun x hx => by simp [pdi_zero_off hx])
  · exact Eventually.of_forall fun x => by
      by_cases hx : x ∈ tsupport ψ
      · exact hGw x (hKV hx) (fun i => pdi ψ i x)
      · simp [gsq, pdi_zero_off hx]

/-! ## H-B: form B's linearised medium -/

/-- the derivative of the Euclidean norm away from 0 -/
theorem fderiv_norm_apply {v : Eu 2} (hv : v ≠ 0) (ξ : Eu 2) :
    ‖v‖ * fderiv ℝ (fun w : Eu 2 => ‖w‖) v ξ = inner ℝ v ξ := by
  have hN : HasFDerivAt (fun w : Eu 2 => ‖w‖) (fderiv ℝ (fun w : Eu 2 => ‖w‖) v) v :=
    ((contDiffAt_norm ℝ hv).differentiableAt one_ne_zero).hasFDerivAt
  have h1 := hN.mul hN
  have h2 := (hasStrictFDerivAt_norm_sq v).hasFDerivAt
  have h1' : HasFDerivAt (fun w : Eu 2 => ‖w‖ ^ 2) (‖v‖ • fderiv ℝ (fun w : Eu 2 => ‖w‖) v +
      ‖v‖ • fderiv ℝ (fun w : Eu 2 => ‖w‖) v) v := by
    have e : (fun w : Eu 2 => ‖w‖ ^ 2) = fun w => ‖w‖ * ‖w‖ := funext fun w => sq _
    rw [e]; exact h1
  have hu := congrArg (fun L => L ξ) (h1'.unique h2)
  simp only [add_apply, smul_apply, smul_eq_mul, nsmul_eq_mul, innerSL_apply_apply, Nat.cast_ofNat] at hu
  linarith

theorem formB_DJ_lower {a0 : ℝ} (ha : 0 < a0) (v ξ : Eu 2) :
    ‖v‖ / (a0 + ‖v‖) * ‖ξ‖ ^ 2 ≤ inner ℝ (fderiv ℝ (Jv a0) v ξ) ξ := by
  rcases eq_or_ne v 0 with rfl | hv
  · rw [(Jv_hasFDerivAt_zero ha).fderiv]; simp
  rw [(Jv_hasFDerivAt ha hv).fderiv]
  have hr : 0 < ‖v‖ := norm_pos_iff.2 hv
  have hD := fderiv_norm_apply hv ξ
  simp only [add_apply, smul_apply, ContinuousLinearMap.smulRight_apply, ContinuousLinearMap.id_apply,
    inner_add_left, real_inner_smul_left, real_inner_self_eq_norm_sq]
  have hD' : fderiv ℝ (fun w : Eu 2 => ‖w‖) v ξ = inner ℝ v ξ / ‖v‖ := by
    field_simp; linarith
  rw [hD', smul_eq_mul]
  have : 0 ≤ a0 / (a0 + ‖v‖) ^ 2 * (inner ℝ v ξ / ‖v‖) * inner ℝ v ξ := by
    have : a0 / (a0 + ‖v‖) ^ 2 * (inner ℝ v ξ / ‖v‖) * inner ℝ v ξ =
        a0 / (a0 + ‖v‖) ^ 2 / ‖v‖ * (inner ℝ v ξ) ^ 2 := by ring
    rw [this]; positivity
  linarith

theorem formB_DJ_upper {a0 : ℝ} (ha : 0 < a0) (v ξ : Eu 2) :
    inner ℝ (fderiv ℝ (Jv a0) v ξ) ξ ≤ 2 * ‖v‖ / a0 * ‖ξ‖ ^ 2 := by
  calc inner ℝ (fderiv ℝ (Jv a0) v ξ) ξ ≤ ‖fderiv ℝ (Jv a0) v ξ‖ * ‖ξ‖ := real_inner_le_norm _ _
    _ ≤ ‖fderiv ℝ (Jv a0) v‖ * ‖ξ‖ * ‖ξ‖ :=
        mul_le_mul_of_nonneg_right (ContinuousLinearMap.le_opNorm _ _) (norm_nonneg _)
    _ ≤ 2 * ‖v‖ / a0 * ‖ξ‖ * ‖ξ‖ :=
        mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right (fderiv_Jv_norm_le ha v) (norm_nonneg _))
          (norm_nonneg _)
    _ = 2 * ‖v‖ / a0 * ‖ξ‖ ^ 2 := by ring

/-- the monopole background field grad Phi_0 = k x/(R0^2 + r^2) (SOB1 A7) -/
noncomputable def vGal (k R0 : ℝ) (x : Fin 3 → ℝ) : Eu 2 :=
  WithLp.toLp 2 fun i => k * x i / (R0 ^ 2 + sq3 x)

/-- the galaxy medium: form B linearised about the monopole -/
noncomputable def galG (a0 k R0 : ℝ) (i j : Fin 3) (x : Fin 3 → ℝ) : ℝ :=
  inner ℝ (fderiv ℝ (Jv a0) (vGal k R0 x) (EuclideanSpace.single j 1)) (EuclideanSpace.single i 1)

/-- g = |grad Phi_0| = k r/(R0^2 + r^2) -/
noncomputable def gGal (k R0 : ℝ) (x : Fin 3 → ℝ) : ℝ := k * Real.sqrt (sq3 x) / (R0 ^ 2 + sq3 x)

noncomputable def wGal (a0 k R0 : ℝ) (x : Fin 3 → ℝ) : ℝ := gGal k R0 x / (a0 + gGal k R0 x)

noncomputable def WGal (a0 k R0 : ℝ) (x : Fin 3 → ℝ) : ℝ := 2 * gGal k R0 x / a0

theorem norm_toLp (ξ : Fin 3 → ℝ) : ‖(WithLp.toLp 2 ξ : Eu 2)‖ ^ 2 = sq3 ξ := by
  rw [EuclideanSpace.norm_eq, Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)]
  simp [sq3, sq_abs]

theorem norm_vGal {k R0 : ℝ} (hk : 0 ≤ k) (hR0 : 0 < R0) (x : Fin 3 → ℝ) : ‖vGal k R0 x‖ = gGal k R0 x := by
  have hd : 0 < R0 ^ 2 + sq3 x := by have := sq3_nonneg x; positivity
  have h2 : ‖vGal k R0 x‖ ^ 2 = gGal k R0 x ^ 2 := by
    rw [vGal, norm_toLp, gGal, div_pow, mul_pow, Real.sq_sqrt (sq3_nonneg x)]
    simp only [sq3, div_pow, mul_pow, ← Finset.sum_div, ← Finset.mul_sum]
  have hg : 0 ≤ gGal k R0 x := by unfold gGal; positivity
  nlinarith [norm_nonneg (vGal k R0 x), sq_nonneg (‖vGal k R0 x‖ - gGal k R0 x),
    sq_nonneg (‖vGal k R0 x‖ + gGal k R0 x)]

/-- the quadratic form of galG is the inner product <DJ xi, xi> -/
theorem galG_quad (a0 k R0 : ℝ) (x v : Fin 3 → ℝ) :
    ∑ i, ∑ j, galG a0 k R0 i j x * v i * v j =
      inner ℝ (fderiv ℝ (Jv a0) (vGal k R0 x) (WithLp.toLp 2 v)) (WithLp.toLp 2 v : Eu 2) := by
  set L := fderiv ℝ (Jv a0) (vGal k R0 x)
  have hv : (WithLp.toLp 2 v : Eu 2) = ∑ i, v i • EuclideanSpace.single i (1 : ℝ) := by
    ext m; simp [EuclideanSpace.single_apply, Pi.single_apply]
  rw [hv, map_sum]
  simp only [map_smul, inner_sum, sum_inner, real_inner_smul_left, real_inner_smul_right, galG]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring

theorem galG_lower {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (x v : Fin 3 → ℝ) :
    wGal a0 k R0 x * ∑ i, v i ^ 2 ≤ ∑ i, ∑ j, galG a0 k R0 i j x * v i * v j := by
  rw [galG_quad, wGal, ← norm_vGal hk hR0, ← show sq3 v = ∑ i, v i ^ 2 from rfl, ← norm_toLp]
  exact formB_DJ_lower ha _ _

theorem galG_upper {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (x v : Fin 3 → ℝ) :
    ∑ i, ∑ j, galG a0 k R0 i j x * v i * v j ≤ WGal a0 k R0 x * ∑ i, v i ^ 2 := by
  rw [galG_quad, WGal, ← norm_vGal hk hR0, ← show sq3 v = ∑ i, v i ^ 2 from rfl, ← norm_toLp]
  exact formB_DJ_upper ha _ _

theorem continuous_vGal {k R0 : ℝ} (hR0 : 0 < R0) : Continuous (vGal k R0) := by
  have hd : ∀ x, R0 ^ 2 + sq3 x ≠ 0 := fun x => by have := sq3_nonneg x; positivity
  unfold vGal
  refine (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => ?_)
  exact ((continuous_const.mul (continuous_apply i)).div (continuous_const.add continuous_sq3) hd)

theorem continuous_galG {a0 k R0 : ℝ} (ha : 0 < a0) (hR0 : 0 < R0) (i j : Fin 3) :
    Continuous (galG a0 k R0 i j) := by
  unfold galG
  have hc : Continuous (fderiv ℝ (Jv (n := 2) a0)) := (Jv_contDiff ha).continuous_fderiv one_ne_zero
  exact ((hc.comp (continuous_vGal hR0)).clm_apply continuous_const).inner continuous_const

theorem continuous_gGal {k R0 : ℝ} (hR0 : 0 < R0) : Continuous (gGal k R0) := by
  have hd : ∀ x, R0 ^ 2 + sq3 x ≠ 0 := fun x => by have := sq3_nonneg x; positivity
  unfold gGal
  exact (continuous_const.mul (Real.continuous_sqrt.comp continuous_sq3)).div
    (continuous_const.add continuous_sq3) hd

theorem gGal_nonneg {k R0 : ℝ} (hk : 0 ≤ k) (x : Fin 3 → ℝ) : 0 ≤ gGal k R0 x := by
  unfold gGal; have := sq3_nonneg x; positivity

theorem continuous_wGal {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) : Continuous (wGal a0 k R0) := by
  unfold wGal
  exact (continuous_gGal hR0).div (continuous_const.add (continuous_gGal hR0)) fun x => by
    have := gGal_nonneg (R0 := R0) hk x; positivity

/-! ## H-core -/

/-- the ball r < rho -/
def ball3 (ρ : ℝ) : Set (Fin 3 → ℝ) := {x | sq3 x < ρ ^ 2}

theorem isOpen_ball3 (ρ : ℝ) : IsOpen (ball3 ρ) := isOpen_lt continuous_sq3 continuous_const

/-- w_gal >= c' r on the ball r < rho -/
theorem wGal_core {a0 k R0 ρ : ℝ} (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) (hρ : 0 < ρ) {x : Fin 3 → ℝ}
    (hx : x ∈ ball3 ρ) :
    k / ((R0 ^ 2 + ρ ^ 2) * (a0 + k / (2 * R0))) * Real.sqrt (sq3 x) ≤ wGal a0 k R0 x := by
  have hs := sq3_nonneg x
  set r := Real.sqrt (sq3 x)
  have hr : 0 ≤ r := Real.sqrt_nonneg _
  have hr2 : r ^ 2 = sq3 x := Real.sq_sqrt hs
  have hxr : sq3 x < ρ ^ 2 := hx
  have hd : 0 < R0 ^ 2 + sq3 x := by positivity
  set g := gGal k R0 x
  have hg : g = k * r / (R0 ^ 2 + sq3 x) := rfl
  have hg0 : 0 ≤ g := gGal_nonneg hk.le x
  -- g <= k/(2 R0)
  have hgu : g ≤ k / (2 * R0) := by
    rw [hg, div_le_div_iff₀ hd (by positivity)]
    nlinarith [sq_nonneg (r - R0), mul_pos hk hR0]
  -- g >= k r/(R0^2 + rho^2)
  have hgl : k * r / (R0 ^ 2 + ρ ^ 2) ≤ g := by
    rw [hg]
    exact div_le_div_of_nonneg_left (by positivity) hd (by linarith)
  unfold wGal
  rw [show gGal k R0 x = g from rfl, le_div_iff₀ (by positivity)]
  have h1 : k / ((R0 ^ 2 + ρ ^ 2) * (a0 + k / (2 * R0))) * r * (a0 + g) ≤
      k / ((R0 ^ 2 + ρ ^ 2) * (a0 + k / (2 * R0))) * r * (a0 + k / (2 * R0)) :=
    mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  have h2 : k / ((R0 ^ 2 + ρ ^ 2) * (a0 + k / (2 * R0))) * r * (a0 + k / (2 * R0)) =
      k * r / (R0 ^ 2 + ρ ^ 2) := by
    field_simp
  linarith

/-- H-core: THE GALAXY CORE HARDY (Poincare-type) INEQUALITY on the ball r < rho -/
theorem galaxy_core {a0 k R0 ρ : ℝ} (ha : 0 < a0) (hk : 0 < k) (hR0 : 0 < R0) (hρ : 0 < ρ)
    {ψ : (Fin 3 → ℝ) → ℝ} (hψ : IsTestU (ball3 ρ) ψ) :
    9 * (k / ((R0 ^ 2 + ρ ^ 2) * (a0 + k / (2 * R0)))) / (4 * ρ) * ∫ x, ψ x ^ 2 ≤
      ∫ x, ∑ i, ∑ j, galG a0 k R0 i j x * pdi ψ i x * pdi ψ j x := by
  set c := k / ((R0 ^ 2 + ρ ^ 2) * (a0 + k / (2 * R0))) with hcdef
  have hc : 0 < c := by positivity
  set lam := 3 * c / (2 * ρ)
  set F : Fin 3 → (Fin 3 → ℝ) → ℝ := fun i x => lam * x i
  set Q : (Fin 3 → ℝ) → ℝ := fun x => lam ^ 2 * Real.sqrt (sq3 x) / c
  have hF : ∀ i, ContDiffOn ℝ 1 (F i) (ball3 ρ) := fun i => (contDiff_const.mul (contDiff_apply ℝ ℝ i)).contDiffOn
  have hdiv : ∀ x, divV F x = 3 * lam := by
    intro x
    unfold divV
    have : ∀ i, fderiv ℝ (F i) x (Pi.single i 1) = lam := by
      intro i
      show pdi (fun x : Fin 3 → ℝ => lam * x i) i x = lam
      rw [pdi_const_mul lam (differentiableAt_apply _ _), pdi_coord]
      simp
    simp only [this, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    norm_num
  have hQc : ContinuousOn Q (ball3 ρ) := by
    simp only [Q]; exact ((continuous_const.mul (Real.continuous_sqrt.comp continuous_sq3)).div_const _).continuousOn
  have hFQ : ∀ x ∈ ball3 ρ, ∑ i, F i x ^ 2 ≤ Q x * wGal a0 k R0 x := by
    intro x hx
    have hw := wGal_core ha hk hR0 hρ hx
    have hr : 0 ≤ Real.sqrt (sq3 x) := Real.sqrt_nonneg _
    have hr2 := Real.sq_sqrt (sq3_nonneg x)
    have : ∑ i, F i x ^ 2 = lam ^ 2 * sq3 x := by simp only [F, mul_pow, ← Finset.mul_sum]; rfl
    rw [this]
    have h1 : lam ^ 2 * Real.sqrt (sq3 x) / c * (c * Real.sqrt (sq3 x)) = lam ^ 2 * Real.sqrt (sq3 x) ^ 2 := by
      field_simp
    rw [hr2] at h1
    have h2 := mul_le_mul_of_nonneg_left hw (by positivity : 0 ≤ lam ^ 2 * Real.sqrt (sq3 x) / c)
    simp only [Q]; linarith
  have hmain := hardy_field_medium (U := ball3 ρ) le_rfl (isOpen_ball3 ρ) hψ hF
    (continuous_wGal ha hk.le hR0).continuousOn hQc (fun x _ => by
      unfold wGal; have := gGal_nonneg (R0 := R0) hk.le x; positivity)
    (fun x _ => show 0 ≤ lam ^ 2 * Real.sqrt (sq3 x) / c by positivity) hFQ (continuous_galG ha hR0)
    (fun x _ v => galG_lower ha hk.le hR0 x v)
  refine le_trans ?_ hmain
  -- 9c/(4 rho) psi^2 <= (3 lam - Q) psi^2 on the ball, 0 = 0 off the support
  have hK : IsCompact (tsupport ψ) := hψ.2.1
  have hψc := hψ.1.continuous
  rw [← integral_const_mul]
  refine integral_mono_of_nonneg ?_ ?_ ?_
  · exact Eventually.of_forall fun x => by positivity
  · have hcont : Continuous fun x => (divV F x - Q x) * ψ x ^ 2 := by
      simp only [hdiv]
      exact (continuous_const.sub (show Continuous fun x => lam ^ 2 * Real.sqrt (sq3 x) / c from
          (continuous_const.mul (Real.continuous_sqrt.comp continuous_sq3)).div_const _)).mul
        (hψc.pow 2)
    exact integrable_of_zero_off hK hcont.continuousOn (fun x hx => by rw [testU_zero_off hx]; ring)
  · refine Eventually.of_forall fun x => ?_
    by_cases hx : x ∈ tsupport ψ
    · have hxb : sq3 x < ρ ^ 2 := hψ.2.2 hx
      have hr : Real.sqrt (sq3 x) ≤ ρ := by
        rw [show ρ = Real.sqrt (ρ ^ 2) from (Real.sqrt_sq hρ.le).symm]
        exact Real.sqrt_le_sqrt hxb.le
      simp only [hdiv, Q]
      apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
      have : lam ^ 2 * Real.sqrt (sq3 x) / c ≤ lam ^ 2 * ρ / c :=
        div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hr (sq_nonneg _)) hc.le
      have e : 3 * lam - lam ^ 2 * ρ / c = 9 * c / (4 * ρ) := by simp only [lam]; field_simp; ring
      linarith
    · simp [testU_zero_off hx]

end ELV1.D3
