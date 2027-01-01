import LCC25_Example

/-! LCC25, wrong on purpose: what becomes false when one thing is changed. Each is a proof of the
negation, with an example written out, not a failed compile. Part (b) is in
`LCC25_SlowFallOff.lean`. -/
namespace LCC25
open Finset MeasureTheory Set
open scoped ContDiff

/-! ### (c) The wrong sign in the stress -/

/-- `T` with the sign of its second part turned round -/
noncomputable def stressWrong (Ψ : V → ℝ) (v : V) (i j : Fin 3) : ℝ :=
  D i Ψ v * v j + if i = j then (∑ k, D k Ψ v * v k) - Ψ v else 0

/-- **(c)** With the wrong sign the divergence is not charge times push: T1 is false for it. At the place
`(1,1,1)`, with flux `P(x) = x` and energy `|v|²/2`, it is 5 where charge times push is 3. -/
theorem wrong_sign_is_false : ¬ ∀ (Ψ : V → ℝ) (P : V → V) (x : V), DifferentiableAt ℝ Ψ (P x) →
    DifferentiableAt ℝ P x → DifferentiableAt ℝ (push Ψ P) x →
    (∀ i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x) →
    ∀ i, ∑ j, D j (fun z => stressWrong Ψ (P z) i j) x = (∑ j, D j (fun z => P z j) x) * push Ψ P x i := by
  intro h
  have hp (i j : Fin 3) (x : V) : D j (fun z : V => z i) x = if i = j then 1 else 0 := by
    unfold D
    rw [show (fun z : V => z i) = (ContinuousLinearMap.proj i : V →L[ℝ] ℝ) from rfl,
      ContinuousLinearMap.fderiv]
    simp [Pi.single_apply]
  have hid : push E2 (fun z => z) = fun z => z := push_E2 _
  have h1 := h E2 (fun z => z) (fun _ => 1) ((contDiff_E2.differentiable (by norm_num)) _)
    differentiableAt_id (by rw [hid]; exact differentiableAt_id)
    (fun i j => by rw [hid]; simp only [hp, eq_comm]) 0
  have h2 (j : Fin 3) : (fun z : V => stressWrong E2 z 0 j)
      = fun z => z 0 * z j + if (0 : Fin 3) = j then (∑ k, z k ^ 2) / 2 else 0 := by
    funext z
    simp only [stressWrong, D_E2, E2]
    split_ifs
    · congr 1; simp only [Fin.sum_univ_three]; ring
    · rfl
  have h3 (j : Fin 3) : D j (fun z : V => stressWrong E2 z 0 j) (fun _ => 1)
      = (1 + if (0 : Fin 3) = j then 1 else 0) + if (0 : Fin 3) = j then 1 else 0 := by
    rw [h2]
    have e1 : HasFDerivAt (fun z : V => z 0 * z j)
        ((1 : ℝ) • (ContinuousLinearMap.proj j : V →L[ℝ] ℝ) + (1 : ℝ) • (ContinuousLinearMap.proj 0 : V →L[ℝ] ℝ))
        (fun _ => 1) := by
      exact ((ContinuousLinearMap.proj 0 : V →L[ℝ] ℝ).hasFDerivAt (x := fun _ => 1)).mul
        ((ContinuousLinearMap.proj j : V →L[ℝ] ℝ).hasFDerivAt (x := fun _ => 1))
    have e2 : HasFDerivAt (fun z : V => (∑ k, z k ^ 2) / 2)
        ((2 : ℝ)⁻¹ • ∑ k, (2 * (1 : ℝ)) • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) (fun _ => 1) := by
      have := (hasFDerivAt_sumsq (fun _ => 1)).const_mul (2 : ℝ)⁻¹
      refine this.congr_of_eventuallyEq (Filter.Eventually.of_forall fun z => ?_)
      simp only []; ring
    have e3 := sum_proj_single (fun _ => 2 * (1 : ℝ)) j
    unfold D
    split_ifs with hj
    · rw [(e1.fun_add e2).fderiv, add_apply, add_apply, smul_apply, smul_apply, smul_apply, e3]
      subst hj; simp
    · rw [(e1.fun_add (hasFDerivAt_const (0 : ℝ) _)).fderiv]
      have : j ≠ 0 := fun h => hj h.symm
      simp [this.symm]
  simp only [h3, hp, hid, Fin.sum_univ_three] at h1
  norm_num [Fin.ext_iff] at h1

/-! ### (a) A push with a curl -/

/-- a smooth flux of compact support falls off as fast as one likes -/
theorem far_of_compact {P : V → V} (hc : Continuous P) (hs : HasCompactSupport P) :
    ∃ K : ℝ, ∀ x, 1 ≤ ‖x‖ → ‖P x - 0‖ ≤ K / ‖x‖ ^ 2 := by
  have h1 : Continuous fun x : V => (‖x‖ ^ 2) • P x := (continuous_norm.pow 2).smul hc
  have h2 : HasCompactSupport fun x : V => (‖x‖ ^ 2) • P x :=
    hs.mono fun x hx h => hx (by simp only [h, smul_zero])
  obtain ⟨K, hK⟩ := h1.bounded_above_of_compact_support h2
  refine ⟨K, fun x hx => ?_⟩
  have h := hK x
  rw [norm_smul, Real.norm_of_nonneg (by positivity)] at h
  rw [sub_zero, le_div_iff₀ (by positivity), mul_comm]
  exact h

/-- a smooth bump about the origin: 1 within distance 1, 0 beyond 2 -/
noncomputable def bump : ContDiffBump (0 : V) := ⟨1, 2, one_pos, one_lt_two⟩

/-- the second component of the curly flux, and the first, which is the slope of the second along axis 1 -/
noncomputable def cb (x : V) : ℝ := x 1 * bump x
noncomputable def ca (x : V) : ℝ := D 1 cb x

/-- the flux `(d_1 b, b, 0)` with `b = x_1 * bump`: smooth, of compact support, with a curl -/
noncomputable def curly (x : V) : V := ![ca x, cb x, 0]

theorem contDiff_cb : ContDiff ℝ ∞ cb := (contDiff_apply ℝ ℝ (1 : Fin 3)).mul bump.contDiff

theorem contDiff_ca : ContDiff ℝ ∞ ca :=
  (contDiff_cb.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const

theorem support_cb : HasCompactSupport cb := bump.hasCompactSupport.mul_left

theorem support_ca : HasCompactSupport ca := support_cb.fderiv_apply ℝ _

theorem contDiff_curly : ContDiff ℝ ∞ curly := by
  refine contDiff_pi.2 fun i => ?_
  fin_cases i
  · exact contDiff_ca
  · exact contDiff_cb
  · exact contDiff_const

theorem support_curly : HasCompactSupport curly := by
  refine (support_ca.union support_cb).of_isClosed_subset (isClosed_tsupport _) ?_
  refine closure_minimal (fun x hx => ?_) ((isClosed_tsupport _).union (isClosed_tsupport _))
  by_contra hn
  rw [Set.mem_union, not_or] at hn
  have h1 : ca x = 0 := image_eq_zero_of_notMem_tsupport hn.1
  have h2 : cb x = 0 := image_eq_zero_of_notMem_tsupport hn.2
  exact hx (by funext i; fin_cases i <;> simp [curly, h1, h2])

theorem ca_zero : ca 0 = 1 := by
  have h1 : HasFDerivAt cb ((0 : V) 1 • fderiv ℝ bump 0 + bump 0 • (ContinuousLinearMap.proj 1 : V →L[ℝ] ℝ)) 0 :=
    ((ContinuousLinearMap.proj 1 : V →L[ℝ] ℝ).hasFDerivAt (x := 0)).mul
      ((bump.contDiff (n := 1)).differentiable (by simp) 0).hasFDerivAt
  have h2 : bump (0 : V) = 1 := bump.one_of_mem_closedBall (by simp [bump])
  unfold ca D
  rw [h1.fderiv]
  simp [h2]

/-- the charge of the curly flux -/
noncomputable def curlyCharge (x : V) : ℝ := D 0 ca x + ca x

theorem curly_source (x : V) : ∑ j, D j (fun z => curly z j) x = curlyCharge x := by
  rw [Fin.sum_univ_three]
  have h2 : D 2 (fun z => curly z 2) x = 0 := by
    unfold D; rw [show (fun z => curly z 2) = fun _ => (0 : ℝ) from rfl]; simp
  rw [h2, add_zero]; rfl

theorem contDiff_curlyCharge : ContDiff ℝ ∞ curlyCharge :=
  ((contDiff_ca.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const).add contDiff_ca

theorem support_curlyCharge : HasCompactSupport curlyCharge := (support_ca.fderiv_apply ℝ _).add support_ca

/-- the whole push along axis 0 is above zero, although the host has no push at all -/
theorem curly_pushes_itself : 0 < ∫ x, curlyCharge x * ca x := by
  have c1 : Continuous ca := contDiff_ca.continuous
  have c2 : Continuous (D 0 ca) := ((contDiff_ca.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const).continuous
  have i1 : Integrable fun x => D 0 ca x * ca x := (c2.mul c1).integrable_of_hasCompactSupport support_ca.mul_left
  have i2 : Integrable fun x => ca x * ca x := (c1.mul c1).integrable_of_hasCompactSupport support_ca.mul_left
  have i3 : Integrable fun x => ca x * D 0 ca x := i1.congr (ae_of_all _ fun x => mul_comm _ _)
  have hd : Differentiable ℝ ca := contDiff_ca.differentiable (by simp)
  have h1 : ∫ x, ca x * D 0 ca x = -∫ x, D 0 ca x * ca x :=
    integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable i1 i3 i2 (fun x _ => hd x) (fun x _ => hd x)
  have h2 : ∫ x, ca x * D 0 ca x = ∫ x, D 0 ca x * ca x := integral_congr_ae (ae_of_all _ fun x => mul_comm _ _)
  have h3 : ∫ x, D 0 ca x * ca x = 0 := by linarith
  have h4 : 0 < ∫ x, ca x * ca x :=
    (c1.mul c1).integral_pos_of_hasCompactSupport_nonneg_nonzero (x := 0) support_ca.mul_left
      (fun x => mul_self_nonneg _) (by simp [ca_zero])
  have h5 : ∫ x, curlyCharge x * ca x = (∫ x, D 0 ca x * ca x) + ∫ x, ca x * ca x := by
    rw [← integral_add i1 i2]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only [curlyCharge]; ring)
  rw [h5, h3, zero_add]; exact h4

/-- **(a)** T3 with the line "the push is a pure slope" crossed out is false: all the other lines of
`Setting` can hold and a lone body pushes itself. -/
theorem with_a_curl_it_is_false : ¬ ∀ (Ψ : V → ℝ) (U : Set V) (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ),
    IsOpen U → ContDiffOn ℝ 1 Ψ U → (∀ x, P x ∈ U) → P0 ∈ U → Differentiable ℝ P →
    Differentiable ℝ (push Ψ P) → (∀ x, ∑ j, D j (fun z => P z j) x = ρ x) →
    (∀ x, 1 ≤ ‖x‖ → ‖P x - P0‖ ≤ K / ‖x‖ ^ 2) → Integrable ρ →
    ∀ i, ∫ x, ρ x * push Ψ P x i = D i Ψ P0 * ∫ x, ρ x := by
  intro h
  obtain ⟨K, hK⟩ := far_of_compact contDiff_curly.continuous support_curly
  have hd : Differentiable ℝ curly := contDiff_curly.differentiable (by simp)
  have h1 := h E2 univ curly curlyCharge 0 K isOpen_univ ((contDiff_E2.of_le (by norm_num)).contDiffOn)
    (fun _ => trivial) trivial hd (by rw [push_E2]; exact hd) curly_source hK
    (contDiff_curlyCharge.continuous.integrable_of_hasCompactSupport support_curlyCharge) 0
  rw [push_E2, D_E2, Pi.zero_apply, zero_mul] at h1
  exact curly_pushes_itself.ne' h1

end LCC25
#print axioms LCC25.wrong_sign_is_false
#print axioms LCC25.far_of_compact
#print axioms LCC25.curly_source
#print axioms LCC25.curly_pushes_itself
#print axioms LCC25.with_a_curl_it_is_false
