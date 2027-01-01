import LCC25_Corners

/-! LCC25, part 11: the net push for energies with corners. The stress identity is not differentiated:
the whole picture is shifted by a little, `Ψ` lies above its planes, and the shift goes to nil from both
sides. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped NNReal

/-- the potential beside the host's -/
noncomputable def uu (y : V → ℝ) (h0 : V) (x : V) : ℝ := y x - ∑ k, h0 k * x k

/-- the partner energy `H·P - Ψ` beside the host's -/
noncomputable def en (Ψ y : V → ℝ) (P : V → V) (P0 h0 x : V) : ℝ :=
  (∑ k, (D k y x - h0 k) * (P x k - P0 k)) - (Ψ (P x) - Ψ P0 - ∑ k, h0 k * (P x k - P0 k))

/-- outside some ball a function of compact support and its slopes are nil -/
theorem nil_outside {f : V → ℝ} (hs : HasCompactSupport f) :
    ∃ R : ℝ, 0 ≤ R ∧ ∀ x, R < ‖x‖ → f x = 0 ∧ ∀ k, D k f x = 0 := by
  obtain ⟨R, hR⟩ := hs.isCompact.isBounded.subset_closedBall (0 : V)
  refine ⟨max R 0, le_max_right _ _, fun x hx => ?_⟩
  have h1 : x ∉ tsupport f := fun h => by
    have := hR h
    rw [mem_closedBall_zero_iff] at this
    exact absurd (this.trans (le_max_left R 0)) (not_le.2 hx)
  have h2 := notMem_tsupport_iff_eventuallyEq.1 h1
  exact ⟨h2.self_of_nhds, fun k => by unfold D; rw [h2.fderiv_eq]; simp⟩

theorem hasFDerivAt_linear (h0 x : V) :
    HasFDerivAt (fun z : V => ∑ k, h0 k * z k) (∑ k, h0 k • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) x := by
  have h : (fun z : V => ∑ k, h0 k * z k) = ⇑(∑ k, h0 k • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) := by
    funext z; simp
  rw [h]; exact ContinuousLinearMap.hasFDerivAt _

theorem lipschitz_linear (h0 : V) : ∃ C : ℝ≥0, LipschitzWith C fun x : V => ∑ k, h0 k * x k := by
  have h : (fun z : V => ∑ k, h0 k * z k) = ⇑(∑ k, h0 k • (ContinuousLinearMap.proj k : V →L[ℝ] ℝ)) := by
    funext z; simp
  rw [h]; exact ⟨_, ContinuousLinearMap.lipschitzWith _⟩

/-- the slope of the potential beside the host's is the push beside the host's -/
theorem D_uu {y : V → ℝ} {x : V} (h : DifferentiableAt ℝ y x) (h0 : V) (k : Fin 3) :
    D k (uu y h0) x = D k y x - h0 k := by
  unfold uu D
  rw [(h.hasFDerivAt.fun_sub (hasFDerivAt_linear h0 x)).fderiv, sub_apply]
  congr 1
  simp [Pi.single_apply]

namespace CornerFields
variable {Ψ : V → ℝ} {U : Set V} {y : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 h0 : V}

theorem lip_uu (h : CornerFields Ψ U y P ρ P0 h0) : ∃ C : ℝ≥0, LipschitzWith C (uu y h0) := by
  obtain ⟨C, hC⟩ := h.potential
  obtain ⟨C', hC'⟩ := lipschitz_linear h0
  exact ⟨_, hC.sub hC'⟩

theorem ae_diff (h : CornerFields Ψ U y P ρ P0 h0) : ∀ᵐ x, DifferentiableAt ℝ y x := by
  obtain ⟨C, hC⟩ := h.potential
  exact hC.ae_differentiableAt

theorem bound_P (h : CornerFields Ψ U y P ρ P0 h0) : ∃ B : ℝ, 0 ≤ B ∧ ∀ x k, |P x k - P0 k| ≤ B := by
  obtain ⟨B, hB⟩ := h.flux_bounded
  refine ⟨B + ‖P0‖, by have := (norm_nonneg _).trans (hB 0); positivity, fun x k => ?_⟩
  exact (abs_sub _ _).trans (add_le_add ((norm_le_pi_norm (P x) k).trans (hB x)) (norm_le_pi_norm P0 k))

theorem bound_push (h : CornerFields Ψ U y P ρ P0 h0) : ∃ B : ℝ, 0 ≤ B ∧ ∀ x k, |D k y x - h0 k| ≤ B := by
  obtain ⟨C, hC⟩ := h.potential
  exact ⟨C + ‖h0‖, by positivity, fun x k =>
    (abs_sub _ _).trans (add_le_add (abs_D_le hC k x) (norm_le_pi_norm h0 k))⟩

theorem measurable_en (h : CornerFields Ψ U y P ρ P0 h0) : Measurable (en Ψ y P P0 h0) := by
  have hp (k : Fin 3) : Measurable fun x => P x k := (measurable_pi_apply k).comp h.flux_measurable
  unfold en
  refine (Finset.measurable_fun_sum _ fun k _ => ((measurable_D k y).sub_const _).mul ((hp k).sub_const _)).sub
    ((h.energy_measurable.sub_const _).sub (Finset.measurable_fun_sum _ fun k _ => ((hp k).sub_const _).const_mul _))

/-- the partner energy beside the host's lies between nil and push times flux -/
theorem en_bounds (h : CornerFields Ψ U y P ρ P0 h0) :
    ∀ᵐ x, |en Ψ y P P0 h0 x| ≤ ∑ k, |D k y x - h0 k| * |P x k - P0 k| := by
  filter_upwards [h.law] with x hx
  have h1 := hx P0 h.value0
  have h2 := h.host (P x) (h.values x)
  have h3 : ∑ k, (D k y x - h0 k) * (P x k - P0 k) ≤ ∑ k, |D k y x - h0 k| * |P x k - P0 k| :=
    sum_le_sum fun k _ => (le_abs_self _).trans (abs_mul _ _).le
  have h4 : 0 ≤ en Ψ y P P0 h0 x := by
    unfold en; simp only [Fin.sum_univ_three] at h1 ⊢; linarith
  rw [abs_of_nonneg h4]
  refine le_trans ?_ h3
  unfold en; linarith

/-- The step of the partner energy from `x` to `x + s` is at least the flux at `x` times the step of the
push: `Ψ` lies above its plane. -/
theorem en_step (h : CornerFields Ψ U y P ρ P0 h0) (s : V) :
    ∀ᵐ x, ∑ k, ((D k y (x + s) - h0 k) - (D k y x - h0 k)) * (P x k - P0 k)
      ≤ en Ψ y P P0 h0 (x + s) - en Ψ y P P0 h0 x := by
  filter_upwards [(measurePreserving_add_right volume s).quasiMeasurePreserving.ae h.law] with x hx
  have h1 := hx (P x) (h.values x)
  unfold en; simp only [Fin.sum_univ_three] at h1 ⊢; linarith

/-- Gauss's law for the flux beside the host's -/
theorem source_beside (h : CornerFields Ψ U y P ρ P0 h0) {f : V → ℝ} {C : ℝ≥0} (hf : LipschitzWith C f)
    (hs : HasCompactSupport f) :
    (Integrable fun x => ∑ j, (P x j - P0 j) * D j f x) ∧
      ∫ x, ∑ j, (P x j - P0 j) * D j f x = -∫ x, ρ x * f x := by
  obtain ⟨R, _, hR⟩ := nil_outside hs
  obtain ⟨B, hB⟩ := h.flux_bounded
  have hp (k : Fin 3) : Measurable fun x => P x k := (measurable_pi_apply k).comp h.flux_measurable
  have i1 (j : Fin 3) : Integrable fun x => P x j * D j f x :=
    integrable_of_ball (B := B * C) (R := R) ((hp j).mul (measurable_D j f)).aestronglyMeasurable
      (ae_of_all _ fun x => by
        rw [abs_mul]
        exact mul_le_mul ((norm_le_pi_norm (P x) j).trans (hB x)) (abs_D_le hf j x) (abs_nonneg _)
          ((norm_nonneg _).trans (hB 0)))
      (fun x hx => by rw [(hR x hx).2 j, mul_zero])
  have i2 (j : Fin 3) : Integrable fun x => P0 j * D j f x :=
    (integrable_of_ball (B := C) (R := R) (measurable_D j f).aestronglyMeasurable
      (ae_of_all _ fun x => abs_D_le hf j x) (fun x hx => (hR x hx).2 j)).const_mul _
  have e : (fun x => ∑ j, (P x j - P0 j) * D j f x)
      = fun x => (∑ j, P x j * D j f x) - ∑ j, P0 j * D j f x := by
    funext x; rw [← sum_sub_distrib]; exact sum_congr rfl fun j _ => by ring
  have i3 : Integrable fun x => ∑ j, P x j * D j f x := integrable_finsetSum _ fun j _ => i1 j
  have i4 : Integrable fun x => ∑ j, P0 j * D j f x := integrable_finsetSum _ fun j _ => i2 j
  rw [e]
  refine ⟨i3.sub i4, ?_⟩
  rw [integral_sub i3 i4, h.source f ⟨C, hf⟩ hs, integral_finsetSum _ fun j _ => i2 j]
  simp [integral_const_mul, integral_D_eq_zero hf hs]

/-- **The picture shifted by `s`.** For every test function that is not negative. -/
theorem shifted_picture (h : CornerFields Ψ U y P ρ P0 h0) {χ : V → ℝ} {C : ℝ≥0} (hχ : LipschitzWith C χ)
    (hs : HasCompactSupport χ) (h0χ : ∀ x, 0 ≤ χ x) (h1χ : ∀ x, χ x ≤ 1) (s : V) :
    0 ≤ (∫ x, (χ (x - s) - χ x) * en Ψ y P P0 h0 x)
      + ∫ x, (uu y h0 (x + s) - uu y h0 x) * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x) := by
  obtain ⟨R, hR0, hR⟩ := nil_outside hs
  obtain ⟨Cu, hCu⟩ := h.lip_uu
  obtain ⟨Bp, hBp0, hBp⟩ := h.bound_P
  obtain ⟨Be, hBe0, hBe⟩ := h.bound_push
  have cu := hCu.continuous
  have cχ := hχ.continuous
  have aχ (x : V) : |χ x| ≤ 1 := by rw [abs_of_nonneg (h0χ x)]; exact h1χ x
  have hp (k : Fin 3) : Measurable fun x => P x k - P0 k :=
    ((measurable_pi_apply k).comp h.flux_measurable).sub_const _
  -- the step of the potential and its product with the test function
  set g : V → ℝ := fun x => uu y h0 (x + s) - uu y h0 x with hg
  have cg : Continuous g := (cu.comp (continuous_add_const s)).sub cu
  have lg : LipschitzWith (Cu + Cu) g := by
    have h1 : LipschitzWith Cu fun x => uu y h0 (x + s) := LipschitzWith.of_dist_le_mul fun x z => by
      have := hCu.dist_le_mul (x + s) (z + s)
      rwa [dist_add_right] at this
    exact h1.sub hCu
  have bg (x : V) : |g x| ≤ Cu * ‖s‖ := by
    have := hCu.dist_le_mul (x + s) x
    rwa [Real.dist_eq, dist_eq_norm, add_sub_cancel_left] at this
  have bg' (x : V) : |g x| ≤ (⟨Cu * ‖s‖, by positivity⟩ : ℝ≥0) := bg x
  have lf : LipschitzWith _ fun x => g x * χ x := lipschitz_mul (B := 1) lg hχ bg' (fun x => by simpa using aχ x)
  have sf : HasCompactSupport fun x => g x * χ x := hs.mul_left
  obtain ⟨j1, j2⟩ := h.source_beside lf sf
  -- the partner energy is bounded
  have be : ∀ᵐ x, |en Ψ y P P0 h0 x| ≤ 3 * (Be * Bp) := by
    filter_upwards [h.en_bounds] with x hx
    refine hx.trans ((sum_le_sum fun k _ => mul_le_mul (hBe x k) (hBp x k) (abs_nonneg _) hBe0).trans (le_of_eq ?_))
    simp
  have be' : ∀ᵐ x, |en Ψ y P P0 h0 (x + s)| ≤ 3 * (Be * Bp) :=
    (measurePreserving_add_right volume s).quasiMeasurePreserving.ae be
  have me := h.measurable_en
  have me' : Measurable fun x => en Ψ y P P0 h0 (x + s) := me.comp (measurable_add_const s)
  have i1 : Integrable fun x => χ x * en Ψ y P P0 h0 x :=
    integrable_of_ball (B := 3 * (Be * Bp)) (R := R) (cχ.measurable.mul me).aestronglyMeasurable
      (be.mono fun x hx => by
        rw [abs_mul]
        calc _ ≤ 1 * (3 * (Be * Bp)) := mul_le_mul (aχ x) hx (abs_nonneg _) zero_le_one
          _ = _ := one_mul _) (fun x hx => by rw [(hR x hx).1, zero_mul])
  have i2 : Integrable fun x => χ x * en Ψ y P P0 h0 (x + s) :=
    integrable_of_ball (B := 3 * (Be * Bp)) (R := R) (cχ.measurable.mul me').aestronglyMeasurable
      (be'.mono fun x hx => by
        rw [abs_mul]
        calc _ ≤ 1 * (3 * (Be * Bp)) := mul_le_mul (aχ x) hx (abs_nonneg _) zero_le_one
          _ = _ := one_mul _) (fun x hx => by rw [(hR x hx).1, zero_mul])
  have i3 : Integrable fun x => χ (x - s) * en Ψ y P P0 h0 x := by
    have := i2.comp_sub_right s
    simpa using this
  have iρ : Integrable fun x => ρ x * (g x * χ x) :=
    h.charge.mul_bdd (c := Cu * ‖s‖ * 1) (cg.mul cχ).aestronglyMeasurable (ae_of_all _ fun x => by
      rw [Real.norm_eq_abs, abs_mul]
      exact mul_le_mul (bg x) (aχ x) (abs_nonneg _) (by positivity))
  have iw : Integrable fun x => ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x := by
    refine (h.charge.mul_bdd (c := 1) cχ.aestronglyMeasurable (ae_of_all _ fun x => aχ x)).add ?_
    exact (h.source_beside hχ hs).1
  have igw : Integrable fun x => g x * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x) :=
    iw.bdd_mul (c := Cu * ‖s‖) cg.aestronglyMeasurable (ae_of_all _ bg)
  -- translation
  have t1 : ∫ x, χ (x - s) * en Ψ y P P0 h0 x = ∫ x, χ x * en Ψ y P P0 h0 (x + s) := by
    have := integral_add_right_eq_self (μ := (volume : Measure V)) (fun x => χ (x - s) * en Ψ y P P0 h0 x) s
    rw [← this]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only [add_sub_cancel_right])
  have t2 : ∫ x, (χ (x - s) - χ x) * en Ψ y P P0 h0 x
      = ∫ x, χ x * (en Ψ y P P0 h0 (x + s) - en Ψ y P P0 h0 x) := by
    have e1 : (fun x => (χ (x - s) - χ x) * en Ψ y P P0 h0 x)
        = fun x => χ (x - s) * en Ψ y P P0 h0 x - χ x * en Ψ y P P0 h0 x := by funext x; ring
    have e2 : (fun x => χ x * (en Ψ y P P0 h0 (x + s) - en Ψ y P P0 h0 x))
        = fun x => χ x * en Ψ y P P0 h0 (x + s) - χ x * en Ψ y P P0 h0 x := by funext x; ring
    rw [e1, e2, integral_sub i3 i1, integral_sub i2 i1, t1]
  have i4 : Integrable fun x => χ x * (en Ψ y P P0 h0 (x + s) - en Ψ y P P0 h0 x) := by
    refine (i2.sub i1).congr (ae_of_all _ fun x => ?_)
    simp only [Pi.sub_apply]; ring
  rw [t2, ← integral_add i4 igw]
  have z : ∫ x, ((∑ j, (P x j - P0 j) * D j (fun z => g z * χ z) x) + ρ x * (g x * χ x)) = 0 := by
    rw [integral_add j1 iρ, j2]; ring
  rw [← z]
  refine integral_mono_ae (j1.add iρ) (i4.add igw) ?_
  filter_upwards [h.en_step s, h.ae_diff, (measurePreserving_add_right volume s).quasiMeasurePreserving.ae h.ae_diff,
    hχ.ae_differentiableAt (μ := volume)] with x h1 h2 h3 h4
  have e (k : Fin 3) : D k (fun z => g z * χ z) x
      = ((D k y (x + s) - h0 k) - (D k y x - h0 k)) * χ x + g x * D k χ x := by
    have d1 : DifferentiableAt ℝ (uu y h0) x := (h2.hasFDerivAt.fun_sub (hasFDerivAt_linear h0 x)).differentiableAt
    have d2 : DifferentiableAt ℝ (uu y h0) (x + s) :=
      (h3.hasFDerivAt.fun_sub (hasFDerivAt_linear h0 (x + s))).differentiableAt
    have d3 : HasFDerivAt g (fderiv ℝ (uu y h0) (x + s) - fderiv ℝ (uu y h0) x) x :=
      ((hasFDerivAt_comp_add_right s).2 d2.hasFDerivAt).fun_sub d1.hasFDerivAt
    have d4 := d3.fun_mul h4.hasFDerivAt
    have e1 := D_uu h2 h0 k
    have e2 := D_uu h3 h0 k
    rw [← e1, ← e2]
    unfold D
    rw [d4.fderiv]
    simp; ring
  simp only [e]
  have h5 := mul_le_mul_of_nonneg_left h1 (h0χ x)
  have e3 : (∑ k, (P x k - P0 k) * (((D k y (x + s) - h0 k) - (D k y x - h0 k)) * χ x + g x * D k χ x))
        + ρ x * (g x * χ x)
      = χ x * (∑ k, ((D k y (x + s) - h0 k) - (D k y x - h0 k)) * (P x k - P0 k))
        + g x * (ρ x * χ x + ∑ k, (P x k - P0 k) * D k χ x) := by
    simp only [Fin.sum_univ_three]; ring
  rw [e3]
  linarith

end CornerFields
end LCC25
#print axioms LCC25.CornerFields.en_bounds
#print axioms LCC25.CornerFields.en_step
#print axioms LCC25.CornerFields.source_beside
#print axioms LCC25.CornerFields.shifted_picture
