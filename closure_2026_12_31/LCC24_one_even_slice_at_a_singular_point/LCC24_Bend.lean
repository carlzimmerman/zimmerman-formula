import LCC24_Any

/-!
# LCC24, beyond the brief: the equation is the trace of the bending

In part B "even" is written as an equation tested with functions. Here it is tied to the shape of the slice in flat space-time. The slice
is the surface x -> (f(x), x). Its unit normal n turns along it, D n (u) = D X (B u): B is the bending, and its trace is the expansion, the
K of the record. It is shown that B is the derivative of A(grad f), so that trace K = div A(grad f); and, by parts, what the tested
equation says where the slice is smooth.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [CompleteSpace E]
  [MeasurableSpace E] [BorelSpace E]

/-! ## The slice as a surface in space-time -/

/-- the product of flat space-time for two vectors (time part, space part), c = 1 -/
def mink (a b : ℝ × E) : ℝ := -(a.1 * b.1) + ⟪a.2, b.2⟫_ℝ

/-- the slice as a surface: the place x goes to the event (f(x), x) -/
def embed (f : E → ℝ) (x : E) : ℝ × E := (f x, x)

/-- the unit normal of the slice, toward the future -/
def normal (f : E → ℝ) (x : E) : ℝ × E := (√(1 - ‖∇ f x‖ ^ 2))⁻¹ • ((1 : ℝ), ∇ f x)

theorem normal_eq (f : E → ℝ) (x : E) : normal f x = ((√(1 - ‖∇ f x‖ ^ 2))⁻¹, flux (∇ f x)) := by
  simp [normal, flux]

theorem embed_fderiv {f : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x) (u : E) :
    fderiv ℝ (embed f) x u = (⟪∇ f x, u⟫_ℝ, u) := by
  have h : HasFDerivAt (embed f) ((fderiv ℝ f x).prod (ContinuousLinearMap.id ℝ E)) x :=
    hf.hasFDerivAt.prodMk (hasFDerivAt_id x)
  rw [h.fderiv, inner_gradient_left]; rfl

theorem one_sub_sq_pos {v : E} (h : ‖v‖ < 1) : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]

/-- it has length one and points along time -/
theorem normal_unit {f : E → ℝ} {x : E} (h : ‖∇ f x‖ < 1) : mink (normal f x) (normal f x) = -1 := by
  have h1 := one_sub_sq_pos h
  have h2 := Real.sqrt_pos.mpr h1
  have h3 := Real.sq_sqrt h1.le
  rw [normal_eq, mink, flux, real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq]
  simp only
  have h4 : (√(1 - ‖∇ f x‖ ^ 2))⁻¹ ^ 2 * (1 - ‖∇ f x‖ ^ 2) = 1 := by
    rw [inv_pow, h3, inv_mul_cancel₀ h1.ne']
  linarith [h4, show (√(1 - ‖∇ f x‖ ^ 2))⁻¹ ^ 2 * (1 - ‖∇ f x‖ ^ 2) = (√(1 - ‖∇ f x‖ ^ 2))⁻¹ * (√(1 - ‖∇ f x‖ ^ 2))⁻¹
    - (√(1 - ‖∇ f x‖ ^ 2))⁻¹ * ((√(1 - ‖∇ f x‖ ^ 2))⁻¹ * ‖∇ f x‖ ^ 2) by ring]

/-- and it stands at right angles to every direction of the slice -/
theorem normal_right_angle {f : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x) (u : E) :
    mink (normal f x) (fderiv ℝ (embed f) x u) = 0 := by
  rw [normal_eq, embed_fderiv hf, mink, flux, real_inner_smul_left]; ring

theorem flux_contDiffAt {v : E} (h : ‖v‖ < 1) {n : WithTop ℕ∞} : ContDiffAt ℝ n (flux : E → E) v := by
  have h1 := one_sub_sq_pos h
  have h2 : ContDiffAt ℝ n (fun w : E => 1 - ‖w‖ ^ 2) v := contDiffAt_const.sub (contDiff_norm_sq ℝ).contDiffAt
  exact ((h2.sqrt h1.ne').inv (Real.sqrt_pos.mpr h1).ne').smul contDiffAt_id

theorem grad_contDiffAt {f : E → ℝ} {x : E} (h : ContDiffAt ℝ 2 f x) : ContDiffAt ℝ 1 (fun y => ∇ f y) x :=
  (InnerProductSpace.toDual ℝ E).symm.toContinuousLinearEquiv.contDiff.contDiffAt.comp x (h.fderiv_right (by norm_num))

/-- where f is twice smooth with a slope below one, A(grad f) is once smooth -/
theorem flow_contDiffAt {f : E → ℝ} {x : E} (h : ContDiffAt ℝ 2 f x) (hs : ‖∇ f x‖ < 1) :
    ContDiffAt ℝ 1 (fun y => flux (∇ f y)) x := (flux_contDiffAt hs).comp x (grad_contDiffAt h)

/-- B is the bending of the slice at x: going along the slice in the direction u, the unit normal changes by the direction B u of the slice -/
def IsBending (f : E → ℝ) (x : E) (B : E →L[ℝ] E) : Prop := ∀ u, fderiv ℝ (normal f) x u = fderiv ℝ (embed f) x (B u)

/-- the divergence of A(grad f) -/
def expansion (f : E → ℝ) (x : E) : ℝ := LinearMap.trace ℝ E (fderiv ℝ (fun y => flux (∇ f y)) x : E →L[ℝ] E).toLinearMap

/-- **The bending is the derivative of A(grad f).** -/
theorem bending {f : E → ℝ} {x : E} (h : ContDiffAt ℝ 2 f x) (hs : ‖∇ f x‖ < 1) :
    IsBending f x (fderiv ℝ (fun y => flux (∇ f y)) x) := fun u => by
  have hA := ((flow_contDiffAt h hs).differentiableAt one_ne_zero).hasFDerivAt
  have hW : ∀ v : E, ‖v‖ < 1 → (√(1 - ‖v‖ ^ 2))⁻¹ = √(1 + ‖flux v‖ ^ 2) := fun v hv => by
    have h1 := one_sub_sq_pos hv
    have h2 := Real.sqrt_pos.mpr h1
    have h3 := Real.sq_sqrt h1.le
    have e : 1 + ‖flux v‖ ^ 2 = ((√(1 - ‖v‖ ^ 2))⁻¹) ^ 2 := by
      rw [flux, norm_smul, mul_pow, Real.norm_of_nonneg (inv_nonneg.mpr h2.le), inv_pow, h3]
      field_simp; ring
    rw [e, Real.sqrt_sq (inv_nonneg.mpr h2.le)]
  have hnear : ∀ᶠ y in 𝓝 x, ‖∇ f y‖ < 1 :=
    (grad_contDiffAt h).continuousAt.norm.eventually (gt_mem_nhds hs)
  have hn : normal f =ᶠ[𝓝 x] fun y => (√(1 + ‖flux (∇ f y)‖ ^ 2), flux (∇ f y)) := by
    filter_upwards [hnear] with y hy
    rw [normal_eq, hW _ hy]
  have hpos : (0 : ℝ) < 1 + ‖flux (∇ f x)‖ ^ 2 := by positivity
  have h1 : HasFDerivAt (fun y => 1 + ‖flux (∇ f y)‖ ^ 2)
      (2 • (innerSL ℝ (flux (∇ f x))).comp (fderiv ℝ (fun y => flux (∇ f y)) x)) x := (hA.norm_sq).const_add 1
  have h2 := (h1.sqrt hpos.ne').prodMk hA
  rw [hn.fderiv_eq, h2.fderiv, embed_fderiv (h.differentiableAt (by norm_num))]
  refine Prod.ext ?_ rfl
  change (1 / (2 * √(1 + ‖flux (∇ f x)‖ ^ 2))) * (2 • ⟪flux (∇ f x), fderiv ℝ (fun y => flux (∇ f y)) x u⟫_ℝ)
    = ⟪∇ f x, fderiv ℝ (fun y => flux (∇ f y)) x u⟫_ℝ
  have h3 := Real.sqrt_pos.mpr (one_sub_sq_pos hs)
  rw [← hW _ hs, two_nsmul, flux, real_inner_smul_left]
  field_simp
  ring

/-- there is only one bending, and **its trace is div A(grad f)** -/
theorem trace_of_bending {f : E → ℝ} {x : E} (h : ContDiffAt ℝ 2 f x) (hs : ‖∇ f x‖ < 1) {B : E →L[ℝ] E} (hB : IsBending f x B) :
    LinearMap.trace ℝ E B.toLinearMap = expansion f x := by
  have e : B = fderiv ℝ (fun y => flux (∇ f y)) x := by
    ext1 u
    have h1 := (hB u).symm.trans (bending h hs u)
    rw [embed_fderiv (h.differentiableAt (by norm_num)), embed_fderiv (h.differentiableAt (by norm_num))] at h1
    exact (Prod.ext_iff.mp h1).2
  rw [e]; rfl

/-! ## Integration by parts -/

/-- the divergence of a once smooth flow of bounded reach sums to zero -/
theorem integral_trace_zero {B : E → E} (hB : ContDiff ℝ 1 B) (hc : HasCompactSupport B) :
    ∫ x, LinearMap.trace ℝ E (fderiv ℝ B x).toLinearMap = 0 := by
  have hcf : Continuous fun x => fderiv ℝ B x := hB.continuous_fderiv one_ne_zero
  have hcs : HasCompactSupport fun x => fderiv ℝ B x := hc.fderiv ℝ
  obtain ⟨R, hR⟩ := hc.isBounded.subset_closedBall (0 : E)
  let χ : ContDiffBump (0 : E) := ⟨|R| + 1, |R| + 2, by positivity, by linarith⟩
  have hone : ∀ x ∈ tsupport B, χ x = 1 ∧ fderiv ℝ χ x = 0 := fun x hx => by
    have h1 : x ∈ ball (0 : E) (|R| + 1) := by
      have := hR hx
      rw [mem_closedBall] at this; rw [mem_ball]
      linarith [le_abs_self R]
    refine ⟨χ.one_of_mem_closedBall (ball_subset_closedBall h1), ?_⟩
    have h2 : (χ : E → ℝ) =ᶠ[𝓝 x] fun _ => 1 := by
      filter_upwards [isOpen_ball.mem_nhds h1] with y hy using χ.one_of_mem_closedBall (ball_subset_closedBall hy)
    rw [h2.fderiv_eq, fderiv_const_apply]
  have key : ∀ v : E, ∫ x, ⟪v, fderiv ℝ B x v⟫_ℝ = 0 := fun v => by
    have hd : ∀ x, HasFDerivAt (fun x => ⟪v, B x⟫_ℝ) ((innerSL ℝ v).comp (fderiv ℝ B x)) x := fun x =>
      (innerSL ℝ v).hasFDerivAt.comp x ((hB.differentiable one_ne_zero) x).hasFDerivAt
    have hf : ∀ x, fderiv ℝ (fun x => ⟪v, B x⟫_ℝ) x v = ⟪v, fderiv ℝ B x v⟫_ℝ := fun x => by rw [(hd x).fderiv]; rfl
    have e1 : ∀ x, ⟪v, B x⟫_ℝ * fderiv ℝ χ x v = 0 := fun x => by
      by_cases hx : x ∈ tsupport B
      · rw [(hone x hx).2]; simp
      · rw [image_eq_zero_of_notMem_tsupport hx, inner_zero_right, zero_mul]
    have e2 : ∀ x, fderiv ℝ (fun x => ⟪v, B x⟫_ℝ) x v * χ x = ⟪v, fderiv ℝ B x v⟫_ℝ := fun x => by
      rw [hf]
      by_cases hx : x ∈ tsupport B
      · rw [(hone x hx).1, mul_one]
      · rw [fderiv_of_notMem_tsupport ℝ hx]; simp
    have e3 : ∀ x, ⟪v, B x⟫_ℝ * χ x = ⟪v, B x⟫_ℝ := fun x => by
      by_cases hx : x ∈ tsupport B
      · rw [(hone x hx).1, mul_one]
      · rw [image_eq_zero_of_notMem_tsupport hx]; simp
    have h := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure E)) (𝕜 := ℝ) (v := v)
      (f := fun x => ⟪v, B x⟫_ℝ) (g := χ) ?_ ?_ ?_ (fun x _ => (hd x).differentiableAt) (fun x _ => χ.contDiff.differentiable one_ne_zero x)
    · simp only [e1, e2, integral_zero] at h
      linarith
    · simp only [e2]
      exact (continuous_const.inner (hcf.clm_apply continuous_const)).integrable_of_hasCompactSupport
        (hcs.mono fun x hx => by
          contrapose! hx
          simp only [Function.mem_support, not_not] at hx ⊢
          rw [hx]; simp)
    · simp only [e1]; exact integrable_zero _ _ _
    · simp only [e3]
      exact (continuous_const.inner hB.continuous).integrable_of_hasCompactSupport
        (hc.mono fun x hx => by
          contrapose! hx
          simp only [Function.mem_support, not_not] at hx ⊢
          rw [hx]; simp)
  have e : ∀ x, LinearMap.trace ℝ E (fderiv ℝ B x).toLinearMap
      = ∑ i, ⟪stdOrthonormalBasis ℝ E i, fderiv ℝ B x (stdOrthonormalBasis ℝ E i)⟫_ℝ := fun x =>
    LinearMap.trace_eq_sum_inner _ (stdOrthonormalBasis ℝ E)
  simp only [e]
  rw [integral_finsetSum]
  · exact Finset.sum_eq_zero fun i _ => key _
  · intro i _
    exact (continuous_const.inner (hcf.clm_apply continuous_const)).integrable_of_hasCompactSupport
      (hcs.mono fun x hx => by
        contrapose! hx
        simp only [Function.mem_support, not_not] at hx ⊢
        rw [hx]; simp)

/-- **By parts.** A: a flow, once smooth around every place of the reach of phi. Then Int A . grad phi = - Int phi div A. -/
theorem by_parts {A : E → E} {φ : E → ℝ} (hA : ∀ x ∈ tsupport φ, ContDiffAt ℝ 1 A x) (hφ : ContDiff ℝ 1 φ)
    (hc : HasCompactSupport φ) : Integrable (fun x => fderiv ℝ φ x (A x)) ∧
    Integrable (fun x => φ x * LinearMap.trace ℝ E (fderiv ℝ A x).toLinearMap) ∧
      ∫ x, fderiv ℝ φ x (A x) = -∫ x, φ x * LinearMap.trace ℝ E (fderiv ℝ A x).toLinearMap := by
  have hzero : ∀ x ∉ tsupport φ, φ =ᶠ[𝓝 x] 0 := fun x hx => notMem_tsupport_iff_eventuallyEq.mp hx
  have hB : ContDiff ℝ 1 fun x => φ x • A x := contDiff_iff_contDiffAt.mpr fun x => by
    by_cases hx : x ∈ tsupport φ
    · exact hφ.contDiffAt.smul (hA x hx)
    · refine (contDiffAt_const (c := (0 : E))).congr_of_eventuallyEq ?_
      filter_upwards [hzero x hx] with y hy
      rw [hy]; simp
  have h1 := integral_trace_zero hB hc.smul_right
  have e : ∀ x, LinearMap.trace ℝ E (fderiv ℝ (fun x => φ x • A x) x).toLinearMap
      = fderiv ℝ φ x (A x) + φ x * LinearMap.trace ℝ E (fderiv ℝ A x).toLinearMap := fun x => by
    by_cases hx : x ∈ tsupport φ
    · rw [fderiv_fun_smul (hφ.differentiable one_ne_zero x) ((hA x hx).differentiableAt one_ne_zero)]
      have h2 : ((φ x • fderiv ℝ A x + (fderiv ℝ φ x).smulRight (A x) : E →L[ℝ] E) : E →ₗ[ℝ] E)
          = φ x • (fderiv ℝ A x).toLinearMap + (fderiv ℝ φ x).toLinearMap.smulRight (A x) := rfl
      rw [h2, map_add, map_smul, LinearMap.trace_smulRight, smul_eq_mul]
      change _ + fderiv ℝ φ x (A x) = _
      ring
    · have h3 : (fun x => φ x • A x) =ᶠ[𝓝 x] fun _ => 0 := by
        filter_upwards [hzero x hx] with y hy
        rw [hy]; simp
      rw [h3.fderiv_eq, fderiv_const_apply, fderiv_of_notMem_tsupport ℝ hx, image_eq_zero_of_notMem_tsupport hx]
      simp
  have i1 : Integrable fun x => fderiv ℝ φ x (A x) := by
    have hcont : Continuous fun x => fderiv ℝ φ x (A x) := continuous_iff_continuousAt.mpr fun x => by
      by_cases hx : x ∈ tsupport φ
      · exact (hφ.continuous_fderiv one_ne_zero).continuousAt.clm_apply (hA x hx).continuousAt
      · refine (continuousAt_const (y := (0 : ℝ))).congr ?_
        filter_upwards [(isClosed_tsupport φ).isOpen_compl.mem_nhds hx] with y hy
        rw [fderiv_of_notMem_tsupport ℝ hy]; simp
    refine hcont.integrable_of_hasCompactSupport ((hc.fderiv ℝ).mono fun x hx => ?_)
    contrapose! hx
    simp only [Function.mem_support, not_not] at hx ⊢
    rw [hx]; simp
  have i2 : Integrable fun x => LinearMap.trace ℝ E (fderiv ℝ (fun x => φ x • A x) x).toLinearMap := by
    have hcont : Continuous fun x => LinearMap.trace ℝ E (fderiv ℝ (fun x => φ x • A x) x).toLinearMap :=
      (LinearMap.continuous_of_finiteDimensional ((LinearMap.trace ℝ E).comp (ContinuousLinearMap.coeLM ℝ))).comp
        (hB.continuous_fderiv one_ne_zero)
    refine hcont.integrable_of_hasCompactSupport (((hc.smul_right (f' := A)).fderiv ℝ).mono fun x hx => ?_)
    contrapose! hx
    simp only [Function.mem_support, not_not] at hx ⊢
    have hx' : fderiv ℝ (fun x => φ x • A x) x = 0 := hx
    rw [hx']; simp
  have i3 : Integrable fun x => φ x * LinearMap.trace ℝ E (fderiv ℝ A x).toLinearMap := by
    refine (i2.sub i1).congr (ae_of_all _ fun x => ?_)
    simp only [Pi.sub_apply]
    rw [e x]; ring
  refine ⟨i1, i3, ?_⟩
  simp only [e] at h1
  rw [integral_add i1 i3] at h1
  linarith

end

end LCC24

#print axioms LCC24.normal_eq
#print axioms LCC24.embed_fderiv
#print axioms LCC24.one_sub_sq_pos
#print axioms LCC24.normal_unit
#print axioms LCC24.normal_right_angle
#print axioms LCC24.flux_contDiffAt
#print axioms LCC24.grad_contDiffAt
#print axioms LCC24.flow_contDiffAt
#print axioms LCC24.bending
#print axioms LCC24.trace_of_bending
#print axioms LCC24.integral_trace_zero
#print axioms LCC24.by_parts
