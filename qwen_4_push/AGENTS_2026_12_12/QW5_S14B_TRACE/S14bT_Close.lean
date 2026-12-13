/-
QW5_S14B_TRACE — module 7: the inclusion `J` (O1) and the inner-face term that the frozen
weak-gradient identity omits (O2).

`HasBoundedInclusion` (frozen in module 4) is **proved**: the inclusion of the form domain
into `L²(Ω)` exists as a continuous complex-linear map with the shell's own constant
`b(b−a)/a`, and on every core gradient class it is that core element's function class. The
construction is the well-defined map "gradient class ↦ function class" on the gradient image
(well defined by the shell's gap, module 4), extended to the completion by uniform continuity.

`HasWeakGradient` (frozen in module 4) is **not** a theorem of the free-inner-face domain:
the exact integration by parts on the shell carries an extra term over the inner ball, and
the frozen identity is exactly the assertion that this term vanishes. `core_ibp_inner_term`
proves the exact identity with the term; `frozen_identity_imp_inner_term_zero` shows the
frozen statement forces the term to vanish for every pair of core functions. The term is the
inner-face (natural Neumann) boundary term of the record's C6.

No record file is edited.
-/
import S14bT_Witness

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT

variable {a b : ℝ}

/-! ## O1: the bounded inclusion `J : W → L²(Ω)` -/

/-- The function class of a core element, as an element of `L²(Ω)`. -/
def funClass (u : SmoothShell b) : Lp ℂ 2 (shellMeasure a b) :=
  u.memLp.toLp u.1

theorem coeFn_funClass (u : SmoothShell b) :
    (funClass (a := a) u : X → ℂ) =ᵐ[shellMeasure a b] u.1 :=
  MemLp.coeFn_toLp u.memLp

/-- Equal gradient classes give equal function classes: the shell's positive gap. -/
theorem funClass_congr (ha : 0 < a) (hab : a < b) {u v : SmoothShell b}
    (h : gradFun (a := a) u = gradFun (a := a) v) :
    funClass (a := a) u = funClass (a := a) v := by
  apply Lp.ext
  filter_upwards [coeFn_funClass (a := a) u, coeFn_funClass (a := a) v,
    ae_eq_of_gradFun_eq ha hab h] with x h1 h2 h3
  rw [h1, h2, h3]

theorem funClass_add {u v : SmoothShell b} :
    funClass (a := a) (ccAdd u v) = funClass (a := a) u + funClass (a := a) v :=
  toLp_add' u.memLp v.memLp (ccAdd u v).memLp

theorem funClass_smul (c : ℂ) (u : SmoothShell b) :
    funClass (a := a) (ccSmul c u) = c • funClass (a := a) u :=
  toLp_smul' c u.memLp (ccSmul c u).memLp

/-- The gradient class of a representative of an element of the gradient image. -/
theorem gradFun_choose (v : GradImage a b) :
    gradFun (a := a) (b := b) (Classical.choose v.2) = v.1 :=
  Classical.choose_spec v.2

/-- The candidate inclusion, read off a representative of the gradient class. -/
noncomputable def preJfun (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    Lp ℂ 2 (shellMeasure a b) :=
  funClass (a := a) (Classical.choose v.2)

theorem preJfun_add (ha : 0 < a) (hab : a < b) (v w : GradImage a b) :
    preJfun ha hab (v + w) = preJfun ha hab v + preJfun ha hab w := by
  have h1 : gradFun (a := a) (Classical.choose (v + w).2)
      = gradFun (a := a) (ccAdd (Classical.choose v.2) (Classical.choose w.2)) := by
    rw [gradFun_choose (v + w), gradFun_add, gradFun_choose v, gradFun_choose w]
    rfl
  show funClass (a := a) (Classical.choose (v + w).2)
      = funClass (a := a) (Classical.choose v.2) + funClass (a := a) (Classical.choose w.2)
  rw [funClass_congr ha hab h1, funClass_add]

theorem preJfun_smul (ha : 0 < a) (hab : a < b) (c : ℂ) (v : GradImage a b) :
    preJfun ha hab (c • v) = c • preJfun ha hab v := by
  have h1 : gradFun (a := a) (Classical.choose (c • v).2)
      = gradFun (a := a) (ccSmul c (Classical.choose v.2)) := by
    rw [gradFun_choose (c • v), gradFun_smul, gradFun_choose v]
    rfl
  show funClass (a := a) (Classical.choose (c • v).2)
      = c • funClass (a := a) (Classical.choose v.2)
  rw [funClass_congr ha hab h1, funClass_smul]

/-- **The inclusion on the gradient image**, as a complex-linear map. -/
noncomputable def preJ (ha : 0 < a) (hab : a < b) :
    GradImage a b →ₗ[ℂ] Lp ℂ 2 (shellMeasure a b) where
  toFun := preJfun ha hab
  map_add' := preJfun_add ha hab
  map_smul' := preJfun_smul ha hab

theorem preJ_apply (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    preJ ha hab v = funClass (a := a) (Classical.choose v.2) := rfl

/-- **The inclusion is bounded by the shell's gap constant `b(b−a)/a`.** -/
theorem preJ_bound (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    ‖preJ ha hab v‖ ≤ (b * (b - a) / a) * ‖v‖ := by
  have hb : 0 < b := ha.trans hab
  have hC : 0 ≤ b * (b - a) / a := by positivity
  have hgap := shell_gap (a := a) (b := b) ha hab
    ((Classical.choose v.2).contDiff.of_le (by simp)) (Classical.choose v.2).tsupport_subset
  have hA : ‖preJ ha hab v‖ ^ 2
      = ∫ x, ‖(Classical.choose v.2).1 x‖ ^ 2 ∂(shellMeasure a b) := by
    rw [preJ_apply]
    exact norm_toLp_sq (Classical.choose v.2).memLp
  have hB : ‖v‖ ^ 2
      = ∫ x, ‖gradVec (Classical.choose v.2).1 x‖ ^ 2 ∂(shellMeasure a b) := by
    have h2 : ‖v‖ = ‖gradFun (a := a) (Classical.choose v.2)‖ := by
      rw [← Submodule.norm_coe v]
      exact (congrArg norm (gradFun_choose v)).symm
    rw [h2]
    exact norm_toLp_sq ((Classical.choose v.2).memLp_gradVec (a := a))
  have hsq : ‖preJ ha hab v‖ ^ 2 ≤ ((b * (b - a) / a) * ‖v‖) ^ 2 := by
    rw [hA, mul_pow, hB]
    exact hgap
  calc ‖preJ ha hab v‖ = Real.sqrt (‖preJ ha hab v‖ ^ 2) :=
        (Real.sqrt_sq (norm_nonneg _)).symm
    _ ≤ Real.sqrt (((b * (b - a) / a) * ‖v‖) ^ 2) := Real.sqrt_le_sqrt hsq
    _ = (b * (b - a) / a) * ‖v‖ := Real.sqrt_sq (by positivity)

/-- The inclusion on the gradient image, as a continuous linear map. -/
noncomputable def Jcont (ha : 0 < a) (hab : a < b) :
    GradImage a b →L[ℂ] Lp ℂ 2 (shellMeasure a b) :=
  (preJ ha hab).mkContinuous (b * (b - a) / a) (preJ_bound ha hab)

theorem Jcont_apply (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    Jcont ha hab v = preJ ha hab v := rfl

/-- **The inclusion `J : W → L²(Ω)`**, extended to the completion by uniform continuity. -/
noncomputable def Jinc (ha : 0 < a) (hab : a < b) :
    W a b →L[ℂ] Lp ℂ 2 (shellMeasure a b) :=
  (Jcont ha hab).fromCompletion

theorem Jinc_coe (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    Jinc ha hab (v : W a b) = preJ ha hab v := by
  rw [Jinc, ContinuousLinearMap.fromCompletion_apply_coe, Jcont_apply]

/-- **The bound holds on the whole completion** (the gradient image is dense). -/
theorem Jinc_bound (ha : 0 < a) (hab : a < b) (x : W a b) :
    ‖Jinc ha hab x‖ ≤ (b * (b - a) / a) * ‖x‖ := by
  have hclosed : IsClosed {x : W a b | ‖Jinc ha hab x‖ ≤ (b * (b - a) / a) * ‖x‖} :=
    isClosed_le (continuous_norm.comp (Jinc ha hab).continuous)
      (continuous_const.mul continuous_norm)
  have hsub : Set.range (toW a b) ⊆ {x : W a b | ‖Jinc ha hab x‖ ≤ (b * (b - a) / a) * ‖x‖} := by
    rintro _ ⟨v, rfl⟩
    change ‖Jinc ha hab (toW a b v)‖ ≤ (b * (b - a) / a) * ‖toW a b v‖
    have h1 : Jinc ha hab (toW a b v) = preJ ha hab v := by
      rw [show toW a b v = (v : W a b) from rfl, Jinc_coe]
    have h2 : ‖toW a b v‖ = ‖v‖ := by
      rw [show toW a b v = (v : W a b) from rfl]
      exact UniformSpace.Completion.norm_coe v
    rw [h1, h2]
    exact preJ_bound ha hab v
  have hcl : closure (Set.range (toW a b)) ⊆
      {x : W a b | ‖Jinc ha hab x‖ ≤ (b * (b - a) / a) * ‖x‖} :=
    hclosed.closure_subset_iff.mpr hsub
  rw [(denseRange_toW a b).closure_eq] at hcl
  exact hcl (Set.mem_univ x)

/-- **O1 closed.** The inclusion `J` of the form domain into `L²(Ω)` exists: continuous,
complex linear, bounded by the shell's constant `b(b−a)/a`, and equal to the core element's
function class on every core gradient class. This is the frozen `HasBoundedInclusion`. -/
theorem hasBoundedInclusion (ha : 0 < a) (hab : a < b) : HasBoundedInclusion ha hab := by
  refine ⟨Jinc ha hab, Jinc_bound ha hab, ?_⟩
  intro u w hw
  have hinj : Function.Injective (Gr a b) := (Gr a b).injective
  have hw' : w = ((⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b) : W a b) := by
    apply hinj
    rw [Gr_coe]
    exact hw
  subst hw'
  have h1 : Jinc ha hab ((⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b) : W a b)
      = funClass (a := a)
          (Classical.choose (⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b).2) := by
    rw [Jinc_coe]
    rfl
  rw [h1]
  have h2 : gradFun (a := a)
      (Classical.choose (⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b).2)
      = gradFun (a := a) u :=
    gradFun_choose (⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b)
  rw [funClass_congr ha hab h2]
  rfl

/-! ## O2: the inner-face term

The frozen `HasWeakGradient` asserts, for every `w ∈ W`, every core test `φ` and every `j`,
`∫_Ω (J w) ∂_j φ = −∫_Ω (Gr w)_j φ`. On a core gradient class this is the integration by
parts below, whose right-hand side carries one more term, over the inner ball. The term is
exactly the inner-face boundary term (the natural Neumann condition of the record's C6); it
is absent from the frozen statement, which therefore fails. -/

/-- Leibniz for the pointwise product, evaluated in a coordinate direction. -/
theorem fderiv_mul_apply (u φ : SmoothShell b) (j : Fin 3) (x : X) :
    fderiv ℝ (fun y => u.1 y * φ.1 y) x (EuclideanSpace.single j (1 : ℝ))
      = fderiv ℝ u.1 x (EuclideanSpace.single j (1 : ℝ)) * φ.1 x
        + u.1 x * fderiv ℝ φ.1 x (EuclideanSpace.single j (1 : ℝ)) := by
  have h : (fun y => u.1 y * φ.1 y) = u.1 * φ.1 := rfl
  rw [h, fderiv_mul (𝕜 := ℝ) (u.differentiableAt x) (φ.differentiableAt x)]
  simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, smul_eq_mul]
  ring

/-- A product of two core functions is integrable on all of `X`. -/
theorem integrable_mul_volume {F G : X → ℂ} (hF : Continuous F) (hG : Continuous G)
    (hFs : tsupport F ⊆ ball (0 : X) b) (hGs : tsupport G ⊆ ball (0 : X) b) :
    Integrable (fun x => F x * G x) (volume : Measure X) := by
  refine Continuous.integrable_of_hasCompactSupport (hF.mul hG) ?_
  exact IsCompact.of_isClosed_subset (isCompact_closedBall (0 : X) b) (isClosed_tsupport _)
    (tsupport_mul_subset_left.trans (hFs.trans ball_subset_closedBall))

theorem disjoint_gradedShell_closedBall (ha : 0 < a) :
    Disjoint (gradedShell a b) (closedBall (0 : X) a) := by
  rw [Set.disjoint_left]
  intro x hx hy
  rw [gradedShell, mem_setOf_eq] at hx
  rw [mem_closedBall, dist_zero_right] at hy
  linarith [hx.1]

theorem integrableOn_of_support {F : X → ℂ} (hFc : Continuous F)
    (hFs : tsupport F ⊆ ball (0 : X) b) (s : Set X) :
    IntegrableOn F s (volume : Measure X) :=
  (hFc.integrable_of_hasCompactSupport
    (IsCompact.of_isClosed_subset (isCompact_closedBall (0 : X) b) (isClosed_tsupport _)
      (hFs.trans ball_subset_closedBall))).integrableOn

/-- **The shell and the inner ball split the whole-space integral** of a function supported
inside the outer ball. -/
theorem integral_eq_shell_add_closedBall (ha : 0 < a) {F : X → ℂ} (hFc : Continuous F)
    (hFs : tsupport F ⊆ ball (0 : X) b) :
    ∫ x, F x ∂(volume : Measure X)
      = (∫ x in gradedShell a b, F x) + ∫ x in closedBall (0 : X) a, F x := by
  have hzero : ∀ x, x ∉ gradedShell a b ∪ closedBall (0 : X) a → F x = 0 := by
    intro x hx
    rw [Set.mem_union, not_or, gradedShell, mem_setOf_eq, not_and_or, mem_closedBall,
      dist_zero_right, not_le] at hx
    obtain ⟨h1, h2⟩ := hx
    apply image_eq_zero_of_notMem_tsupport
    intro hmem
    have hb : b ≤ ‖x‖ := by
      rcases h1 with h1 | h1
      · linarith
      · exact le_of_not_gt h1
    have := hFs hmem
    rw [mem_ball, dist_zero_right] at this
    linarith
  have hsplit : ∫ x in gradedShell a b ∪ closedBall (0 : X) a, F x ∂(volume : Measure X)
      = (∫ x in gradedShell a b, F x) + ∫ x in closedBall (0 : X) a, F x :=
    setIntegral_union (disjoint_gradedShell_closedBall (b := b) ha) isClosed_closedBall.measurableSet
      (integrableOn_of_support hFc hFs _) (integrableOn_of_support hFc hFs _)
  rw [← hsplit]
  exact (setIntegral_eq_integral_of_forall_compl_eq_zero hzero).symm

/-- **The core integration by parts with the inner-face term.** For core `u`, `φ` and every
coordinate direction `j`, the exact identity on the graded shell carries the derivative of the
product over the inner ball. The frozen weak-gradient identity is this statement with that
term deleted. -/
theorem core_ibp_inner_term (ha : 0 < a) (hab : a < b) (u φ : SmoothShell b) (j : Fin 3) :
    (∫ x in gradedShell a b,
        u.1 x * fderiv ℝ φ.1 x (EuclideanSpace.single j (1 : ℝ)))
      = -(∫ x in gradedShell a b,
            fderiv ℝ u.1 x (EuclideanSpace.single j (1 : ℝ)) * φ.1 x)
        - ∫ x in closedBall (0 : X) a,
            fderiv ℝ (fun y => u.1 y * φ.1 y) x (EuclideanSpace.single j (1 : ℝ)) := by
  set e : X := EuclideanSpace.single j (1 : ℝ) with he
  have hcu : Continuous (fun x => fderiv ℝ u.1 x e) :=
    continuous_gradComp (u.contDiff.of_le (by simp)) j
  have hcp : Continuous (fun x => fderiv ℝ φ.1 x e) :=
    continuous_gradComp (φ.contDiff.of_le (by simp)) j
  have hsup_u : tsupport (fun x => fderiv ℝ u.1 x e) ⊆ ball (0 : X) b :=
    (tsupport_gradComp_subset (u := u.1) j).trans u.tsupport_subset
  have hsup_p : tsupport (fun x => fderiv ℝ φ.1 x e) ⊆ ball (0 : X) b :=
    (tsupport_gradComp_subset (u := φ.1) j).trans φ.tsupport_subset
  have h1 : Integrable (fun x => fderiv ℝ u.1 x e * φ.1 x) (volume : Measure X) :=
    integrable_mul_volume (b := b) (F := fun x => fderiv ℝ u.1 x e) (G := φ.1)
      hcu φ.continuous hsup_u φ.tsupport_subset
  have h2 : Integrable (fun x => u.1 x * fderiv ℝ φ.1 x e) (volume : Measure X) :=
    integrable_mul_volume (b := b) (F := u.1) (G := fun x => fderiv ℝ φ.1 x e)
      u.continuous hcp u.tsupport_subset hsup_p
  have h3 : Integrable (fun x => u.1 x * φ.1 x) (volume : Measure X) :=
    integrable_mul_volume (b := b) (F := u.1) (G := φ.1)
      u.continuous φ.continuous u.tsupport_subset φ.tsupport_subset
  have hIBP : ∫ x, u.1 x * fderiv ℝ φ.1 x e ∂(volume : Measure X)
      = -∫ x, fderiv ℝ u.1 x e * φ.1 x ∂(volume : Measure X) :=
    integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable h1 h2 h3
      (fun x _ => u.differentiableAt x) (fun x _ => φ.differentiableAt x)
  have hdecA := integral_eq_shell_add_closedBall (b := b)
    (F := fun x => u.1 x * fderiv ℝ φ.1 x e) ha (u.continuous.mul hcp)
    (tsupport_mul_subset_right.trans hsup_p)
  have hdecB := integral_eq_shell_add_closedBall (b := b)
    (F := fun x => fderiv ℝ u.1 x e * φ.1 x) ha (hcu.mul φ.continuous)
    (tsupport_mul_subset_left.trans hsup_u)
  have hcuφ : Continuous (fun x => fderiv ℝ (fun y => u.1 y * φ.1 y) x e) :=
    continuous_gradComp ((u.contDiff.mul φ.contDiff).of_le (by simp)) j
  have hsup_uφ : tsupport (fun x => fderiv ℝ (fun y => u.1 y * φ.1 y) x e) ⊆ ball (0 : X) b :=
    (tsupport_gradComp_subset (u := fun y => u.1 y * φ.1 y) j).trans
      ((tsupport_mul_subset_left).trans u.tsupport_subset)
  have hleib : ∫ x in closedBall (0 : X) a, fderiv ℝ (fun y => u.1 y * φ.1 y) x e
      = (∫ x in closedBall (0 : X) a, fderiv ℝ u.1 x e * φ.1 x)
        + ∫ x in closedBall (0 : X) a, u.1 x * fderiv ℝ φ.1 x e := by
    have hI1 : IntegrableOn (fun x => fderiv ℝ u.1 x e * φ.1 x)
        (closedBall (0 : X) a) (volume : Measure X) := h1.integrableOn
    have hI2 : IntegrableOn (fun x => u.1 x * fderiv ℝ φ.1 x e)
        (closedBall (0 : X) a) (volume : Measure X) := h2.integrableOn
    have hfun : (fun x => fderiv ℝ (fun y => u.1 y * φ.1 y) x e)
        = fun x => fderiv ℝ u.1 x e * φ.1 x + u.1 x * fderiv ℝ φ.1 x e := by
      funext x
      exact fderiv_mul_apply u φ j x
    rw [hfun, integral_add hI1 hI2]
  have hA : ∫ x in gradedShell a b, u.1 x * fderiv ℝ φ.1 x e
      = (∫ x, u.1 x * fderiv ℝ φ.1 x e) - ∫ x in closedBall (0 : X) a, u.1 x * fderiv ℝ φ.1 x e :=
    (eq_sub_iff_add_eq).mpr hdecA.symm
  have hB : ∫ x in gradedShell a b, fderiv ℝ u.1 x e * φ.1 x
      = (∫ x, fderiv ℝ u.1 x e * φ.1 x)
        - ∫ x in closedBall (0 : X) a, fderiv ℝ u.1 x e * φ.1 x :=
    (eq_sub_iff_add_eq).mpr hdecB.symm
  calc ∫ x in gradedShell a b, u.1 x * fderiv ℝ φ.1 x e
      = (∫ x, u.1 x * fderiv ℝ φ.1 x e)
          - ∫ x in closedBall (0 : X) a, u.1 x * fderiv ℝ φ.1 x e := hA
    _ = (-∫ x, fderiv ℝ u.1 x e * φ.1 x)
          - ∫ x in closedBall (0 : X) a, u.1 x * fderiv ℝ φ.1 x e := by rw [hIBP]
    _ = -((∫ x in gradedShell a b, fderiv ℝ u.1 x e * φ.1 x)
            + ∫ x in closedBall (0 : X) a, fderiv ℝ u.1 x e * φ.1 x)
          - ∫ x in closedBall (0 : X) a, u.1 x * fderiv ℝ φ.1 x e := by rw [hdecB]
    _ = -(∫ x in gradedShell a b, fderiv ℝ u.1 x e * φ.1 x)
          - ((∫ x in closedBall (0 : X) a, fderiv ℝ u.1 x e * φ.1 x)
            + ∫ x in closedBall (0 : X) a, u.1 x * fderiv ℝ φ.1 x e) := by ring
    _ = -(∫ x in gradedShell a b, fderiv ℝ u.1 x e * φ.1 x)
          - ∫ x in closedBall (0 : X) a, fderiv ℝ (fun y => u.1 y * φ.1 y) x e := by
        rw [hleib]

/-- **The frozen identity forces the inner-face term to vanish.** If the frozen
`HasWeakGradient` identity held for every pair of core functions, then the derivative of the
product over the inner ball would vanish identically. (It does not: the term is the inner-face
flux of the record's C6, and `core_ibp_inner_term` is the exact form of the identity.) -/
theorem frozen_identity_imp_inner_term_zero (ha : 0 < a) (hab : a < b)
    (h : ∀ (u φ : SmoothShell b) (j : Fin 3),
      (∫ x in gradedShell a b,
          u.1 x * fderiv ℝ φ.1 x (EuclideanSpace.single j (1 : ℝ)))
        = -(∫ x in gradedShell a b,
              fderiv ℝ u.1 x (EuclideanSpace.single j (1 : ℝ)) * φ.1 x))
    (u φ : SmoothShell b) (j : Fin 3) :
    ∫ x in closedBall (0 : X) a,
      fderiv ℝ (fun y => u.1 y * φ.1 y) x (EuclideanSpace.single j (1 : ℝ)) = 0 := by
  have h1 := core_ibp_inner_term ha hab u φ j
  have h2 := h u φ j
  rw [h2] at h1
  have h3 : -(∫ x in gradedShell a b,
        fderiv ℝ u.1 x (EuclideanSpace.single j (1 : ℝ)) * φ.1 x)
      + ∫ x in closedBall (0 : X) a,
          fderiv ℝ (fun y => u.1 y * φ.1 y) x (EuclideanSpace.single j (1 : ℝ))
      = -(∫ x in gradedShell a b,
            fderiv ℝ u.1 x (EuclideanSpace.single j (1 : ℝ)) * φ.1 x) + 0 := by
    rw [add_zero]
    exact (eq_sub_iff_add_eq).mp h1
  simpa using add_left_cancel h3

end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
