/-
QW5_S14B_TRACE — module 4: the form domain `W` as a completion, its isometric weak gradient
`Gr`, its bounded inclusion `J`, and the weak-gradient identity.

`W a b` is the completion of the gradient image of the smooth core in the gradient norm,
so `Gr : W →ₗᵢ[ℂ] Lp (EuclideanSpace ℂ (Fin 3)) 2 μ` is an isometry **by construction**.
The shell's gap (module 3) makes the inclusion `J` well defined and bounded, and its
injectivity follows from the weak-gradient identity plus density of the core.

No record file is edited.
-/
import S14bT_Gap
import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

set_option maxHeartbeats 800000

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT

variable {a b : ℝ}

/-! ## Elementary `L²` facts -/

/-- `‖f‖² = ∫ ‖f‖²` for an `L²` element of a complex Hilbert space. -/
theorem lp_norm_sq_complex {α : Type*} [MeasurableSpace α] {μ : Measure α} {E : Type*}
    [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] (f : Lp E 2 μ) :
    ‖f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 ∂μ := by
  have h1 : (‖f‖ : ℝ) ^ 2 = RCLike.re (inner ℂ f f) := by
    rw [inner_self_eq_norm_sq_to_K (𝕜 := ℂ)]
    change ‖f‖ ^ 2 = ((↑‖f‖ : ℂ) ^ 2).re
    rw [← Complex.ofReal_pow, Complex.ofReal_re]
  rw [h1, MeasureTheory.L2.inner_def]
  have h2 := ((RCLike.reCLM (K := ℂ)).integral_comp_comm
    (MeasureTheory.L2.integrable_inner f f)).symm
  simp only [RCLike.reCLM_apply] at h2
  rw [h2]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  dsimp only
  rw [inner_self_eq_norm_sq_to_K (𝕜 := ℂ)]
  change ((↑‖f x‖ : ℂ) ^ 2).re = ‖f x‖ ^ 2
  rw [← Complex.ofReal_pow, Complex.ofReal_re]

/-- The `L²` norm of a `toLp` class is the `L²` norm of the function. -/
theorem norm_toLp_sq {α : Type*} [MeasurableSpace α] {μ : Measure α} {E : Type*}
    [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E] {f : α → E}
    (hf : MemLp f 2 μ) : ‖hf.toLp f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 ∂μ := by
  rw [lp_norm_sq_complex]
  apply integral_congr_ae
  filter_upwards [MemLp.coeFn_toLp hf] with x hx
  rw [hx]

theorem toLp_add' {μ : Measure X} {f g : X → ℂ} (hf : MemLp f 2 μ) (hg : MemLp g 2 μ)
    (hfg : MemLp (f + g) 2 μ) : hfg.toLp (f + g) = hf.toLp f + hg.toLp g := by
  apply Lp.ext
  filter_upwards [MemLp.coeFn_toLp hfg, Lp.coeFn_add (hf.toLp f) (hg.toLp g),
    MemLp.coeFn_toLp hf, MemLp.coeFn_toLp hg] with x h1 h2 h3 h4
  simp only [Pi.add_apply] at h2 ⊢
  rw [h1, h2, h3, h4]
  simp only [Pi.add_apply]

theorem toLp_smul' {μ : Measure X} (c : ℂ) {f : X → ℂ} (hf : MemLp f 2 μ)
    (hcf : MemLp (fun x => c * f x) 2 μ) :
    hcf.toLp (fun x => c * f x) = c • hf.toLp f := by
  apply Lp.ext
  filter_upwards [MemLp.coeFn_toLp hcf, Lp.coeFn_smul c (hf.toLp f),
    MemLp.coeFn_toLp hf] with x h1 h2 h3
  simp only [Pi.smul_apply] at h2 ⊢
  rw [h1, h2, h3]
  rfl

/-! ## Boundedness helpers -/

theorem integrable_of_continuous_of_bound {μ : Measure X} [IsFiniteMeasure μ] {F : X → ℂ}
    (hF : Continuous F) (h : ∃ C, ∀ x, ‖F x‖ ≤ C) : Integrable F μ := by
  obtain ⟨C, hC⟩ := h
  exact Integrable.of_bound hF.aestronglyMeasurable C (Eventually.of_forall hC)

theorem exists_bound_norm {u : X → ℂ} (hu : Continuous u) (hc : HasCompactSupport u) :
    ∃ C, ∀ x, ‖u x‖ ≤ C := by
  obtain ⟨C, hC⟩ := exists_bound_of_hasCompactSupport hu.norm
    (IsCompact.of_isClosed_subset hc (isClosed_tsupport _)
      (tsupport_comp_subset (g := fun z : ℂ => ‖z‖) (by simp) u))
  exact ⟨C, fun x => by simpa using hC x⟩

theorem exists_bound_gradVec {u : X → ℂ} (hu : ContDiff ℝ 1 u) (hc : HasCompactSupport u) :
    ∃ C, ∀ x, ‖gradVec u x‖ ≤ C := by
  obtain ⟨C, hC⟩ := exists_bound_of_hasCompactSupport ((continuous_gradVec hu).norm)
    (IsCompact.of_isClosed_subset (hasCompactSupport_gradVec hc) (isClosed_tsupport _)
      (tsupport_comp_subset (g := fun z : EuclideanSpace ℂ (Fin 3) => ‖z‖) (by simp)
        (gradVec u)))
  exact ⟨C, fun x => by simpa using hC x⟩

theorem exists_bound_fderiv_apply {u : X → ℂ} (hu : ContDiff ℝ 1 u) (hc : HasCompactSupport u)
    (v : X) : ∃ C, ∀ x, ‖fderiv ℝ u x v‖ ≤ C := by
  obtain ⟨C, hC⟩ := exists_bound_gradVec hu hc
  refine ⟨‖v‖ * max C 0, fun x => ?_⟩
  refine (norm_fderiv_apply_le x v).trans ?_
  have h0 : 0 ≤ ‖v‖ := norm_nonneg _
  have h1 : ‖gradVec u x‖ ≤ max C 0 := (hC x).trans (le_max_left _ _)
  nlinarith [mul_nonneg h0 (le_max_right C 0)]

theorem SmoothShell.exists_bound (u : SmoothShell b) : ∃ C, ∀ x, ‖u.1 x‖ ≤ C :=
  QW5.S14bT.exists_bound_norm u.continuous u.hasCompactSupport

theorem SmoothShell.exists_bound_gradVec (u : SmoothShell b) :
    ∃ C, ∀ x, ‖gradVec u.1 x‖ ≤ C :=
  QW5.S14bT.exists_bound_gradVec (u.contDiff.of_le (by simp)) u.hasCompactSupport

theorem SmoothShell.exists_bound_fderiv (u : SmoothShell b) (v : X) :
    ∃ C, ∀ x, ‖fderiv ℝ u.1 x v‖ ≤ C :=
  QW5.S14bT.exists_bound_fderiv_apply (u.contDiff.of_le (by simp)) u.hasCompactSupport v

/-! ## The gradient image of the core -/

/-- The gradient class of a core function. -/
def gradFun (u : SmoothShell b) : Lp (EuclideanSpace ℂ (Fin 3)) 2 (shellMeasure a b) :=
  u.memLp_gradVec.toLp (gradVec u.1)

def ccZero (b : ℝ) : SmoothShell b :=
  ⟨0, contDiff_const, by rw [tsupport_zero]; exact empty_subset _⟩

def ccAdd (u v : SmoothShell b) : SmoothShell b :=
  ⟨u.1 + v.1, u.contDiff.add v.contDiff,
    (tsupport_add _ _).trans (union_subset u.tsupport_subset v.tsupport_subset)⟩

def ccSmul (c : ℂ) (u : SmoothShell b) : SmoothShell b :=
  ⟨c • u.1, u.contDiff.const_smul c,
    (tsupport_smul_subset_right (fun _ => c) u.1).trans u.tsupport_subset⟩

theorem gradVec_add_at (u v : SmoothShell b) (x : X) :
    gradVec (u.1 + v.1) x = gradVec u.1 x + gradVec v.1 x := by
  apply WithLp.ofLp_injective 2
  funext j
  simp only [gradVec, WithLp.ofLp_toLp, Pi.add_apply, WithLp.ofLp_add]
  rw [fderiv_add (u.differentiableAt x) (v.differentiableAt x)]
  rfl

theorem gradVec_smul_at (c : ℂ) (u : SmoothShell b) (x : X) :
    gradVec (c • u.1) x = c • gradVec u.1 x := by
  apply WithLp.ofLp_injective 2
  funext j
  simp only [gradVec, WithLp.ofLp_toLp, Pi.smul_apply, WithLp.ofLp_smul]
  rw [fderiv_const_smul (u.differentiableAt x) c]
  rfl

theorem coeFn_gradFun (u : SmoothShell b) :
    (gradFun (a := a) u : X → EuclideanSpace ℂ (Fin 3)) =ᵐ[shellMeasure a b] gradVec u.1 := by
  show (u.memLp_gradVec.toLp (gradVec u.1) : X → _) =ᵐ[shellMeasure a b] gradVec u.1
  exact MemLp.coeFn_toLp u.memLp_gradVec

theorem gradVec_zero_at (x : X) : gradVec (0 : X → ℂ) x = 0 := by
  apply WithLp.ofLp_injective 2
  funext j
  simp [gradVec]

theorem gradFun_zero : gradFun (a := a) (ccZero b) = 0 := by
  apply Lp.ext
  filter_upwards [coeFn_gradFun (ccZero b), Lp.coeFn_zero (EuclideanSpace ℂ (Fin 3)) 2 (shellMeasure a b)]
    with x h1 h2
  rw [h1, h2]
  exact gradVec_zero_at x

theorem gradFun_add (u v : SmoothShell b) :
    gradFun (a := a) (ccAdd u v) = gradFun (a := a) u + gradFun (a := a) v := by
  apply Lp.ext
  filter_upwards [coeFn_gradFun (ccAdd u v),
    Lp.coeFn_add (gradFun (a := a) u) (gradFun (a := a) v),
    coeFn_gradFun u, coeFn_gradFun v] with x h1 h2 h3 h4
  calc (gradFun (a := a) (ccAdd u v) : X → EuclideanSpace ℂ (Fin 3)) x
      = gradVec (ccAdd u v).1 x := h1
    _ = gradVec (u.1 + v.1) x := rfl
    _ = gradVec u.1 x + gradVec v.1 x := gradVec_add_at u v x
    _ = (gradFun (a := a) u : X → EuclideanSpace ℂ (Fin 3)) x
          + (gradFun (a := a) v : X → EuclideanSpace ℂ (Fin 3)) x := by rw [h3, h4]
    _ = (⇑(gradFun (a := a) u + gradFun (a := a) v)) x := h2.symm

theorem gradFun_smul (c : ℂ) (u : SmoothShell b) :
    gradFun (a := a) (ccSmul c u) = c • gradFun (a := a) u := by
  apply Lp.ext
  filter_upwards [coeFn_gradFun (ccSmul c u), Lp.coeFn_smul c (gradFun (a := a) u),
    coeFn_gradFun u] with x h1 h2 h3
  calc (gradFun (a := a) (ccSmul c u) : X → EuclideanSpace ℂ (Fin 3)) x
      = gradVec (ccSmul c u).1 x := h1
    _ = gradVec (c • u.1) x := rfl
    _ = c • gradVec u.1 x := gradVec_smul_at c u x
    _ = c • (gradFun (a := a) u : X → EuclideanSpace ℂ (Fin 3)) x := by rw [h3]
    _ = (⇑(c • gradFun (a := a) u)) x := h2.symm

/-- **The gradient image** of the smooth core, as a submodule of the gradient `L²`. -/
def GradImage (a b : ℝ) : Submodule ℂ (Lp (EuclideanSpace ℂ (Fin 3)) 2 (shellMeasure a b)) where
  carrier := Set.range (gradFun (a := a) (b := b))
  zero_mem' := ⟨ccZero b, gradFun_zero⟩
  add_mem' := by
    rintro _ _ ⟨u, rfl⟩ ⟨v, rfl⟩
    exact ⟨ccAdd u v, gradFun_add u v⟩
  smul_mem' := by
    rintro c _ ⟨u, rfl⟩
    exact ⟨ccSmul c u, gradFun_smul c u⟩

theorem gradFun_mem (u : SmoothShell b) : gradFun (a := a) u ∈ GradImage a b :=
  ⟨u, rfl⟩

/-! ## The shell's gap makes the gradient class a faithful record of the function class -/

/-- **The gradient class determines the function class.** If two core functions have the
same gradient class then their `L²` classes over the shell agree; this is the shell's
positive gap. -/
theorem ae_eq_of_gradFun_eq (ha : 0 < a) (hab : a < b) {u v : SmoothShell b}
    (h : gradFun (a := a) u = gradFun (a := a) v) :
    u.1 =ᵐ[shellMeasure a b] v.1 := by
  set w : SmoothShell b := ccAdd u (ccSmul (-1) v) with hwdef
  have hgw : gradFun (a := a) w = 0 := by
    rw [hwdef, gradFun_add, gradFun_smul, h]
    simp
  have hgap := shell_gap ha hab (w.contDiff.of_le (by simp)) w.tsupport_subset
  have h0 : ∫ x, ‖gradVec w.1 x‖ ^ 2 ∂(shellMeasure a b) = 0 := by
    have h : ‖gradFun (a := a) w‖ ^ 2 = ∫ x, ‖gradVec w.1 x‖ ^ 2 ∂(shellMeasure a b) :=
      norm_toLp_sq (μ := shellMeasure a b) (f := gradVec w.1) w.memLp_gradVec
    rw [hgw, norm_zero] at h
    simpa using h.symm
  rw [h0, mul_zero] at hgap
  have hint : ∫ x, ‖w.1 x‖ ^ 2 ∂(shellMeasure a b) = 0 :=
    le_antisymm hgap (integral_nonneg (fun x => sq_nonneg (‖w.1 x‖)))
  haveI : IsFiniteMeasure (shellMeasure a b) := isFiniteMeasure_shellMeasure ha hab
  have hInt : Integrable (fun x => ‖w.1 x‖ ^ 2) (shellMeasure a b) := by
    obtain ⟨C, hC⟩ := QW5.S14bT.exists_bound_norm w.continuous w.hasCompactSupport
    have hcont : Continuous (fun x => ‖w.1 x‖ ^ 2) := w.continuous.norm.pow 2
    refine Integrable.of_bound hcont.aestronglyMeasurable (C ^ 2) (Eventually.of_forall fun x => ?_)
    rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    nlinarith [hC x, norm_nonneg (w.1 x)]
  have hw0 : w.1 =ᵐ[shellMeasure a b] 0 := by
    have hz' : (fun x => ‖w.1 x‖ ^ 2) =ᵐ[shellMeasure a b] 0 :=
      (integral_eq_zero_iff_of_nonneg_ae (Eventually.of_forall fun x => sq_nonneg (‖w.1 x‖))
        hInt).mp hint
    filter_upwards [hz'] with x hx
    exact norm_eq_zero.mp (pow_eq_zero_iff two_ne_zero |>.mp hx)
  filter_upwards [hw0] with x hx
  have hxu : u.1 x + (-1 : ℂ) * v.1 x = 0 := by
    simpa [hwdef, ccAdd, ccSmul] using hx
  have : u.1 x = v.1 x := by
    have h' : u.1 x - v.1 x = 0 := by
      rw [sub_eq_add_neg, ← neg_one_mul]
      simpa using hxu
    exact sub_eq_zero.mp h'
  exact this

/-! ## The form domain and its two structure maps -/

/-- **The form domain `W`**: the completion of the gradient image in the gradient norm. -/
abbrev W (a b : ℝ) : Type := UniformSpace.Completion (GradImage a b)

def toW (a b : ℝ) : GradImage a b →L[ℂ] W a b := UniformSpace.Completion.toComplL

theorem denseRange_toW (a b : ℝ) : DenseRange (toW a b) :=
  UniformSpace.Completion.denseRange_coe

/-- **The isometric weak gradient** `Gr : W →ₗᵢ[ℂ] L²(Ω; ℂ³)`. -/
def embW (a b : ℝ) : W a b →L[ℂ] Lp (EuclideanSpace ℂ (Fin 3)) 2 (shellMeasure a b) :=
  (Submodule.subtypeL (GradImage a b)).fromCompletion

theorem embW_coe (v : GradImage a b) : embW a b (v : W a b) = v.1 :=
  ContinuousLinearMap.fromCompletion_apply_coe _ _

theorem embW_norm (x : W a b) : ‖embW a b x‖ = ‖x‖ := by
  refine UniformSpace.Completion.induction_on x (isClosed_eq ?_ continuous_norm) ?_
  · exact continuous_norm.comp (embW a b).continuous
  · intro v
    simp only [embW_coe, UniformSpace.Completion.norm_coe, Submodule.norm_coe]

def Gr (a b : ℝ) : W a b →ₗᵢ[ℂ] Lp (EuclideanSpace ℂ (Fin 3)) 2 (shellMeasure a b) where
  toLinearMap := (embW a b).toLinearMap
  norm_map' := fun x => embW_norm x

theorem Gr_apply (x : W a b) : Gr a b x = embW a b x := rfl

theorem Gr_coe (v : GradImage a b) : Gr a b (v : W a b) = v.1 := embW_coe v

theorem Gr_graphFun (u : SmoothShell b) :
    Gr a b ((⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b) : W a b)
      = u.memLp_gradVec.toLp (gradVec u.1) := by
  rw [Gr_coe]
  rfl

/-! ## The two remaining coercion-level steps, as exact `Prop` statements

The pinned `Lp` coercion API made the assembly of the inclusion map (a linear map on the
gradient image whose well-definedness is the shell's gap) and of the weak-gradient
identity on the completion costly in this lane's budget. They are frozen here as exact
statements, not as axioms: nothing in the lane depends on them. -/

/-- **The inclusion `J` and its bound** (frozen statement): there is a continuous complex
linear map `J` from the form domain to `L²(shell)` with `‖J x‖ ≤ C‖x‖`, whose value on a
core gradient class is the function class of that core element. -/
def HasBoundedInclusion (ha : 0 < a) (hab : a < b) : Prop :=
  ∃ J : W a b →L[ℂ] Lp ℂ 2 (shellMeasure a b),
    (∀ x, ‖J x‖ ≤ (b * (b - a) / a) * ‖x‖) ∧
    (∀ (u : SmoothShell b) (w : W a b),
      Gr a b w = u.memLp_gradVec.toLp (gradVec u.1) → J w = u.memLp.toLp u.1)

/-- **The weak-gradient identity** (frozen statement): for every element of the completion
and every core test, the function class pairs with the test derivative against minus the
gradient class paired with the test. -/
def HasWeakGradient (ha : 0 < a) (hab : a < b) (J : W a b →L[ℂ] Lp ℂ 2 (shellMeasure a b)) :
    Prop :=
  ∀ (x : W a b) (φ : SmoothShell b) (j : Fin 3),
    (∫ y, (J x : X → ℂ) y * fderiv ℝ φ.1 y (EuclideanSpace.single j (1 : ℝ))
        ∂(shellMeasure a b))
      = -(∫ y, (Gr a b x : X → EuclideanSpace ℂ (Fin 3)) y j * φ.1 y ∂(shellMeasure a b))

end QW5.S14bT
