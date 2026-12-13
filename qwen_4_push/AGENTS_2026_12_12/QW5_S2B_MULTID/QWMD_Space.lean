import Mathlib.Analysis.Normed.Lp.WithLp
import Mathlib.Analysis.Normed.Module.Completion
import Mathlib.Topology.Algebra.LinearMapCompletion
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension
import Mathlib.Analysis.Calculus.Gradient.Basic
import Mathlib.MeasureTheory.Measure.Haar.Basic
import Mathlib.MeasureTheory.Measure.SeparableMeasure

/-!
# QW5_S2B_MULTID — the admissible space over a domain `Omega` in a finite-dimensional space

This is the multi-dimensional port of `QW5S2B_Space` (the record's `S2b` floor, proved on an
interval only). The domain is an arbitrary set `Omega` of a finite-dimensional real inner product
space `E`; `d := finrank R E` is the dimension. The record's interval is `E = R`,
`Omega = Ioo a b`; the ball and the cube are `Omega = Metric.ball c r` and `Omega = box d L`.

`SmoothCC Omega` is `C_c^inf(Omega)` as a subtype of `E -> R`. The graph map
`u |-> (u, grd u)` lands in `WithLp 2 (L^2(muOmega;R) x L^2(muOmega;E))`, whose norm is the graph
norm `sqrt(int ||u||^2 + int ||grd u||^2)` exactly (`WithLp.prod_norm_eq_add` at `p = 2`).

`H Omega := UniformSpace.Completion (GraphSpace Omega)` is the frozen admissible space. Every
statement below is proved for every `E` and every `Omega`; nothing here uses dimension 1.
-/

noncomputable section

open MeasureTheory
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- The frozen domain measure: `volume` restricted to `Omega`. -/
abbrev μΩ (Ω : Set E) : Measure E := volume.restrict Ω

/-- The ambient graph space `WithLp 2 (L^2(Omega;R) x L^2(Omega;E))`. -/
abbrev Ambient (Ω : Set E) := WithLp 2 (Lp ℝ 2 (μΩ Ω) × Lp E 2 (μΩ Ω))

/-- The lane's gradient: the Riesz dual of the Frechet derivative. At `E = R` it is `deriv`
(`grd_eq_deriv`). -/
def grd (u : E → ℝ) (x : E) : E := (InnerProductSpace.toDual ℝ E).symm (fderiv ℝ u x)

theorem grd_def (u : E → ℝ) (x : E) :
    grd u x = (InnerProductSpace.toDual ℝ E).symm (fderiv ℝ u x) := rfl

theorem grd_eq_gradient (u : E → ℝ) : grd u = gradient u := rfl

/-- At `E = R` the lane's gradient is the record's `deriv`. -/
theorem grd_eq_deriv (g : ℝ → ℝ) (y : ℝ) : grd g y = deriv g y :=
  gradient_eq_deriv'

theorem norm_grd (u : E → ℝ) (x : E) : ‖grd u x‖ = ‖fderiv ℝ u x‖ := by
  rw [grd_def, LinearIsometryEquiv.norm_map]

theorem grd_add {u v : E → ℝ} {x : E} (hu : DifferentiableAt ℝ u x) (hv : DifferentiableAt ℝ v x) :
    grd (fun y => u y + v y) x = grd u x + grd v x := by
  have h1 : HasFDerivAt (fun y => u y + v y) (fderiv ℝ u x + fderiv ℝ v x) x :=
    hu.hasFDerivAt.add hv.hasFDerivAt
  rw [grd_def, h1.fderiv, map_add]
  rfl

theorem grd_const_mul {u : E → ℝ} {x : E} (c : ℝ) (hu : DifferentiableAt ℝ u x) :
    grd (fun y => c * u y) x = c • grd u x := by
  have h1 : HasFDerivAt (fun y => c * u y) (c • fderiv ℝ u x) x := hu.hasFDerivAt.const_mul c
  rw [grd_def, h1.fderiv, map_smul]
  rfl

theorem grd_fun_zero_apply (x : E) : grd (fun _ : E => (0 : ℝ)) x = 0 := by
  have h1 : HasFDerivAt (fun _ : E => (0 : ℝ)) (0 : E →L[ℝ] ℝ) x := hasFDerivAt_const 0 x
  rw [grd_def, h1.fderiv]
  simp

theorem grd_fun_zero : grd (fun _ : E => (0 : ℝ)) = fun _ => 0 :=
  funext grd_fun_zero_apply

/-- `C_c^inf(Omega)`, as a subtype of real functions. -/
abbrev SmoothCC (Ω : Set E) :=
  Subtype (fun u : E → ℝ => ContDiff ℝ (⊤ : ℕ∞) u ∧ HasCompactSupport u ∧ tsupport u ⊆ Ω)

variable {Ω : Set E}

theorem SmoothCC.contDiff (u : SmoothCC Ω) : ContDiff ℝ (⊤ : ℕ∞) u.1 := u.2.1

theorem SmoothCC.hasCompactSupport (u : SmoothCC Ω) : HasCompactSupport u.1 := u.2.2.1

theorem SmoothCC.tsupport_subset (u : SmoothCC Ω) : tsupport u.1 ⊆ Ω := u.2.2.2

theorem SmoothCC.differentiableAt (u : SmoothCC Ω) (x : E) : DifferentiableAt ℝ u.1 x :=
  u.contDiff.differentiable (by simp) x

theorem SmoothCC.continuous (u : SmoothCC Ω) : Continuous u.1 :=
  u.contDiff.continuous

theorem SmoothCC.continuous_fderiv (u : SmoothCC Ω) : Continuous (fderiv ℝ u.1) :=
  u.contDiff.continuous_fderiv (by simp)

theorem SmoothCC.continuous_grd (u : SmoothCC Ω) : Continuous (grd u.1) :=
  (InnerProductSpace.toDual ℝ E).symm.continuous.comp u.continuous_fderiv

theorem SmoothCC.hasCompactSupport_fderiv (u : SmoothCC Ω) : HasCompactSupport (fderiv ℝ u.1) :=
  HasCompactSupport.fderiv (𝕜 := ℝ) u.hasCompactSupport

theorem SmoothCC.hasCompactSupport_grd (u : SmoothCC Ω) : HasCompactSupport (grd u.1) :=
  HasCompactSupport.comp_left u.hasCompactSupport_fderiv (g := fun L : E →L[ℝ] ℝ =>
    (InnerProductSpace.toDual ℝ E).symm L) (by simp)

theorem SmoothCC.memLp_volume (u : SmoothCC Ω) : MemLp u.1 2 (volume : Measure E) :=
  u.continuous.memLp_of_hasCompactSupport (p := 2) u.hasCompactSupport

theorem SmoothCC.memLp_grd_volume (u : SmoothCC Ω) : MemLp (grd u.1) 2 (volume : Measure E) :=
  u.continuous_grd.memLp_of_hasCompactSupport (p := 2) u.hasCompactSupport_grd

theorem SmoothCC.memLp (u : SmoothCC Ω) : MemLp u.1 2 (μΩ Ω) :=
  u.memLp_volume.restrict _

theorem SmoothCC.memLp_grd (u : SmoothCC Ω) : MemLp (grd u.1) 2 (μΩ Ω) :=
  u.memLp_grd_volume.restrict _

theorem toLp_add' {μ : Measure E} {f g : E → ℝ} (hf : MemLp f 2 μ)
    (hg : MemLp g 2 μ) (hfg : MemLp (f + g) 2 μ) :
    hfg.toLp (f + g) = hf.toLp f + hg.toLp g := by
  simpa using MemLp.toLp_add hf hg

theorem toLp_add_vec {μ : Measure E} {f g : E → E} (hf : MemLp f 2 μ)
    (hg : MemLp g 2 μ) (hfg : MemLp (f + g) 2 μ) :
    hfg.toLp (f + g) = hf.toLp f + hg.toLp g := by
  simpa using MemLp.toLp_add hf hg

theorem toLp_smul' {μ : Measure E} (c : ℝ) {f : E → ℝ} (hf : MemLp f 2 μ)
    (hcf : MemLp (fun x => c * f x) 2 μ) :
    hcf.toLp (fun x => c * f x) = c • hf.toLp f := by
  apply Lp.ext
  filter_upwards [MemLp.coeFn_toLp hcf, Lp.coeFn_smul c (hf.toLp f),
    MemLp.coeFn_toLp hf] with x h1 h2 h3
  rw [h1, h2, ← h3]
  rfl

theorem toLp_smul_vec {μ : Measure E} (c : ℝ) {f : E → E} (hf : MemLp f 2 μ)
    (hcf : MemLp (fun x => c • f x) 2 μ) :
    hcf.toLp (fun x => c • f x) = c • hf.toLp f := by
  apply Lp.ext
  filter_upwards [MemLp.coeFn_toLp hcf, Lp.coeFn_smul c (hf.toLp f),
    MemLp.coeFn_toLp hf] with x h1 h2 h3
  rw [h1, h2, ← h3]
  rfl

/-- `||f||^2 = integral ||f||^2` for an `L^2` element with values in a real inner product space. -/
theorem lp_norm_sq {μ : Measure E} {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (f : Lp F 2 μ) : ‖f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 ∂μ := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  exact integral_congr_ae (Filter.Eventually.of_forall fun x => real_inner_self_eq_norm_sq ..)

/-- The graph map `u |-> (u, grd u)`. -/
def graphFun (u : SmoothCC Ω) : Ambient Ω :=
  WithLp.toLp 2 (u.memLp.toLp u.1, u.memLp_grd.toLp (grd u.1))

theorem graphFun_fst (u : SmoothCC Ω) : WithLp.fst (graphFun u) = u.memLp.toLp u.1 := rfl

theorem graphFun_snd (u : SmoothCC Ω) :
    WithLp.snd (graphFun u) = u.memLp_grd.toLp (grd u.1) := rfl

/-- The graph projections as continuous linear maps. -/
def fstL (Ω : Set E) : Ambient Ω →L[ℝ] Lp ℝ 2 (μΩ Ω) := WithLp.fstL 2 ℝ _ _

def sndL (Ω : Set E) : Ambient Ω →L[ℝ] Lp E 2 (μΩ Ω) := WithLp.sndL 2 ℝ _ _

theorem fstL_apply (x : Ambient Ω) : fstL Ω x = WithLp.fst x := rfl
theorem sndL_apply (x : Ambient Ω) : sndL Ω x = WithLp.snd x := rfl

/-! ## The graph image is a submodule -/

/-- The zero test function. -/
def ccZero : SmoothCC Ω :=
  ⟨0, contDiff_const, HasCompactSupport.zero, by
    rw [tsupport_zero]
    exact Set.empty_subset _⟩

/-- Sum of two test functions. -/
def ccAdd (u v : SmoothCC Ω) : SmoothCC Ω :=
  ⟨u.1 + v.1, u.contDiff.add v.contDiff, u.hasCompactSupport.add v.hasCompactSupport, by
    refine (tsupport_add u.1 v.1).trans ?_
    exact Set.union_subset u.tsupport_subset v.tsupport_subset⟩

/-- Real multiple of a test function. -/
def ccSmul (c : ℝ) (u : SmoothCC Ω) : SmoothCC Ω :=
  ⟨fun x => c * u.1 x, u.contDiff.const_smul c,
    HasCompactSupport.smul_left (f := fun _ : E => c) (f' := u.1) u.hasCompactSupport,
    by
      refine (tsupport_smul_subset_right (fun _ : E => c) u.1).trans u.tsupport_subset⟩

/-- An `L^2` element that vanishes a.e. is zero. -/
theorem toLp_eq_zero_of_ae_zero {μ : Measure E} {F : Type*} [NormedAddCommGroup F]
    {f : E → F} (h : f =ᵐ[μ] 0) (hf : MemLp f 2 μ) : hf.toLp f = 0 := by
  apply Lp.ext
  filter_upwards [MemLp.coeFn_toLp hf, h, Lp.coeFn_zero (E := F) (p := 2) (μ := μ)]
    with x h1 h2 h3
  rw [h1, h2, h3]

theorem graphFun_zero : graphFun (ccZero (Ω := Ω)) = 0 := by
  apply WithLp.ofLp_injective 2
  have h : WithLp.ofLp (graphFun (ccZero (Ω := Ω)))
      = (MemLp.toLp (ccZero (Ω := Ω)).1 (ccZero (Ω := Ω)).memLp,
         MemLp.toLp (grd (ccZero (Ω := Ω)).1) (ccZero (Ω := Ω)).memLp_grd) := rfl
  rw [h]
  rw [WithLp.ofLp_zero]
  refine Prod.ext ?_ ?_
  · exact toLp_eq_zero_of_ae_zero (μ := μΩ Ω) (F := ℝ) (f := (ccZero (Ω := Ω)).1)
      (Filter.Eventually.of_forall fun x => rfl) (ccZero (Ω := Ω)).memLp
  · exact toLp_eq_zero_of_ae_zero (μ := μΩ Ω) (f := grd (ccZero (Ω := Ω)).1)
      (Filter.Eventually.of_forall fun x => grd_fun_zero_apply x) (ccZero (Ω := Ω)).memLp_grd

theorem graphFun_add (u v : SmoothCC Ω) : graphFun (ccAdd u v) = graphFun u + graphFun v := by
  apply WithLp.ofLp_injective 2
  refine Prod.ext ?_ ?_
  · exact toLp_add' u.memLp v.memLp (u.memLp.add v.memLp)
  · have hmem : MemLp (grd u.1 + grd v.1) 2 (μΩ Ω) := u.memLp_grd.add v.memLp_grd
    have hae : grd (u.1 + v.1) =ᵐ[μΩ Ω] (grd u.1 + grd v.1) := by
      filter_upwards with x
      exact grd_add (u.differentiableAt x) (v.differentiableAt x)
    calc MemLp.toLp (grd (u.1 + v.1)) (ccAdd u v).memLp_grd
        = MemLp.toLp (grd u.1 + grd v.1) hmem := MemLp.toLp_congr _ _ hae
      _ = MemLp.toLp (grd u.1) u.memLp_grd + MemLp.toLp (grd v.1) v.memLp_grd :=
          toLp_add_vec u.memLp_grd v.memLp_grd hmem

theorem graphFun_smul (c : ℝ) (u : SmoothCC Ω) : graphFun (ccSmul c u) = c • graphFun u := by
  apply WithLp.ofLp_injective 2
  refine Prod.ext ?_ ?_
  · exact toLp_smul' c u.memLp (ccSmul c u).memLp
  · have hmem : MemLp (fun x => c • grd u.1 x) 2 (μΩ Ω) := u.memLp_grd.const_smul c
    have hae : grd (fun y => c * u.1 y) =ᵐ[μΩ Ω] (fun x => c • grd u.1 x) := by
      filter_upwards with x
      exact grd_const_mul c (u.differentiableAt x)
    calc MemLp.toLp (grd fun y => c * u.1 y) (ccSmul c u).memLp_grd
        = MemLp.toLp (fun x => c • grd u.1 x) hmem := MemLp.toLp_congr _ _ hae
      _ = c • MemLp.toLp (grd u.1) u.memLp_grd := toLp_smul_vec c u.memLp_grd hmem

/-- The graph image as a submodule of the ambient space. -/
def ccSubmodule (Ω : Set E) : Submodule ℝ (Ambient Ω) where
  carrier := Set.range (graphFun (Ω := Ω))
  zero_mem' := ⟨ccZero, graphFun_zero⟩
  add_mem' := by
    rintro _ _ ⟨u, rfl⟩ ⟨v, rfl⟩
    exact ⟨ccAdd u v, graphFun_add u v⟩
  smul_mem' := by
    rintro c _ ⟨u, rfl⟩
    exact ⟨ccSmul c u, graphFun_smul c u⟩

/-- The graph space: the span of the graph image (equal to the image itself). -/
def GraphSpace (Ω : Set E) : Submodule ℝ (Ambient Ω) :=
  Submodule.span ℝ (Set.range (graphFun (Ω := Ω)))

theorem range_graphFun_eq (Ω : Set E) :
    Set.range (graphFun (Ω := Ω)) = (ccSubmodule Ω : Set (Ambient Ω)) := rfl

theorem graphSpace_eq (Ω : Set E) : GraphSpace Ω = ccSubmodule Ω := by
  rw [GraphSpace, range_graphFun_eq]
  exact Submodule.span_eq _

theorem graphFun_mem (u : SmoothCC Ω) : graphFun u ∈ GraphSpace Ω :=
  Submodule.subset_span ⟨u, rfl⟩

/-! ## The admissible space -/

/-- The frozen admissible space: the completion of the graph space. -/
abbrev H (Ω : Set E) := UniformSpace.Completion (GraphSpace Ω)

/-- The inclusion of the graph space into the completion. -/
def toH (Ω : Set E) : GraphSpace Ω →L[ℝ] H Ω := UniformSpace.Completion.toComplL

theorem toH_apply (v : GraphSpace Ω) : toH Ω v = (v : H Ω) := rfl

theorem denseRange_toH (Ω : Set E) : DenseRange (toH Ω) :=
  UniformSpace.Completion.denseRange_coe

/-- The inclusion of the completion into the ambient space, extended from `subtypeL`. -/
def emb (Ω : Set E) : H Ω →L[ℝ] Ambient Ω :=
  (Submodule.subtypeL (GraphSpace Ω)).fromCompletion

theorem emb_coe (v : GraphSpace Ω) : emb Ω (v : H Ω) = v :=
  ContinuousLinearMap.fromCompletion_apply_coe _ _

/-- **The completion carries the graph norm**: `emb` is an isometry. -/
theorem emb_norm (x : H Ω) : ‖emb Ω x‖ = ‖x‖ := by
  have key : ∀ y : H Ω, ‖emb Ω y‖ = ‖y‖ := by
    intro y
    induction y using UniformSpace.Completion.induction_on with
    | hp => exact isClosed_eq (continuous_norm.comp (emb Ω).continuous) continuous_norm
    | ih v => simp [emb_coe]
  exact key x

/-- The `L^2` component on the admissible space. -/
def incl (Ω : Set E) : H Ω →L[ℝ] Lp ℝ 2 (μΩ Ω) := (fstL Ω).comp (emb Ω)

/-- The gradient component on the admissible space. -/
def grad (Ω : Set E) : H Ω →L[ℝ] Lp E 2 (μΩ Ω) := (sndL Ω).comp (emb Ω)

theorem incl_apply (x : H Ω) : incl Ω x = WithLp.fst (emb Ω x) := rfl
theorem grad_apply (x : H Ω) : grad Ω x = WithLp.snd (emb Ω x) := rfl

theorem incl_coe (v : GraphSpace Ω) : incl Ω (v : H Ω) = WithLp.fst (v : Ambient Ω) := by
  rw [incl_apply, emb_coe]

theorem grad_coe (v : GraphSpace Ω) : grad Ω (v : H Ω) = WithLp.snd (v : Ambient Ω) := by
  rw [grad_apply, emb_coe]

theorem grad_graphFun (u : SmoothCC Ω) :
    grad Ω ((⟨graphFun u, graphFun_mem u⟩ : GraphSpace Ω) : H Ω) =
      u.memLp_grd.toLp (grd u.1) := by
  rw [grad_coe]
  exact graphFun_snd u

theorem incl_graphFun (u : SmoothCC Ω) :
    incl Ω ((⟨graphFun u, graphFun_mem u⟩ : GraphSpace Ω) : H Ω) =
      u.memLp.toLp u.1 := by
  rw [incl_coe]
  exact graphFun_fst u

/-- **The graph-norm decomposition on the completion**: `||x||^2 = ||incl x||^2 + ||grad x||^2`. -/
theorem norm_sq_decomp (x : H Ω) : ‖x‖ ^ 2 = ‖incl Ω x‖ ^ 2 + ‖grad Ω x‖ ^ 2 := by
  have h1 : ‖emb Ω x‖ =
      Real.sqrt (‖WithLp.fst (emb Ω x)‖ ^ 2 + ‖WithLp.snd (emb Ω x)‖ ^ 2) := by
    rw [WithLp.prod_norm_eq_add (by norm_num)]
    simp [one_div, Real.sqrt_eq_rpow]
  rw [← emb_norm x, h1, incl_apply, grad_apply, Real.sq_sqrt (by positivity)]

/-- The graph-norm of a test function, as realized in `H`. -/
theorem norm_graphFun (u : SmoothCC Ω) :
    ‖((⟨graphFun u, graphFun_mem u⟩ : GraphSpace Ω) : H Ω)‖ ^ 2 =
      (∫ x, u.1 x ^ 2 ∂(μΩ Ω)) + (∫ x, ‖grd u.1 x‖ ^ 2 ∂(μΩ Ω)) := by
  have h1 : ‖((⟨graphFun u, graphFun_mem u⟩ : GraphSpace Ω) : H Ω)‖ = ‖graphFun u‖ := by
    simpa using Submodule.norm_coe (⟨graphFun u, graphFun_mem u⟩ : GraphSpace Ω)
  rw [h1]
  have h2 : ‖graphFun u‖ =
      Real.sqrt (‖u.memLp.toLp u.1‖ ^ 2 + ‖u.memLp_grd.toLp (grd u.1)‖ ^ 2) := by
    rw [graphFun, WithLp.prod_norm_eq_add (by norm_num)]
    simp [one_div, Real.sqrt_eq_rpow]
  rw [h2, Real.sq_sqrt (by positivity)]
  congr 1
  · rw [lp_norm_sq]
    exact integral_congr_ae (by
      filter_upwards [MemLp.coeFn_toLp u.memLp] with x hx
      rw [hx, Real.norm_eq_abs, sq_abs])
  · rw [lp_norm_sq]
    exact integral_congr_ae (by
      filter_upwards [MemLp.coeFn_toLp u.memLp_grd] with x hx
      rw [hx])

/-! ## Dense embedding -/

theorem dense_range_graphFun (Ω : Set E) :
    DenseRange fun u : SmoothCC Ω =>
      ((⟨graphFun u, graphFun_mem u⟩ : GraphSpace Ω) : H Ω) := by
  have himg : Set.range (fun u : SmoothCC Ω =>
      ((⟨graphFun u, graphFun_mem u⟩ : GraphSpace Ω) : H Ω))
      = Set.range (toH Ω) := by
    apply Set.Subset.antisymm
    · rintro _ ⟨u, rfl⟩
      exact ⟨_, rfl⟩
    · rintro _ ⟨v, rfl⟩
      have hv : (v : Ambient Ω) ∈ ccSubmodule Ω := by
        rw [← graphSpace_eq]
        exact v.2
      obtain ⟨u, hu⟩ := hv
      refine ⟨u, ?_⟩
      show toH Ω ⟨graphFun u, graphFun_mem u⟩ = toH Ω v
      rw [toH_apply, toH_apply]
      exact congrArg (fun w : GraphSpace Ω => (w : H Ω)) (Subtype.ext hu)
  rw [denseRange_iff_closure_range, himg]
  exact (denseRange_iff_closure_range).mp (denseRange_toH Ω)

/-- **Universal property, linear form.** Every continuous linear map out of the graph space
extends uniquely to the admissible space. -/
theorem universal_property_linear {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    [CompleteSpace F] (f : GraphSpace Ω →L[ℝ] F) (g : H Ω →L[ℝ] F)
    (h : ∀ v, f v = g (v : H Ω)) : f.fromCompletion = g :=
  ContinuousLinearMap.fromCompletion_unique f g h

/-- **Universal property, uniform form.** Every uniformly continuous map out of the graph
space into a complete Hausdorff space extends uniquely. -/
theorem universal_property_uniform {Y : Type*} [UniformSpace Y] [CompleteSpace Y] [T0Space Y]
    {f : GraphSpace Ω → Y} (hf : UniformContinuous f) {g : H Ω → Y}
    (hg : UniformContinuous g) (h : ∀ v, f v = g (v : H Ω)) :
    UniformSpace.Completion.extension f = g :=
  UniformSpace.Completion.extension_unique hf hg h

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
