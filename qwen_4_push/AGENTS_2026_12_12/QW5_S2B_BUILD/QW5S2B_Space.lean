import Mathlib.Analysis.Normed.Lp.WithLp
import Mathlib.Analysis.Normed.Module.Completion
import Mathlib.Topology.Algebra.LinearMapCompletion
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension

/-!
# QW5_S2B_BUILD — the admissible space: completion of `C_c^inf((a,b))` under the graph norm

`SmoothCC a b` is `C_c^inf((a,b))` as a subtype of `R -> R` (no vector-space structure is
assumed on it). `graphFun u = (u, deriv u)` lands in `WithLp 2 (L^2 x L^2)`, whose norm is the
graph norm `sqrt(int |u'|^2 + int u^2)` exactly (`WithLp.prod_norm_eq_add` at `p = 2`).

`GraphSpace a b` is the `R`-span of the graph image; the graph image is *itself* a submodule
(`ccSubmodule`, proved from pointwise additivity of `graphFun`), so the span is the image and
`C_c^inf` is dense in the completion by `Completion.denseRange_coe`.

`H a b := UniformSpace.Completion (GraphSpace a b)` is the frozen admissible space.
-/

noncomputable section

open MeasureTheory
open scoped ContDiff

namespace QW5.S2bBuild

/-- The frozen domain measure `volume` restricted to `(a,b)`: the graph norm is the integral
over `Omega = (a,b)`. -/
abbrev μΩ (a b : ℝ) : Measure ℝ := volume.restrict (Set.Ioo a b)

/-- The ambient graph space `WithLp 2 (L^2(Omega) x L^2(Omega))`, whose norm is
`sqrt(‖u‖^2 + ‖g‖^2)` over `Omega`. -/
abbrev Ambient (a b : ℝ) : Type :=
  WithLp 2 (Lp ℝ 2 (μΩ a b) × Lp ℝ 2 (μΩ a b))

/-- `C_c^inf((a,b))`, as a subtype of real functions. -/
abbrev SmoothCC (a b : ℝ) : Type :=
  Subtype (fun u : ℝ → ℝ => ContDiff ℝ ∞ u ∧ HasCompactSupport u ∧ tsupport u ⊆ Set.Ioo a b)

variable {a b : ℝ}

theorem SmoothCC.contDiff (u : SmoothCC a b) : ContDiff ℝ ∞ u.1 := u.2.1
theorem SmoothCC.hasCompactSupport (u : SmoothCC a b) : HasCompactSupport u.1 := u.2.2.1
theorem SmoothCC.tsupport_subset (u : SmoothCC a b) : tsupport u.1 ⊆ Set.Ioo a b := u.2.2.2

theorem SmoothCC.memLp_volume (u : SmoothCC a b) : MemLp u.1 2 (volume : Measure ℝ) :=
  u.contDiff.continuous.memLp_of_hasCompactSupport (p := 2) u.hasCompactSupport

theorem SmoothCC.memLp_deriv_volume (u : SmoothCC a b) :
    MemLp (deriv u.1) 2 (volume : Measure ℝ) :=
  (u.contDiff.continuous_deriv (by simp)).memLp_of_hasCompactSupport (p := 2)
    u.hasCompactSupport.deriv

theorem SmoothCC.memLp (u : SmoothCC a b) : MemLp u.1 2 (μΩ a b) :=
  u.memLp_volume.restrict _

theorem SmoothCC.memLp_deriv (u : SmoothCC a b) : MemLp (deriv u.1) 2 (μΩ a b) :=
  u.memLp_deriv_volume.restrict _

theorem toLp_add' {μ : Measure ℝ} {f g : ℝ → ℝ} (hf : MemLp f 2 μ)
    (hg : MemLp g 2 μ) (hfg : MemLp (f + g) 2 μ) :
    hfg.toLp (f + g) = hf.toLp f + hg.toLp g := by
  simpa using MemLp.toLp_add hf hg

theorem toLp_smul' {μ : Measure ℝ} (c : ℝ) {f : ℝ → ℝ} (hf : MemLp f 2 μ)
    (hcf : MemLp (fun x => c * f x) 2 μ) :
    hcf.toLp (fun x => c * f x) = c • hf.toLp f := by
  apply Lp.ext
  filter_upwards [MemLp.coeFn_toLp hcf, Lp.coeFn_smul c (hf.toLp f),
    MemLp.coeFn_toLp hf] with x h1 h2 h3
  rw [h1, h2, ← h3]
  rfl

/-- `||f||^2 = integral ||f||^2` for a real `L^2` element. -/
theorem lp_norm_sq {μ : Measure ℝ} (f : Lp ℝ 2 μ) : ‖f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 ∂μ := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  exact integral_congr_ae (by
    filter_upwards with x
    rw [Real.inner_apply, Real.norm_eq_abs, sq_abs]
    ring)

/-- The graph map `u |-> (u, u')`. -/
def graphFun (u : SmoothCC a b) : Ambient a b :=
  WithLp.toLp 2 (u.memLp.toLp u.1, u.memLp_deriv.toLp (deriv u.1))

theorem graphFun_fst (u : SmoothCC a b) : WithLp.fst (graphFun u) = u.memLp.toLp u.1 := rfl

theorem graphFun_snd (u : SmoothCC a b) :
    WithLp.snd (graphFun u) = u.memLp_deriv.toLp (deriv u.1) := rfl

/-- The graph projections as continuous linear maps. -/
def fstL (a b : ℝ) : Ambient a b →L[ℝ] Lp ℝ 2 (μΩ a b) := WithLp.fstL 2 ℝ _ _

def sndL (a b : ℝ) : Ambient a b →L[ℝ] Lp ℝ 2 (μΩ a b) := WithLp.sndL 2 ℝ _ _

theorem fstL_apply (x : Ambient a b) : fstL a b x = WithLp.fst x := rfl
theorem sndL_apply (x : Ambient a b) : sndL a b x = WithLp.snd x := rfl

/-! ## The graph image is a submodule -/

/-- The zero test function. -/
def ccZero : SmoothCC a b :=
  ⟨0, contDiff_const, HasCompactSupport.zero, by
    rw [tsupport_zero]
    exact Set.empty_subset _⟩

/-- Sum of two test functions. -/
def ccAdd (u v : SmoothCC a b) : SmoothCC a b :=
  ⟨u.1 + v.1, u.contDiff.add v.contDiff, u.hasCompactSupport.add v.hasCompactSupport, by
    refine (tsupport_add u.1 v.1).trans ?_
    exact Set.union_subset u.tsupport_subset v.tsupport_subset⟩

/-- Real multiple of a test function. -/
def ccSmul (c : ℝ) (u : SmoothCC a b) : SmoothCC a b :=
  ⟨fun x => c * u.1 x, u.contDiff.const_smul c,
    HasCompactSupport.smul_left (f := fun _ : ℝ => c) (f' := u.1) u.hasCompactSupport,
    by
      refine (tsupport_smul_subset_right (fun _ : ℝ => c) u.1).trans u.tsupport_subset⟩

theorem graphFun_zero : graphFun (ccZero (a := a) (b := b)) = 0 := by
  apply WithLp.ofLp_injective 2
  simp [graphFun, ccZero]

theorem graphFun_add (u v : SmoothCC a b) : graphFun (ccAdd u v) = graphFun u + graphFun v := by
  apply WithLp.ofLp_injective 2
  refine Prod.ext ?_ ?_
  · exact toLp_add' u.memLp v.memLp (u.memLp.add v.memLp)
  · have hmem : MemLp (deriv u.1 + deriv v.1) 2 (μΩ a b) :=
      u.memLp_deriv.add v.memLp_deriv
    have hae : deriv (u.1 + v.1) =ᵐ[μΩ a b] (deriv u.1 + deriv v.1) := by
      filter_upwards with x
      exact deriv_add (u.contDiff.differentiable (by simp) x)
        (v.contDiff.differentiable (by simp) x)
    calc MemLp.toLp (deriv (u.1 + v.1)) (ccAdd u v).memLp_deriv
        = MemLp.toLp (deriv u.1 + deriv v.1) hmem := MemLp.toLp_congr _ _ hae
      _ = MemLp.toLp (deriv u.1) u.memLp_deriv + MemLp.toLp (deriv v.1) v.memLp_deriv :=
          toLp_add' u.memLp_deriv v.memLp_deriv hmem

theorem graphFun_smul (c : ℝ) (u : SmoothCC a b) : graphFun (ccSmul c u) = c • graphFun u := by
  apply WithLp.ofLp_injective 2
  refine Prod.ext ?_ ?_
  · exact toLp_smul' c u.memLp (ccSmul c u).memLp
  · have hmem : MemLp (fun x => c * deriv u.1 x) 2 (μΩ a b) :=
      u.memLp_deriv.const_mul c
    have hae : deriv (fun x => c * u.1 x) =ᵐ[μΩ a b] (fun x => c * deriv u.1 x) := by
      filter_upwards with x
      exact deriv_const_mul c ((u.contDiff.differentiable (by simp)) x)
    calc MemLp.toLp (deriv fun x => c * u.1 x) (ccSmul c u).memLp_deriv
        = MemLp.toLp (fun x => c * deriv u.1 x) hmem := MemLp.toLp_congr _ _ hae
      _ = c • MemLp.toLp (deriv u.1) u.memLp_deriv := toLp_smul' c u.memLp_deriv hmem

/-- The graph image as a submodule of the ambient space. -/
def ccSubmodule (a b : ℝ) : Submodule ℝ (Ambient a b) where
  carrier := Set.range (graphFun (a := a) (b := b))
  zero_mem' := ⟨ccZero, graphFun_zero⟩
  add_mem' := by
    rintro _ _ ⟨u, rfl⟩ ⟨v, rfl⟩
    exact ⟨ccAdd u v, graphFun_add u v⟩
  smul_mem' := by
    rintro c _ ⟨u, rfl⟩
    exact ⟨ccSmul c u, graphFun_smul c u⟩

/-- The graph space: the span of the graph image (equal to the image itself). -/
def GraphSpace (a b : ℝ) : Submodule ℝ (Ambient a b) :=
  Submodule.span ℝ (Set.range (graphFun (a := a) (b := b)))

theorem range_graphFun_eq (a b : ℝ) :
    Set.range (graphFun (a := a) (b := b)) = (ccSubmodule a b : Set (Ambient a b)) :=
  rfl

theorem graphSpace_eq (a b : ℝ) : GraphSpace a b = ccSubmodule a b := by
  rw [GraphSpace, range_graphFun_eq]
  exact Submodule.span_eq _

theorem graphFun_mem (u : SmoothCC a b) : graphFun u ∈ GraphSpace a b :=
  Submodule.subset_span ⟨u, rfl⟩

/-! ## The admissible space -/

/-- The frozen admissible space: the completion of the graph space. -/
abbrev H (a b : ℝ) : Type := UniformSpace.Completion (GraphSpace a b)

/-- The inclusion of the graph space into the completion. -/
def toH (a b : ℝ) : GraphSpace a b →L[ℝ] H a b :=
  UniformSpace.Completion.toComplL

theorem toH_apply (v : GraphSpace a b) : toH a b v = (v : H a b) := rfl

theorem denseRange_toH (a b : ℝ) : DenseRange (toH a b) :=
  UniformSpace.Completion.denseRange_coe

/-- The inclusion of the completion into the ambient space, extended from `subtypeL`. -/
def emb (a b : ℝ) : H a b →L[ℝ] Ambient a b :=
  (Submodule.subtypeL (GraphSpace a b)).fromCompletion

theorem emb_coe (v : GraphSpace a b) : emb a b (v : H a b) = v :=
  ContinuousLinearMap.fromCompletion_apply_coe _ _

/-- **The completion carries the graph norm**: `emb` is an isometry. -/
theorem emb_norm (x : H a b) : ‖emb a b x‖ = ‖x‖ := by
  have key : ∀ y : H a b, ‖emb a b y‖ = ‖y‖ := by
    intro y
    induction y using UniformSpace.Completion.induction_on with
    | hp => exact isClosed_eq (continuous_norm.comp (emb a b).continuous) continuous_norm
    | ih v => simp [emb_coe]
  exact key x

/-- The `L^2` component on the admissible space. -/
def incl (a b : ℝ) : H a b →L[ℝ] Lp ℝ 2 (μΩ a b) :=
  (fstL a b).comp (emb a b)

/-- The gradient component on the admissible space. -/
def grad (a b : ℝ) : H a b →L[ℝ] Lp ℝ 2 (μΩ a b) :=
  (sndL a b).comp (emb a b)

theorem incl_apply (x : H a b) : incl a b x = WithLp.fst (emb a b x) := rfl
theorem grad_apply (x : H a b) : grad a b x = WithLp.snd (emb a b x) := rfl

theorem incl_coe (v : GraphSpace a b) : incl a b (v : H a b) = WithLp.fst (v : Ambient a b) := by
  rw [incl_apply, emb_coe]

theorem grad_coe (v : GraphSpace a b) : grad a b (v : H a b) = WithLp.snd (v : Ambient a b) := by
  rw [grad_apply, emb_coe]

theorem grad_graphFun (u : SmoothCC a b) :
    grad a b ((⟨graphFun u, graphFun_mem u⟩ : GraphSpace a b) : H a b) =
      u.memLp_deriv.toLp (deriv u.1) := by
  rw [grad_coe]
  exact graphFun_snd u

theorem incl_graphFun (u : SmoothCC a b) :
    incl a b ((⟨graphFun u, graphFun_mem u⟩ : GraphSpace a b) : H a b) =
      u.memLp.toLp u.1 := by
  rw [incl_coe]
  exact graphFun_fst u

/-- **The graph-norm decomposition on the completion**:
`‖x‖^2 = ‖incl x‖^2 + ‖grad x‖^2`. -/
theorem norm_sq_decomp (x : H a b) : ‖x‖ ^ 2 = ‖incl a b x‖ ^ 2 + ‖grad a b x‖ ^ 2 := by
  have h1 : ‖emb a b x‖ =
      Real.sqrt (‖WithLp.fst (emb a b x)‖ ^ 2 + ‖WithLp.snd (emb a b x)‖ ^ 2) := by
    rw [WithLp.prod_norm_eq_add (by norm_num)]
    simp [one_div, Real.sqrt_eq_rpow]
  rw [← emb_norm x, h1, incl_apply, grad_apply, Real.sq_sqrt (by positivity)]

/-- The graph-norm of a test function, as realized in `H`. -/
theorem norm_graphFun (u : SmoothCC a b) :
    ‖((⟨graphFun u, graphFun_mem u⟩ : GraphSpace a b) : H a b)‖ ^ 2 =
      (∫ x, u.1 x ^ 2 ∂(μΩ a b)) + (∫ x, deriv u.1 x ^ 2 ∂(μΩ a b)) := by
  have h1 : ‖((⟨graphFun u, graphFun_mem u⟩ : GraphSpace a b) : H a b)‖ = ‖graphFun u‖ := by
    simpa using Submodule.norm_coe (⟨graphFun u, graphFun_mem u⟩ : GraphSpace a b)
  rw [h1]
  have h2 : ‖graphFun u‖ =
      Real.sqrt (‖u.memLp.toLp u.1‖ ^ 2 + ‖u.memLp_deriv.toLp (deriv u.1)‖ ^ 2) := by
    rw [graphFun, WithLp.prod_norm_eq_add (by norm_num)]
    simp [one_div, Real.sqrt_eq_rpow]
  rw [h2, Real.sq_sqrt (by positivity)]
  congr 1
  · rw [← real_inner_self_eq_norm_sq, L2.inner_def]
    exact integral_congr_ae (by
      filter_upwards [MemLp.coeFn_toLp u.memLp] with x hx
      rw [hx]; simp)
  · rw [← real_inner_self_eq_norm_sq, L2.inner_def]
    exact integral_congr_ae (by
      filter_upwards [MemLp.coeFn_toLp u.memLp_deriv] with x hx
      rw [hx]; simp)

/-! ## Every element of the completion has a weak derivative -/

/-- Integration by parts for two test functions on the real line. -/
theorem ibp_test_volume (u v : SmoothCC a b) :
    ∫ x, v.1 x * deriv u.1 x = -∫ x, deriv v.1 x * u.1 x := by
  have huv' : Integrable (fun x => v.1 x * deriv u.1 x) :=
    (v.contDiff.continuous.mul (u.contDiff.continuous_deriv (by simp))).integrable_of_hasCompactSupport
      (v.hasCompactSupport.mul_right)
  have hu'v : Integrable (fun x => deriv v.1 x * u.1 x) :=
    ((v.contDiff.continuous_deriv (by simp)).mul u.contDiff.continuous).integrable_of_hasCompactSupport
      (v.hasCompactSupport.deriv.mul_right)
  refine MeasureTheory.integral_mul_deriv_eq_deriv_mul_of_integrable
    (u := v.1) (v := u.1) (u' := deriv v.1) (v' := deriv u.1) ?_ ?_ ?_ ?_ ?_
  · intro x _
    exact (v.contDiff.differentiable (by simp)).differentiableAt.hasDerivAt
  · intro x _
    exact (u.contDiff.differentiable (by simp)).differentiableAt.hasDerivAt
  · exact huv'
  · exact hu'v
  · exact (v.contDiff.continuous.mul u.contDiff.continuous).integrable_of_hasCompactSupport
      (v.hasCompactSupport.mul_right)

/-- Integration by parts for two test functions, against the frozen domain measure. -/
theorem ibp_test (u v : SmoothCC a b) :
    ∫ x, v.1 x * deriv u.1 x ∂(μΩ a b) = -∫ x, deriv v.1 x * u.1 x ∂(μΩ a b) := by
  have h1 : ∫ x, v.1 x * deriv u.1 x ∂(μΩ a b) = ∫ x, v.1 x * deriv u.1 x := by
    rw [show (∫ x, v.1 x * deriv u.1 x ∂(μΩ a b)) = ∫ x in Set.Ioo a b, v.1 x * deriv u.1 x
      from rfl]
    exact setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => by
      simp [image_eq_zero_of_notMem_tsupport (fun h => hx (v.tsupport_subset h))])
  have h2 : ∫ x, deriv v.1 x * u.1 x ∂(μΩ a b) = ∫ x, deriv v.1 x * u.1 x := by
    rw [show (∫ x, deriv v.1 x * u.1 x ∂(μΩ a b)) = ∫ x in Set.Ioo a b, deriv v.1 x * u.1 x
      from rfl]
    exact setIntegral_eq_integral_of_forall_compl_eq_zero (fun x hx => by
      simp [image_eq_zero_of_notMem_tsupport (fun h => hx (u.tsupport_subset h))])
  rw [h1, h2, ibp_test_volume u v]

/-- The weak-derivative functional against a test derivative, on the ambient space. -/
def weakFst (phi : SmoothCC a b) : Ambient a b →L[ℝ] ℝ :=
  (innerSL ℝ (phi.memLp_deriv.toLp (deriv phi.1))).comp (fstL a b)

/-- The weak-derivative functional against the gradient, on the ambient space. -/
def weakSnd (phi : SmoothCC a b) : Ambient a b →L[ℝ] ℝ :=
  (innerSL ℝ (phi.memLp.toLp phi.1)).comp (sndL a b)

theorem weakFst_graphFun (phi u : SmoothCC a b) :
    weakFst phi (graphFun u) = ∫ x, u.1 x * deriv phi.1 x ∂(μΩ a b) := by
  simp only [weakFst, ContinuousLinearMap.comp_apply, innerSL_apply_apply, fstL_apply,
    graphFun_fst, L2.inner_def]
  exact integral_congr_ae (by
    filter_upwards [MemLp.coeFn_toLp u.memLp, MemLp.coeFn_toLp phi.memLp_deriv] with x h1 h2
    rw [h1, h2]
    simp only [Real.inner_apply]
    ring)

theorem weakSnd_graphFun (phi u : SmoothCC a b) :
    weakSnd phi (graphFun u) = ∫ x, deriv u.1 x * phi.1 x ∂(μΩ a b) := by
  simp only [weakSnd, ContinuousLinearMap.comp_apply, innerSL_apply_apply, sndL_apply,
    graphFun_snd, L2.inner_def]
  exact integral_congr_ae (by
    filter_upwards [MemLp.coeFn_toLp u.memLp_deriv, MemLp.coeFn_toLp phi.memLp] with x h1 h2
    rw [h1, h2]
    simp only [Real.inner_apply]
    ring)

theorem weakFst_add_weakSnd_zero (phi u : SmoothCC a b) :
    weakFst phi (graphFun u) + weakSnd phi (graphFun u) = 0 := by
  rw [weakFst_graphFun, weakSnd_graphFun]
  have h1 : (∫ x, deriv u.1 x * phi.1 x ∂(μΩ a b)) =
      ∫ x, phi.1 x * deriv u.1 x ∂(μΩ a b) := by
    congr 1
    funext x
    ring
  have h2 : (∫ x, u.1 x * deriv phi.1 x ∂(μΩ a b)) =
      ∫ x, deriv phi.1 x * u.1 x ∂(μΩ a b) := by
    congr 1
    funext x
    ring
  rw [h1, h2]
  have := ibp_test u phi
  linarith

/-- The combined weak-derivative functional on the ambient space. -/
def wL (phi : SmoothCC a b) : Ambient a b →L[ℝ] ℝ := weakFst phi + weakSnd phi

theorem wL_graphFun (phi u : SmoothCC a b) : wL phi (graphFun u) = 0 := by
  simp only [wL, add_apply]
  exact weakFst_add_weakSnd_zero phi u

theorem graphSpace_le_ker (phi : SmoothCC a b) :
    GraphSpace a b ≤ LinearMap.ker (wL phi).toLinearMap := by
  rw [GraphSpace, Submodule.span_le]
  rintro _ ⟨u, rfl⟩
  exact wL_graphFun phi u

theorem wL_emb_eq_zero (phi : SmoothCC a b) (x : H a b) : wL phi (emb a b x) = 0 := by
  have hcont : Continuous fun x : H a b => wL phi (emb a b x) :=
    (wL phi).continuous.comp (emb a b).continuous
  refine UniformSpace.Completion.induction_on x (isClosed_eq hcont continuous_const) ?_
  intro v
  rw [emb_coe]
  exact graphSpace_le_ker phi v.2

/-- **Every element of the completion has a weak derivative**: for every test function `phi`,
`int (incl x) * phi' + int (grad x) * phi = 0`. -/
theorem weakFst_emb (phi : SmoothCC a b) (x : H a b) :
    weakFst phi (emb a b x) = ∫ y, (incl a b x : ℝ → ℝ) y * deriv phi.1 y ∂(μΩ a b) := by
  simp only [weakFst, ContinuousLinearMap.comp_apply, innerSL_apply_apply, fstL_apply,
    incl_apply, L2.inner_def]
  exact integral_congr_ae (by
    filter_upwards [MemLp.coeFn_toLp phi.memLp_deriv] with y hy
    rw [hy]
    simp only [Real.inner_apply]
    ring)

theorem weakSnd_emb (phi : SmoothCC a b) (x : H a b) :
    weakSnd phi (emb a b x) = ∫ y, (grad a b x : ℝ → ℝ) y * phi.1 y ∂(μΩ a b) := by
  simp only [weakSnd, ContinuousLinearMap.comp_apply, innerSL_apply_apply, sndL_apply,
    grad_apply, L2.inner_def]
  exact integral_congr_ae (by
    filter_upwards [MemLp.coeFn_toLp phi.memLp] with y hy
    rw [hy]
    simp only [Real.inner_apply]
    ring)

/-- **Every element of the completion has a weak derivative**: for every test function `phi`,
`int (incl x) * phi' + int (grad x) * phi = 0`. -/
theorem has_weak_deriv (x : H a b) (phi : SmoothCC a b) :
    (∫ y, (incl a b x : ℝ → ℝ) y * deriv phi.1 y ∂(μΩ a b)) +
      (∫ y, (grad a b x : ℝ → ℝ) y * phi.1 y ∂(μΩ a b)) = 0 := by
  have key : wL phi (emb a b x) =
      (∫ y, (incl a b x : ℝ → ℝ) y * deriv phi.1 y ∂(μΩ a b)) +
        (∫ y, (grad a b x : ℝ → ℝ) y * phi.1 y ∂(μΩ a b)) := by
    rw [wL, add_apply, weakFst_emb, weakSnd_emb]
  rw [← key]
  exact wL_emb_eq_zero phi x

/-! ## Dense embedding -/

theorem dense_range_graphFun (a b : ℝ) :
    DenseRange fun u : SmoothCC a b =>
      ((⟨graphFun u, graphFun_mem u⟩ : GraphSpace a b) : H a b) := by
  have himg : Set.range (fun u : SmoothCC a b =>
      ((⟨graphFun u, graphFun_mem u⟩ : GraphSpace a b) : H a b))
      = Set.range (toH a b) := by
    apply Set.Subset.antisymm
    · rintro _ ⟨u, rfl⟩
      exact ⟨_, rfl⟩
    · rintro _ ⟨v, rfl⟩
      have hv : (v : Ambient a b) ∈ ccSubmodule a b := by
        rw [← graphSpace_eq]
        exact v.2
      obtain ⟨u, hu⟩ := hv
      refine ⟨u, ?_⟩
      show toH a b ⟨graphFun u, graphFun_mem u⟩ = toH a b v
      rw [toH_apply, toH_apply]
      exact congrArg (fun w : GraphSpace a b => (w : H a b)) (Subtype.ext hu)
  rw [denseRange_iff_closure_range, himg]
  exact (denseRange_iff_closure_range).mp (denseRange_toH a b)

/-- **Universal property, linear form.** Every continuous linear map out of the graph space
extends uniquely to the admissible space. -/
theorem universal_property_linear {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    [CompleteSpace F] (f : GraphSpace a b →L[ℝ] F) (g : H a b →L[ℝ] F)
    (h : ∀ v, f v = g (v : H a b)) : f.fromCompletion = g :=
  ContinuousLinearMap.fromCompletion_unique f g h

/-- **Universal property, uniform form.** Every uniformly continuous map out of the graph
space into a complete Hausdorff space extends uniquely. -/
theorem universal_property_uniform {Y : Type*} [UniformSpace Y] [CompleteSpace Y] [T0Space Y]
    {f : GraphSpace a b → Y} (hf : UniformContinuous f) {g : H a b → Y}
    (hg : UniformContinuous g) (h : ∀ v, f v = g (v : H a b)) :
    UniformSpace.Completion.extension f = g :=
  UniformSpace.Completion.extension_unique hf hg h

end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
