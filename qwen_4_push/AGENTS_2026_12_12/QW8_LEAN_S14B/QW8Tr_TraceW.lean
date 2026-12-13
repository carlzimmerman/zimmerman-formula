/-
QW8_LEAN_S14B — module 2: the `W`-level inner-face (Neumann) trace.

`QW5_S14B_TRACE` built the free-inner-face form domain `W a b` as the completion of the gradient
image of the smooth core, and proved the inclusion `J : W → L²(Ω)`. The inner face carries no
Dirichlet condition, so the trace there is *evaluation*; this module proves that evaluation is
well defined on gradient classes (the shell's gap makes the gradient class remember the function
class) and that it is bounded in the graph norm, hence extends to the whole completion `W` as a
continuous complex-linear map `trA`. That is `QW5_S14B_TRACE` residual R2's first half, named
"the same 1-D `trace_eval_bound` as C7 but at `r = a`, extended to `W` by continuity".

No record file is edited. Nothing here consumes the flux (Gauss) formula on the inner ball; the
`W`-level corrected identity that needs it is not claimed (see REPORT).
-/
import S14bT_Close
import QW8Tr_Trace
import Mathlib.MeasureTheory.Measure.OpenPos

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- The sphere measure on the unit sphere of the ambient three-space. -/
abbrev sphereMeas : Measure (sphere (0 : X) 1) := (volume : Measure X).toSphere

/-- The closed graded shell `a ≤ ‖x‖ ≤ b`. -/
def closedShell (a b : ℝ) : Set X := {x : X | a ≤ ‖x‖ ∧ ‖x‖ ≤ b}

/-! ## F3: the core trace as an `L²(S²)` class -/

theorem continuous_traceOnSphere (u : SmoothShell b) :
    Continuous (fun θ : sphere (0 : X) 1 => u.1 (a • (θ : X))) := by
  have h1 : Continuous (fun θ : sphere (0 : X) 1 => (θ : X)) := continuous_subtype_val
  exact u.continuous.comp (h1.const_smul a)

theorem memLp_traceOnSphere (u : SmoothShell b) :
    MemLp (fun θ : sphere (0 : X) 1 => u.1 (a • (θ : X))) 2 (sphereMeas) := by
  haveI : IsFiniteMeasure (sphereMeas) := inferInstance
  obtain ⟨C, hC⟩ := u.exists_bound
  exact MemLp.of_bound (continuous_traceOnSphere (a := a) u).aestronglyMeasurable C
    (Eventually.of_forall fun θ => hC _)

/-- **The core's inner-face trace**, as an element of `L²(S²)`. -/
noncomputable def trAfun (u : SmoothShell b) : Lp ℂ 2 (sphereMeas) :=
  (memLp_traceOnSphere (a := a) u).toLp (fun θ => u.1 (a • (θ : X)))

theorem coeFn_trAfun (u : SmoothShell b) :
    (trAfun (a := a) u : sphere (0 : X) 1 → ℂ) =ᵐ[sphereMeas]
      (fun θ => u.1 (a • (θ : X))) :=
  MemLp.coeFn_toLp _

theorem trAfun_add {u v : SmoothShell b} :
    trAfun (a := a) (ccAdd u v) = trAfun (a := a) u + trAfun (a := a) v := by
  apply Lp.ext
  filter_upwards [coeFn_trAfun (a := a) (ccAdd u v),
    Lp.coeFn_add (trAfun (a := a) u) (trAfun (a := a) v),
    coeFn_trAfun (a := a) u, coeFn_trAfun (a := a) v] with θ h1 h2 h3 h4
  simp only [Pi.add_apply] at h2 ⊢
  rw [h1, h2, h3, h4]
  rfl

theorem trAfun_smul (c : ℂ) (u : SmoothShell b) :
    trAfun (a := a) (ccSmul c u) = c • trAfun (a := a) u := by
  apply Lp.ext
  filter_upwards [coeFn_trAfun (a := a) (ccSmul c u),
    Lp.coeFn_smul c (trAfun (a := a) u), coeFn_trAfun (a := a) u] with θ h1 h2 h3
  simp only [Pi.smul_apply] at h2 ⊢
  rw [h1, h2, h3]
  rfl

/-! ## F4: the trace is well defined on gradient classes -/

/-- On a ray of the shell, equality on the open shell propagates to the endpoints by continuity:
the two traces agree on the closed ray `[a,b]`. -/
theorem trace_eq_on_ray (ha : 0 < a) (hab : a < b) {u v : SmoothShell b}
    (hopen : EqOn u.1 v.1 (gradedShell a b)) (θ : X) (hθ : ‖θ‖ = 1) :
    ∀ t ∈ Icc a b, u.1 (t • θ) = v.1 (t • θ) := by
  have hcontu : Continuous (fun t : ℝ => u.1 (t • θ)) :=
    u.continuous.comp (continuous_id.smul continuous_const)
  have hcontv : Continuous (fun t : ℝ => v.1 (t • θ)) :=
    v.continuous.comp (continuous_id.smul continuous_const)
  have hray : EqOn (fun t : ℝ => u.1 (t • θ)) (fun t : ℝ => v.1 (t • θ)) (Ioo a b) := by
    intro t ht
    have htpos : 0 < t := ha.trans ht.1
    have hnorm : ‖t • θ‖ = t := by
      rw [norm_smul, Real.norm_eq_abs, abs_of_pos htpos, hθ, mul_one]
    exact hopen ⟨by rw [hnorm]; exact ht.1, by rw [hnorm]; exact ht.2⟩
  have hcl := hray.closure hcontu hcontv
  rw [closure_Ioo hab.ne] at hcl
  exact hcl

/-- **Equal gradient classes give equal inner-face traces** (on the closed shell). -/
theorem eqOn_closedShell_of_gradFun_eq (ha : 0 < a) (hab : a < b) {u v : SmoothShell b}
    (h : gradFun (a := a) u = gradFun (a := a) v) :
    EqOn u.1 v.1 (closedShell a b) := by
  have huv : u.1 =ᵐ[shellMeasure a b] v.1 := ae_eq_of_gradFun_eq ha hab h
  have hopen : EqOn u.1 v.1 (gradedShell a b) :=
    MeasureTheory.Measure.eqOn_open_of_ae_eq huv (isOpen_gradedShell a b)
      u.continuous.continuousOn v.continuous.continuousOn
  intro x hx
  have hxpos : 0 < ‖x‖ := lt_of_lt_of_le ha hx.1
  have hθ1 : ‖(‖x‖⁻¹ • x : X)‖ = 1 := by
    rw [norm_smul, norm_inv, Real.norm_eq_abs, abs_of_pos hxpos]
    exact inv_mul_cancel₀ hxpos.ne'
  have hxsmul : ‖x‖ • (‖x‖⁻¹ • x : X) = x := smul_inv_smul₀ hxpos.ne' x
  have hpoint := trace_eq_on_ray ha hab hopen (‖x‖⁻¹ • x) hθ1 ‖x‖ ⟨hx.1, hx.2⟩
  rw [hxsmul] at hpoint
  exact hpoint

/-- **F4 — well-definedness on gradient classes.** -/
theorem trAfun_congr (ha : 0 < a) (hab : a < b) {u v : SmoothShell b}
    (h : gradFun (a := a) u = gradFun (a := a) v) :
    trAfun (a := a) u = trAfun (a := a) v := by
  have hclosed := eqOn_closedShell_of_gradFun_eq ha hab h
  have hsphere : ∀ θ : sphere (0 : X) 1, u.1 (a • (θ : X)) = v.1 (a • (θ : X)) := by
    intro θ
    have hθ1 : ‖(θ : X)‖ = 1 := by
      simpa only [mem_sphere, dist_zero_right] using θ.property
    have hnorm : ‖a • (θ : X)‖ = a := by
      rw [norm_smul, Real.norm_eq_abs, abs_of_pos ha, hθ1, mul_one]
    exact hclosed ⟨by rw [hnorm], by rw [hnorm]; exact hab.le⟩
  exact MemLp.toLp_congr _ _ (Eventually.of_forall hsphere)

/-! ## F5: the graph-norm bound with the explicit constant -/

/-- **F5 — the inner-face trace is bounded by the gradient norm.** The trace bound F2 plus the
shell's gap give the explicit constant `sqrt (2 (b-a) (a²+b²)) / a²`. -/
theorem trAfun_bound (ha : 0 < a) (hab : a < b) (u : SmoothShell b) :
    ‖trAfun (a := a) u‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2
      * ‖gradFun (a := a) u‖ := by
  have hb : 0 < b := ha.trans hab
  have htr := shell_trace_bound_inner (a := a) (b := b) ha hab
    (u.contDiff.of_le (by simp)) u.tsupport_subset
  have hgap := shell_gap (a := a) (b := b) ha hab
    (u.contDiff.of_le (by simp)) u.tsupport_subset
  set A : ℝ := ∫ x in gradedShell a b, ‖u.1 x‖ ^ 2 with hAdef
  set B : ℝ := ∫ x in gradedShell a b, ‖gradVec u.1 x‖ ^ 2 with hBdef
  have hB0 : 0 ≤ B := by
    rw [hBdef]
    exact integral_nonneg (fun x => sq_nonneg _)
  have htrA : (∫ θ : sphere (0 : X) 1, ‖u.1 (a • (θ : X))‖ ^ 2 ∂sphereMeas)
      ≤ 2 / (a ^ 2 * (b - a)) * A + 2 * (b - a) / a ^ 2 * B := htr
  have hgapA : A ≤ (b * (b - a) / a) ^ 2 * B := hgap
  have hfac : 2 / (a ^ 2 * (b - a)) * (b * (b - a) / a) ^ 2 + 2 * (b - a) / a ^ 2
      = 2 * (b - a) * (a ^ 2 + b ^ 2) / a ^ 4 := by
    field_simp
    ring
  have hkey : (∫ θ : sphere (0 : X) 1, ‖u.1 (a • (θ : X))‖ ^ 2 ∂sphereMeas)
      ≤ (2 * (b - a) * (a ^ 2 + b ^ 2) / a ^ 4) * B := by
    have hcoef : 0 ≤ 2 / (a ^ 2 * (b - a)) := by positivity
    have h1 := mul_le_mul_of_nonneg_left hgapA hcoef
    have h2 : 2 / (a ^ 2 * (b - a)) * ((b * (b - a) / a) ^ 2 * B)
        = (2 / (a ^ 2 * (b - a)) * (b * (b - a) / a) ^ 2) * B := by ring
    rw [h2] at h1
    have h3 : 2 / (a ^ 2 * (b - a)) * ((b * (b - a) / a) ^ 2 * B)
        + 2 * (b - a) / a ^ 2 * B
        = (2 * (b - a) * (a ^ 2 + b ^ 2) / a ^ 4) * B := by
      rw [← hfac]
      ring
    linarith [htrA, h1, h3]
  have htrnorm : ‖(memLp_traceOnSphere (a := a) u).toLp
        (fun θ : sphere (0 : X) 1 => u.1 (a • (θ : X)))‖ ^ 2
      = ∫ θ : sphere (0 : X) 1, ‖u.1 (a • (θ : X))‖ ^ 2 ∂sphereMeas :=
    norm_toLp_sq _
  have hgnorm : ‖(u.memLp_gradVec (a := a) (b := b)).toLp (gradVec u.1)‖ ^ 2 = B := by
    rw [hBdef]
    exact norm_toLp_sq (u.memLp_gradVec (a := a) (b := b))
  have hC2 : (Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2) ^ 2
      = 2 * (b - a) * (a ^ 2 + b ^ 2) / a ^ 4 := by
    rw [div_pow, Real.sq_sqrt (by positivity)]
    ring
  have hmain : ‖trAfun (a := a) u‖ ^ 2
      ≤ (Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖gradFun (a := a) u‖) ^ 2 := by
    show ‖(memLp_traceOnSphere (a := a) u).toLp
        (fun θ : sphere (0 : X) 1 => u.1 (a • (θ : X)))‖ ^ 2 ≤ _
    rw [htrnorm, mul_pow, hC2]
    show (∫ θ : sphere (0 : X) 1, ‖u.1 (a • (θ : X))‖ ^ 2 ∂sphereMeas)
      ≤ (2 * (b - a) * (a ^ 2 + b ^ 2) / a ^ 4)
        * ‖(u.memLp_gradVec (a := a) (b := b)).toLp (gradVec u.1)‖ ^ 2
    rw [hgnorm]
    exact hkey
  calc ‖trAfun (a := a) u‖ = Real.sqrt (‖trAfun (a := a) u‖ ^ 2) :=
        (Real.sqrt_sq (norm_nonneg _)).symm
    _ ≤ Real.sqrt ((Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2
          * ‖gradFun (a := a) u‖) ^ 2) := Real.sqrt_le_sqrt hmain
    _ = Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖gradFun (a := a) u‖ := by
        rw [Real.sqrt_sq]
        positivity

/-! ## F6: the `W`-level trace `trA : W →L L²(S²)` -/

/-- The trace read off a representative of a gradient class (well defined by F4). -/
noncomputable def preTrfun (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    Lp ℂ 2 (sphereMeas) :=
  trAfun (a := a) (Classical.choose v.2)

theorem preTrfun_add (ha : 0 < a) (hab : a < b) (v w : GradImage a b) :
    preTrfun ha hab (v + w) = preTrfun ha hab v + preTrfun ha hab w := by
  have h1 : gradFun (a := a) (Classical.choose (v + w).2)
      = gradFun (a := a) (ccAdd (Classical.choose v.2) (Classical.choose w.2)) := by
    rw [gradFun_choose (v + w), gradFun_add, gradFun_choose v, gradFun_choose w]
    rfl
  show trAfun (a := a) (Classical.choose (v + w).2)
      = trAfun (a := a) (Classical.choose v.2) + trAfun (a := a) (Classical.choose w.2)
  rw [trAfun_congr ha hab h1, trAfun_add]

theorem preTrfun_smul (ha : 0 < a) (hab : a < b) (c : ℂ) (v : GradImage a b) :
    preTrfun ha hab (c • v) = c • preTrfun ha hab v := by
  have h1 : gradFun (a := a) (Classical.choose (c • v).2)
      = gradFun (a := a) (ccSmul c (Classical.choose v.2)) := by
    rw [gradFun_choose (c • v), gradFun_smul, gradFun_choose v]
    rfl
  show trAfun (a := a) (Classical.choose (c • v).2)
      = c • trAfun (a := a) (Classical.choose v.2)
  rw [trAfun_congr ha hab h1, trAfun_smul]

/-- The trace on the gradient image, as a complex-linear map. -/
noncomputable def preTr (ha : 0 < a) (hab : a < b) :
    GradImage a b →ₗ[ℂ] Lp ℂ 2 (sphereMeas) where
  toFun := preTrfun ha hab
  map_add' := preTrfun_add ha hab
  map_smul' := preTrfun_smul ha hab

theorem preTr_apply (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    preTr ha hab v = trAfun (a := a) (Classical.choose v.2) := rfl

/-- **The trace is bounded on the gradient image** by the F5 constant. -/
theorem preTr_bound (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    ‖preTr ha hab v‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖v‖ := by
  have h := trAfun_bound (a := a) (b := b) ha hab (Classical.choose v.2)
  have h2 : ‖v‖ = ‖gradFun (a := a) (Classical.choose v.2)‖ := by
    rw [← Submodule.norm_coe v]
    exact (congrArg norm (gradFun_choose v)).symm
  rw [preTr_apply, h2]
  exact h

noncomputable def Trcont (ha : 0 < a) (hab : a < b) :
    GradImage a b →L[ℂ] Lp ℂ 2 (sphereMeas) :=
  (preTr ha hab).mkContinuous (Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2)
    (preTr_bound ha hab)

theorem Trcont_apply (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    Trcont ha hab v = preTr ha hab v := rfl

/-- **F6 — the `W`-level inner-face Neumann trace**, extended to the completion by uniform
continuity. -/
noncomputable def trA (ha : 0 < a) (hab : a < b) :
    W a b →L[ℂ] Lp ℂ 2 (sphereMeas) :=
  (Trcont ha hab).fromCompletion

theorem trA_coe (ha : 0 < a) (hab : a < b) (v : GradImage a b) :
    trA ha hab (v : W a b) = preTr ha hab v := by
  rw [trA, ContinuousLinearMap.fromCompletion_apply_coe, Trcont_apply]

/-- **F6 — the bound on the whole completion** (the gradient image is dense). -/
theorem trA_bound (ha : 0 < a) (hab : a < b) (x : W a b) :
    ‖trA ha hab x‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖x‖ := by
  have hclosed : IsClosed {x : W a b |
      ‖trA ha hab x‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖x‖} :=
    isClosed_le (continuous_norm.comp (trA ha hab).continuous)
      (continuous_const.mul continuous_norm)
  have hsub : Set.range (toW a b) ⊆ {x : W a b |
      ‖trA ha hab x‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖x‖} := by
    rintro _ ⟨v, rfl⟩
    change ‖trA ha hab (toW a b v)‖
      ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖toW a b v‖
    have h1 : trA ha hab (toW a b v) = preTr ha hab v := by
      rw [show toW a b v = (v : W a b) from rfl, trA_coe]
    have h2 : ‖toW a b v‖ = ‖v‖ := by
      rw [show toW a b v = (v : W a b) from rfl]
      exact UniformSpace.Completion.norm_coe v
    rw [h1, h2]
    exact preTr_bound ha hab v
  have hcl : closure (Set.range (toW a b)) ⊆ {x : W a b |
      ‖trA ha hab x‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖x‖} :=
    hclosed.closure_subset_iff.mpr hsub
  rw [(denseRange_toW a b).closure_eq] at hcl
  exact hcl (Set.mem_univ x)

/-- The trace on a core gradient class is that core element's smooth trace (F3). -/
theorem trA_graphFun (ha : 0 < a) (hab : a < b) (u : SmoothShell b) :
    trA ha hab ((⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b) : W a b)
      = trAfun (a := a) u := by
  rw [trA_coe, preTr_apply]
  have h2 : gradFun (a := a)
      (Classical.choose (⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b).2)
      = gradFun (a := a) u :=
    gradFun_choose (⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b)
  exact trAfun_congr ha hab h2

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
