/-
QW8_LEAN_S14B — module 1: the inner-face (Neumann) trace bound on the graded shell.

`QW5_S14B_TRACE` proved the outer-face trace bound (C7) from the record's 1-D
`SPINE3.trace_eval_bound`, whose endpoint is `b`. The free-inner-face domain's natural Neumann
condition lives at the *other* endpoint `r = a`; this module proves the same bound there
(`trace_eval_bound_left`), and integrates it over the sphere with the shell's own weight
(`shell_trace_bound_inner`). Nothing here is new analysis: it is the record's trace inequality
read at `a` instead of `b`.

No record file is edited.
-/
import S14bT_Trace

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW8.S14bTr

open QW5.S14bT

variable {a b : ℝ}

/-- **F1 — the 1-D trace bound at the inner endpoint.** For `u : ℝ → ℂ` of class `C¹` on `[a,b]`
(FTC data), the value at `a` is controlled by the `H¹` norm:
`|u a|² ≤ 2/(b-a) ∫ |u|² + 2 (b-a) ∫ |u'|²`. This is `SPINE3.trace_eval_bound` (whose endpoint is
`b`) proved at the other endpoint; the free inner face of the form domain imposes no Dirichlet
condition there, so the bound is the only control available. -/
theorem trace_eval_bound_left {u u' : ℝ → ℂ} {a b : ℝ} (hab : a < b)
    (hderiv : ∀ x ∈ uIcc a b, HasDerivAt u (u' x) x)
    (hint : IntervalIntegrable u' volume a b) (hcu : Continuous u) (hcu' : Continuous u') :
    ‖u a‖ ^ 2 ≤ 2 * (1 / (b - a)) * (∫ x in a..b, ‖u x‖ ^ 2)
      + 2 * (b - a) * (∫ x in a..b, ‖u' x‖ ^ 2) := by
  have hab' : a ≤ b := hab.le
  -- pointwise: |u a| <= |u x| + int_a^b |u'|
  have hpt : ∀ x ∈ Icc a b, ‖u a‖ ≤ ‖u x‖ + ∫ t in a..b, ‖u' t‖ := by
    intro x hx
    have hxa : a ≤ x := hx.1
    have hxb : x ≤ b := hx.2
    have hderiv' : ∀ t ∈ uIcc a x, HasDerivAt u (u' t) t := by
      intro t ht
      rw [uIcc_of_le hxa] at ht
      exact hderiv t (by rw [uIcc_of_le hab']; exact ⟨ht.1, le_trans ht.2 hxb⟩)
    have hint' : IntervalIntegrable u' volume a x :=
      hint.mono_set (by rw [uIcc_of_le hxa, uIcc_of_le hab']; exact Icc_subset_Icc le_rfl hxb)
    have hFTC : ∫ t in a..x, u' t = u x - u a :=
      intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv' hint'
    have hnorm : ‖∫ t in a..x, u' t‖ ≤ ∫ t in a..x, ‖u' t‖ :=
      intervalIntegral.norm_integral_le_integral_norm hxa
    have hmono : (∫ t in a..x, ‖u' t‖) ≤ ∫ t in a..b, ‖u' t‖ :=
      intervalIntegral.integral_mono_interval le_rfl hxa hxb
        (Eventually.of_forall (fun t => norm_nonneg _))
        (Continuous.intervalIntegrable hcu'.norm a b)
    calc ‖u a‖ = ‖u x - ∫ t in a..x, u' t‖ := by rw [hFTC]; ring_nf
      _ ≤ ‖u x‖ + ‖∫ t in a..x, u' t‖ := norm_sub_le _ _
      _ ≤ ‖u x‖ + ∫ t in a..x, ‖u' t‖ := by linarith
      _ ≤ ‖u x‖ + ∫ t in a..b, ‖u' t‖ := by linarith
  -- square the pointwise bound and integrate
  have hpt2 : ∀ x ∈ Icc a b, ‖u a‖ ^ 2 ≤ 2 * ‖u x‖ ^ 2 + 2 * (∫ t in a..b, ‖u' t‖) ^ 2 := by
    intro x hx
    have h := hpt x hx
    have hsq : ‖u a‖ ^ 2 ≤ (‖u x‖ + ∫ t in a..b, ‖u' t‖) ^ 2 :=
      pow_le_pow_left₀ (norm_nonneg _) h 2
    nlinarith [hsq, sq_nonneg (‖u x‖ - ∫ t in a..b, ‖u' t‖)]
  have hmono2 : ∫ x in a..b, ‖u a‖ ^ 2
      ≤ ∫ x in a..b, (2 * ‖u x‖ ^ 2 + 2 * (∫ t in a..b, ‖u' t‖) ^ 2) := by
    refine intervalIntegral.integral_mono_on hab' intervalIntegrable_const ?_ ?_
    · exact Continuous.intervalIntegrable (((hcu.norm.pow 2).const_mul 2).add continuous_const) a b
    · intro x hx
      exact hpt2 x hx
  have hconst : ∫ x in a..b, ‖u a‖ ^ 2 = (b - a) * ‖u a‖ ^ 2 := by
    rw [intervalIntegral.integral_const]; simp
  have hrhs : ∫ x in a..b, (2 * ‖u x‖ ^ 2 + 2 * (∫ t in a..b, ‖u' t‖) ^ 2)
      = 2 * (∫ x in a..b, ‖u x‖ ^ 2) + 2 * (b - a) * (∫ t in a..b, ‖u' t‖) ^ 2 := by
    rw [intervalIntegral.integral_add (f := fun x => 2 * ‖u x‖ ^ 2)
      (g := fun _ => 2 * (∫ t in a..b, ‖u' t‖) ^ 2)
      (Continuous.intervalIntegrable ((hcu.norm.pow 2).const_mul 2) a b) intervalIntegrable_const,
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const]
    ring
  rw [hconst, hrhs] at hmono2
  -- 1-D C-S on |u'|
  have hcs' : (∫ t in a..b, ‖u' t‖) ^ 2 ≤ (b - a) * ∫ t in a..b, ‖u' t‖ ^ 2 :=
    SPINE3.interval_cs hab' (fun t => norm_nonneg _) hcu'.norm
  have hpos : 0 < b - a := by linarith
  have hgoal : (b - a) * ‖u a‖ ^ 2
      ≤ 2 * (∫ x in a..b, ‖u x‖ ^ 2) + 2 * (b - a) ^ 2 * (∫ t in a..b, ‖u' t‖ ^ 2) := by
    nlinarith [hmono2, hcs', sq_nonneg (b - a)]
  have hfac : 2 * (1 / (b - a)) * (∫ x in a..b, ‖u x‖ ^ 2)
      + 2 * (b - a) * (∫ x in a..b, ‖u' x‖ ^ 2)
      = (2 * (∫ x in a..b, ‖u x‖ ^ 2) + 2 * (b - a) ^ 2 * (∫ x in a..b, ‖u' x‖ ^ 2)) / (b - a) := by
    field_simp
  rw [hfac, le_div_iff₀ hpos]
  linarith [hgoal]

/-- **F2 — the three-dimensional inner-face trace bound.** For a `C¹` function supported inside the
ball of radius `b`, the `L²` norm of its trace on the inner sphere `‖x‖ = a` is controlled by the
mixed Sobolev norm over the graded shell, with the shell's own weight `a²(b-a)`. The constants are
those of the outer-face C7 bound, read at `a`. -/
theorem shell_trace_bound_inner {f : X → ℂ} (ha : 0 < a) (hab : a < b)
    (hf : ContDiff ℝ 1 f) (hs : tsupport f ⊆ ball (0 : X) b) :
    ∫ θ : sphere (0 : X) 1, ‖f (a • (θ : X))‖ ^ 2 ∂(volume : Measure X).toSphere
      ≤ 2 / (a ^ 2 * (b - a)) * (∫ x in gradedShell a b, ‖f x‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2) := by
  have hb : 0 < b := ha.trans hab
  have hba : 0 < b - a := by linarith
  haveI hν : IsFiniteMeasure ((volume : Measure X).toSphere) := inferInstance
  -- the raywise trace bound with the shell's weight, at the inner endpoint
  have hray : ∀ θ : sphere (0 : X) 1,
      ‖f (a • (θ : X))‖ ^ 2
        ≤ 2 / (a ^ 2 * (b - a)) * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
          + 2 * (b - a) / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) := by
    intro θ
    have hc : Continuous (fun r : ℝ => r • (θ : X)) := continuous_id.smul continuous_const
    have hcu : Continuous (fun r => f (r • (θ : X))) := hf.continuous.comp hc
    have hcu' : Continuous (fun r => fderiv ℝ f (r • (θ : X)) (θ : X)) :=
      (hf.continuous_fderiv (by simp)).comp hc |>.clm_apply continuous_const
    have hderiv : ∀ r ∈ uIcc a b, HasDerivAt (fun r => f (r • (θ : X)))
        (fderiv ℝ f (r • (θ : X)) (θ : X)) r :=
      fun r _ => SPINE4.S14b.hasDerivAt_on_ray (θ : X) r (hf.differentiable (by simp) _)
    have hint : IntervalIntegrable (fun r => fderiv ℝ f (r • (θ : X)) (θ : X)) volume a b :=
      hcu'.intervalIntegrable a b
    have htr := trace_eval_bound_left hab hderiv hint hcu hcu'
    -- weight the two ray integrals
    have hw1 := QW5.S14bT.ray_weighted_le ha hab hf θ
    have hw2 : (∫ r in a..b, ‖fderiv ℝ f (r • (θ : X)) (θ : X)‖ ^ 2)
        ≤ 1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2 := by
      have hθ1 : ‖(θ : X)‖ = 1 := by
        simpa only [mem_sphere, dist_zero_right] using θ.property
      have hpt : ∀ r ∈ Icc a b, ‖fderiv ℝ f (r • (θ : X)) (θ : X)‖ ^ 2
          ≤ ‖gradVec f (r • (θ : X))‖ ^ 2 := by
        intro r _
        have hle := QW5.S14bT.norm_fderiv_apply_le (u := f) (r • (θ : X)) (θ : X)
        rw [hθ1, one_mul] at hle
        nlinarith [hle, norm_nonneg (fderiv ℝ f (r • (θ : X)) (θ : X)),
          norm_nonneg (gradVec f (r • (θ : X)) : EuclideanSpace ℂ (Fin 3))]
      have hmono : (∫ r in a..b, ‖fderiv ℝ f (r • (θ : X)) (θ : X)‖ ^ 2)
          ≤ ∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2 :=
        intervalIntegral.integral_mono_on hab.le (hcu'.norm.pow 2 |>.intervalIntegrable a b)
          ((((QW5.S14bT.continuous_gradVec hf).comp hc).norm.pow 2).intervalIntegrable a b) hpt
      have hw : (∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2)
          ≤ 1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2 := by
        have hmono2 : a ^ 2 * (∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2)
            ≤ ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2 := by
          rw [← intervalIntegral.integral_const_mul]
          refine intervalIntegral.integral_mono_on hab.le
            (Continuous.intervalIntegrable ((((QW5.S14bT.continuous_gradVec hf).comp hc).norm.pow 2).const_mul _) a b)
            (Continuous.intervalIntegrable (((continuous_id.pow 2).mul
              (((QW5.S14bT.continuous_gradVec hf).comp hc).norm.pow 2))) a b) ?_
          intro r hr
          exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ ha.le hr.1 2) (sq_nonneg _)
        calc ∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2
            = 1 / a ^ 2 * (a ^ 2 * ∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2) := by field_simp
          _ ≤ 1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2 :=
              mul_le_mul_of_nonneg_left hmono2 (by positivity)
      linarith
    -- assemble the ray bound with the constants
    have h1 : ‖f (a • (θ : X))‖ ^ 2
        ≤ 2 * (1 / (b - a)) * (1 / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2))
          + 2 * (b - a) * (1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) := by
      refine htr.trans ?_
      have h2 : 2 * (1 / (b - a)) * (∫ r in a..b, ‖f (r • (θ : X))‖ ^ 2) ≤
          2 * (1 / (b - a)) * (1 / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)) := by
        refine mul_le_mul_of_nonneg_left hw1 ?_
        positivity
      have h3 : 2 * (b - a) * (∫ r in a..b, ‖fderiv ℝ f (r • (θ : X)) (θ : X)‖ ^ 2) ≤
          2 * (b - a) * (1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) := by
        refine mul_le_mul_of_nonneg_left hw2 (by positivity)
      linarith
    calc ‖f (a • (θ : X))‖ ^ 2
        ≤ 2 * (1 / (b - a)) * (1 / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2))
          + 2 * (b - a) * (1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) := h1
      _ = 2 / (a ^ 2 * (b - a)) * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
          + 2 * (b - a) / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) := by
        field_simp
  -- integrability of the three families of functions on the sphere
  have hcont_trace : Continuous (fun θ : sphere (0 : X) 1 => ‖f (a • (θ : X))‖ ^ 2) := by
    fun_prop
  obtain ⟨Cb, hCb⟩ := QW5.S14bT.exists_bound_norm hf.continuous
    (IsCompact.of_isClosed_subset (isCompact_closedBall (0 : X) b) (isClosed_tsupport _)
      (hs.trans ball_subset_closedBall))
  have hL : Integrable (fun θ : sphere (0 : X) 1 => ‖f (a • (θ : X))‖ ^ 2)
      ((volume : Measure X).toSphere) :=
    Integrable.of_bound hcont_trace.aestronglyMeasurable (max (Cb ^ 2) 0)
      (Eventually.of_forall fun θ => by
        rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        exact (pow_le_pow_left₀ (norm_nonneg _) (hCb _) 2).trans (le_max_left _ _))
  have hA : Integrable (fun θ : sphere (0 : X) 1 =>
      ∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2) ((volume : Measure X).toSphere) :=
    QW5.S14bT.integrable_rayIntegral ha hab (QW5.S14bT.continuous_norm_sq_of hf.continuous)
      (QW5.S14bT.hasCompactSupport_norm_sq hs)
  have hB : Integrable (fun θ : sphere (0 : X) 1 =>
      ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) ((volume : Measure X).toSphere) :=
    QW5.S14bT.integrable_rayIntegral ha hab (QW5.S14bT.continuous_norm_gradVec_sq hf)
      (QW5.S14bT.hasCompactSupport_norm_gradVec_sq hs)
  -- integrate the raywise bound
  have hsub : 0 ≤ ∫ θ : sphere (0 : X) 1,
      (2 / (a ^ 2 * (b - a)) * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2)
        - ‖f (a • (θ : X))‖ ^ 2) ∂(volume : Measure X).toSphere :=
    integral_nonneg fun θ => sub_nonneg.mpr (hray θ)
  have hsplit := MeasureTheory.integral_sub
    (f := fun θ : sphere (0 : X) 1 =>
      2 / (a ^ 2 * (b - a)) * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2))
    (g := fun θ : sphere (0 : X) 1 => ‖f (a • (θ : X))‖ ^ 2)
    ((hA.const_mul _).add (hB.const_mul _)) hL
  have hgoal : 2 / (a ^ 2 * (b - a)) * (∫ θ : sphere (0 : X) 1,
        (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2) ∂(volume : Measure X).toSphere)
      + 2 * (b - a) / a ^ 2 * (∫ θ : sphere (0 : X) 1,
        (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) ∂(volume : Measure X).toSphere)
      ≤ 2 / (a ^ 2 * (b - a)) * (∫ x in gradedShell a b, ‖f x‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2) := by
    rw [QW5.S14bT.shell_integral_polar ha hab (QW5.S14bT.continuous_norm_sq_of hf.continuous)
        (QW5.S14bT.hasCompactSupport_norm_sq hs),
      QW5.S14bT.shell_integral_polar ha hab (QW5.S14bT.continuous_norm_gradVec_sq hf)
        (QW5.S14bT.hasCompactSupport_norm_gradVec_sq hs)]
  have hcalc : ∫ θ : sphere (0 : X) 1,
      (2 / (a ^ 2 * (b - a)) * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2))
      ∂(volume : Measure X).toSphere
      = 2 / (a ^ 2 * (b - a)) * (∫ θ : sphere (0 : X) 1,
          (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2) ∂(volume : Measure X).toSphere)
        + 2 * (b - a) / a ^ 2 * (∫ θ : sphere (0 : X) 1,
          (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) ∂(volume : Measure X).toSphere) := by
    rw [MeasureTheory.integral_add (hA.const_mul _) (hB.const_mul _),
      MeasureTheory.integral_const_mul, MeasureTheory.integral_const_mul]
  linarith [hsub, hsplit, hgoal, hcalc]

end QW8.S14bTr
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
