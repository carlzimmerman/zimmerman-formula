/-
QW5_S14B_TRACE — module 5: the outer-face trace certificate on the graded shell.

The record's 1-D trace bound (`SPINE3.trace_eval_bound`, from `S14b_formdomain.lean`) is
instantiated on each ray and integrated over the sphere with the shell's own weight. This
is the three-dimensional trace theorem the pinned Mathlib lacks: the outer face carries a
bounded trace in the mixed Sobolev norm, and the smooth core with outer Dirichlet data has
zero trace there.

No record file is edited.
-/
import S14bT_Space

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT

variable {a b : ℝ}

/-- **The smooth core vanishes on the outer face**: its trace at `‖x‖ = b` is identically
zero (outer Dirichlet data). -/
theorem trace_zero_of_core (u : SmoothShell b) (hb : 0 < b) (θ : sphere (0 : X) 1) :
    u.1 (b • (θ : X)) = 0 := by
  apply image_eq_zero_of_notMem_tsupport
  intro hmem
  have hθ1 : ‖(θ : X)‖ = 1 := by
    simpa only [mem_sphere, dist_zero_right] using θ.property
  have hnorm : ‖b • (θ : X)‖ = b := by
    rw [norm_smul, Real.norm_eq_abs, hθ1, mul_one, abs_of_pos hb]
  have h := u.tsupport_subset hmem
  rw [mem_ball, dist_zero_right, hnorm] at h
  exact lt_irrefl _ h

/-- **Boundedness of the weighted ray integrals from below** on the shell's rays when the
function need not vanish on the outer face. -/
theorem ray_weighted_le {a b : ℝ} (ha : 0 < a) (hab : a < b) {f : X → ℂ}
    (hf : ContDiff ℝ 1 f) (θ : sphere (0 : X) 1) :
    (∫ r in a..b, ‖f (r • (θ : X))‖ ^ 2)
        ≤ 1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2 := by
  have hraycont : Continuous (fun r : ℝ => r • (θ : X)) := continuous_id.smul continuous_const
  have hcu : Continuous (fun r => f (r • (θ : X))) := hf.continuous.comp hraycont
  have hmono : a ^ 2 * (∫ r in a..b, ‖f (r • (θ : X))‖ ^ 2)
      ≤ ∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2 := by
    rw [← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_mono_on hab.le
      (Continuous.intervalIntegrable ((hcu.norm.pow 2).const_mul _) a b)
      (Continuous.intervalIntegrable (((continuous_id.pow 2).mul (hcu.norm.pow 2))) a b) ?_
    intro r hr
    have hr2 : a ^ 2 ≤ r ^ 2 := pow_le_pow_left₀ ha.le hr.1 2
    exact mul_le_mul_of_nonneg_right hr2 (sq_nonneg _)
  calc ∫ r in a..b, ‖f (r • (θ : X))‖ ^ 2
      = 1 / a ^ 2 * (a ^ 2 * ∫ r in a..b, ‖f (r • (θ : X))‖ ^ 2) := by field_simp
    _ ≤ 1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2 :=
        mul_le_mul_of_nonneg_left hmono (by positivity)

/-- **The three-dimensional outer-face trace bound.** For a `C¹` function whose support
stays inside the ball of radius `b+1` (so it may be non-zero on the outer face), the `L²`
norm of its trace on the sphere `‖x‖ = b` is controlled by the mixed Sobolev norm over the
graded shell, with the shell's own weight `a²(b-a)`. -/
theorem shell_trace_bound {f : X → ℂ} (ha : 0 < a) (hab : a < b)
    (hf : ContDiff ℝ 1 f) (hs : tsupport f ⊆ ball (0 : X) (b + 1)) :
    ∫ θ : sphere (0 : X) 1, ‖f (b • (θ : X))‖ ^ 2 ∂(volume : Measure X).toSphere
      ≤ 2 / (a ^ 2 * (b - a)) * (∫ x in gradedShell a b, ‖f x‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2) := by
  have hb : 0 < b := ha.trans hab
  have hba : 0 < b - a := by linarith
  haveI hν : IsFiniteMeasure ((volume : Measure X).toSphere) := inferInstance
  -- the raywise trace bound with the shell's weight
  have hray : ∀ θ : sphere (0 : X) 1,
      ‖f (b • (θ : X))‖ ^ 2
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
    have htr := SPINE3.trace_eval_bound hab hderiv hint hcu hcu'
    -- weight the two ray integrals
    have hw1 := ray_weighted_le ha hab hf θ
    have hw2 : (∫ r in a..b, ‖fderiv ℝ f (r • (θ : X)) (θ : X)‖ ^ 2)
        ≤ 1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2 := by
      have hθ1 : ‖(θ : X)‖ = 1 := by
        simpa only [mem_sphere, dist_zero_right] using θ.property
      have hpt : ∀ r ∈ Icc a b, ‖fderiv ℝ f (r • (θ : X)) (θ : X)‖ ^ 2
          ≤ ‖gradVec f (r • (θ : X))‖ ^ 2 := by
        intro r _
        have hle := norm_fderiv_apply_le (u := f) (r • (θ : X)) (θ : X)
        rw [hθ1, one_mul] at hle
        nlinarith [hle, norm_nonneg (fderiv ℝ f (r • (θ : X)) (θ : X)),
          norm_nonneg (gradVec f (r • (θ : X)) : EuclideanSpace ℂ (Fin 3))]
      have hmono : (∫ r in a..b, ‖fderiv ℝ f (r • (θ : X)) (θ : X)‖ ^ 2)
          ≤ ∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2 :=
        intervalIntegral.integral_mono_on hab.le (hcu'.norm.pow 2 |>.intervalIntegrable a b)
          ((((continuous_gradVec hf).comp hc).norm.pow 2).intervalIntegrable a b) hpt
      have hw : (∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2)
          ≤ 1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2 := by
        have hmono2 : a ^ 2 * (∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2)
            ≤ ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2 := by
          rw [← intervalIntegral.integral_const_mul]
          refine intervalIntegral.integral_mono_on hab.le
            (Continuous.intervalIntegrable ((((continuous_gradVec hf).comp hc).norm.pow 2).const_mul _) a b)
            (Continuous.intervalIntegrable (((continuous_id.pow 2).mul
              (((continuous_gradVec hf).comp hc).norm.pow 2))) a b) ?_
          intro r hr
          exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ ha.le hr.1 2) (sq_nonneg _)
        calc ∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2
            = 1 / a ^ 2 * (a ^ 2 * ∫ r in a..b, ‖gradVec f (r • (θ : X))‖ ^ 2) := by field_simp
          _ ≤ 1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2 :=
              mul_le_mul_of_nonneg_left hmono2 (by positivity)
      linarith
    -- assemble the ray bound with the constants
    have h1 : ‖f (b • (θ : X))‖ ^ 2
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
    calc ‖f (b • (θ : X))‖ ^ 2
        ≤ 2 * (1 / (b - a)) * (1 / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2))
          + 2 * (b - a) * (1 / a ^ 2 * ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) := h1
      _ = 2 / (a ^ 2 * (b - a)) * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
          + 2 * (b - a) / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) := by
        field_simp
  -- integrability of the three families of functions on the sphere
  have hcont_trace : Continuous (fun θ : sphere (0 : X) 1 => ‖f (b • (θ : X))‖ ^ 2) := by
    fun_prop
  obtain ⟨Cb, hCb⟩ := exists_bound_norm hf.continuous
    (IsCompact.of_isClosed_subset (isCompact_closedBall (0 : X) (b + 1)) (isClosed_tsupport _)
      (hs.trans ball_subset_closedBall))
  have hL : Integrable (fun θ : sphere (0 : X) 1 => ‖f (b • (θ : X))‖ ^ 2)
      ((volume : Measure X).toSphere) :=
    Integrable.of_bound hcont_trace.aestronglyMeasurable (max (Cb ^ 2) 0)
      (Eventually.of_forall fun θ => by
        rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
        exact (pow_le_pow_left₀ (norm_nonneg _) (hCb _) 2).trans (le_max_left _ _))
  have hA : Integrable (fun θ : sphere (0 : X) 1 =>
      ∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2) ((volume : Measure X).toSphere) :=
    integrable_rayIntegral ha hab (continuous_norm_sq_of hf.continuous) (hasCompactSupport_norm_sq hs)
  have hB : Integrable (fun θ : sphere (0 : X) 1 =>
      ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) ((volume : Measure X).toSphere) :=
    integrable_rayIntegral ha hab (continuous_norm_gradVec_sq hf) (hasCompactSupport_norm_gradVec_sq hs)
  -- integrate the raywise bound
  have hsub : 0 ≤ ∫ θ : sphere (0 : X) 1,
      (2 / (a ^ 2 * (b - a)) * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2)
        - ‖f (b • (θ : X))‖ ^ 2) ∂(volume : Measure X).toSphere :=
    integral_nonneg fun θ => sub_nonneg.mpr (hray θ)
  have hsplit := MeasureTheory.integral_sub
    (f := fun θ : sphere (0 : X) 1 =>
      2 / (a ^ 2 * (b - a)) * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2))
    (g := fun θ : sphere (0 : X) 1 => ‖f (b • (θ : X))‖ ^ 2)
    ((hA.const_mul _).add (hB.const_mul _)) hL
  have hgoal : 2 / (a ^ 2 * (b - a)) * (∫ θ : sphere (0 : X) 1,
        (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2) ∂(volume : Measure X).toSphere)
      + 2 * (b - a) / a ^ 2 * (∫ θ : sphere (0 : X) 1,
        (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) ∂(volume : Measure X).toSphere)
      ≤ 2 / (a ^ 2 * (b - a)) * (∫ x in gradedShell a b, ‖f x‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2) := by
    rw [shell_integral_polar ha hab (continuous_norm_sq_of hf.continuous) (hasCompactSupport_norm_sq hs),
      shell_integral_polar ha hab (continuous_norm_gradVec_sq hf) (hasCompactSupport_norm_gradVec_sq hs)]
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

end QW5.S14bT
