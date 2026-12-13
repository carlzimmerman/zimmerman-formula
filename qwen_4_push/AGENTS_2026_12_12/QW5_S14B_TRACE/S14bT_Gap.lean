/-
QW5_S14B_TRACE — module 3: the shell's positive gap, `‖f‖_{L²} ≤ (b(b-a)/a) ‖∇f‖_{L²}`.

This is the estimate that makes the inclusion `J` of the form domain into `L²(shell)`
bounded, and (with it) the gradient norm a genuine norm on the core.

No record file is edited.
-/
import S14bT_Polar

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT

/-! ## Integrability of the weighted ray integrals -/

/-- The polar composition of a continuous compactly supported `F` is integrable on the
product `S² × (a,b)`. -/
theorem integrable_polar_comp {a b : ℝ} (ha : 0 < a) (hab : a < b) {F : X → ℝ}
    (hFc : Continuous F) (hFs : HasCompactSupport F) :
    Integrable (fun p : sphere (0 : X) 1 × Ioi (0 : ℝ) => F (p.2.1 • (p.1 : X)))
      ((volume : Measure X).toSphere.prod
        ((Measure.volumeIoiPow 2).restrict (raySet a b))) := by
  haveI : IsFiniteMeasure ((volume : Measure X).toSphere) := inferInstance
  haveI : IsFiniteMeasure ((Measure.volumeIoiPow 2).restrict (raySet a b)) :=
    isFiniteMeasure_ray ha hab
  obtain ⟨C, hC⟩ := exists_bound_of_hasCompactSupport hFc hFs
  have hsm : Continuous (fun p : sphere (0 : X) 1 × Ioi (0 : ℝ) =>
      (p.2.1 : ℝ) • (p.1 : X)) :=
    (continuous_subtype_val.comp continuous_snd).smul
      (continuous_subtype_val.comp continuous_fst)
  exact Integrable.of_bound (hFc.comp hsm).aestronglyMeasurable C
    (Eventually.of_forall fun p => hC _)

/-- **The weighted ray integral is `L¹` in the angle**, with the `r² dr` weight. -/
theorem integrable_rayIntegral {a b : ℝ} (ha : 0 < a) (hab : a < b) {F : X → ℝ}
    (hFc : Continuous F) (hFs : HasCompactSupport F) :
    Integrable (fun θ : sphere (0 : X) 1 =>
        (∫ r in a..b, r ^ 2 * F (r • (θ : X)))) (volume : Measure X).toSphere := by
  haveI : IsFiniteMeasure ((volume : Measure X).toSphere) := inferInstance
  have hint := integrable_polar_comp ha hab hFc hFs
  refine (hint.integral_prod_left).congr (Eventually.of_forall fun θ => ?_)
  exact SPINE4.S14b.integral_volumeIoiPow_two ha hab.le (fun r => F (r • (θ : X)))

theorem hasCompactSupport_norm_gradVec_sq {f : X → ℂ} (hs : tsupport f ⊆ ball (0 : X) b) :
    HasCompactSupport (fun x => ‖gradVec f x‖ ^ 2) :=
  IsCompact.of_isClosed_subset (isCompact_closedBall (0 : X) b) (isClosed_tsupport _)
    ((tsupport_comp_subset (g := fun z : EuclideanSpace ℂ (Fin 3) => ‖z‖ ^ 2) (by simp)
      (gradVec f)).trans (tsupport_gradVec_subset.trans (hs.trans ball_subset_closedBall)))

/-! ## The gap -/

/-- **The graded shell's positive gap.** For a `C¹` function with outer Dirichlet data
(`tsupport f ⊆ ball 0 b`, so `f` vanishes on the outer face), the `L²` norm over the shell
is bounded by the gradient norm with the shell's own constant `b(b-a)/a`:

`∫_shell ‖f‖² ≤ (b(b-a)/a)² ∫_shell ‖∇f‖²`.

This is the three-dimensional integration of the record's graded ray gap
(`SPINE4.S14b.volume_weighted_ray_gap`), and the reason the shell is the graded one: on
`R³` there is no such positive constant. -/
theorem shell_gap {a b : ℝ} (ha : 0 < a) (hab : a < b) {f : X → ℂ}
    (hf : ContDiff ℝ 1 f) (hs : tsupport f ⊆ ball (0 : X) b) :
    ∫ x in gradedShell a b, ‖f x‖ ^ 2
      ≤ (b * (b - a) / a) ^ 2 * ∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2 := by
  have hb : 0 < b := ha.trans hab
  have hν : IsFiniteMeasure ((volume : Measure X).toSphere) := inferInstance
  -- polar forms of the two shell integrals
  have hA := shell_integral_polar ha hab (continuous_norm_sq_of hf.continuous)
    (hasCompactSupport_norm_sq hs)
  have hB := shell_integral_polar ha hab (continuous_norm_gradVec_sq hf)
    (hasCompactSupport_norm_gradVec_sq hs)
  rw [hA, hB]
  -- the two families of ray integrals are integrable in the angle
  have hIA : Integrable (fun θ : sphere (0 : X) 1 =>
      ∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2) (volume : Measure X).toSphere :=
    integrable_rayIntegral ha hab (continuous_norm_sq_of hf.continuous)
      (hasCompactSupport_norm_sq hs)
  have hIB : Integrable (fun θ : sphere (0 : X) 1 =>
      ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2)
      (volume : Measure X).toSphere :=
    integrable_rayIntegral ha hab (continuous_norm_gradVec_sq hf)
      (hasCompactSupport_norm_gradVec_sq hs)
  -- the raywise gap, with the derivative controlled by the gradient carrier
  have hray : ∀ θ : sphere (0 : X) 1,
      (a ^ 2 / (b ^ 2 * (b - a) ^ 2)) * (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
        ≤ ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2 := by
    intro θ
    have hθ1 : ‖(θ : X)‖ = 1 := by
      simpa only [mem_sphere, dist_zero_right] using θ.property
    have hzero : f (b • (θ : X)) = 0 := by
      apply image_eq_zero_of_notMem_tsupport
      intro hmem
      have hb' : ‖b • (θ : X)‖ = b := by
        rw [norm_smul, Real.norm_eq_abs, abs_of_pos hb, hθ1, mul_one]
      have := hs hmem
      rw [mem_ball, dist_zero_right, hb'] at this
      exact lt_irrefl _ this
    have hderiv : ∀ r ∈ uIcc a b, HasDerivAt (fun r => f (r • (θ : X)))
        (fderiv ℝ f (r • (θ : X)) (θ : X)) r :=
      fun r _ => SPINE4.S14b.hasDerivAt_on_ray (θ : X) r (hf.differentiable (by simp) _)
    have hraycont : Continuous (fun r : ℝ => r • (θ : X)) :=
      continuous_id.smul continuous_const
    have hcu : Continuous (fun r => f (r • (θ : X))) := hf.continuous.comp hraycont
    have hcu' : Continuous (fun r => fderiv ℝ f (r • (θ : X)) (θ : X)) :=
      (hf.continuous_fderiv (by simp)).comp hraycont |>.clm_apply continuous_const
    refine (SPINE4.S14b.volume_weighted_ray_gap hab ha hderiv hcu hcu' hzero).trans ?_
    refine intervalIntegral.integral_mono_on hab.le
      (Continuous.intervalIntegrable
        ((continuous_id.pow 2).mul ((hcu'.norm).pow 2)) a b)
      (Continuous.intervalIntegrable
        ((continuous_id.pow 2).mul (((continuous_gradVec hf).comp hraycont).norm.pow 2)) a b) ?_
    intro r _
    have hle := norm_fderiv_apply_le (u := f) (r • (θ : X)) (θ : X)
    rw [hθ1, one_mul] at hle
    have h1 : ‖fderiv ℝ f (r • (θ : X)) (θ : X)‖ ^ 2 ≤ ‖gradVec f (r • (θ : X))‖ ^ 2 := by
      have := norm_nonneg (gradVec f (r • (θ : X)) : EuclideanSpace ℂ (Fin 3))
      nlinarith [hle, norm_nonneg (fderiv ℝ f (r • (θ : X)) (θ : X))]
    have h2 : 0 ≤ r ^ 2 := sq_nonneg r
    nlinarith [h1, h2]
  -- integrate the raywise gap over the sphere
  have hmul : (a ^ 2 / (b ^ 2 * (b - a) ^ 2)) *
      (∫ θ : sphere (0 : X) 1, (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
        ∂(volume : Measure X).toSphere)
      = ∫ θ : sphere (0 : X) 1,
          (a ^ 2 / (b ^ 2 * (b - a) ^ 2)) *
            (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
          ∂(volume : Measure X).toSphere :=
    (MeasureTheory.integral_const_mul _ _).symm
  have hmono : (a ^ 2 / (b ^ 2 * (b - a) ^ 2)) *
      (∫ θ : sphere (0 : X) 1, (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
        ∂(volume : Measure X).toSphere)
      ≤ ∫ θ : sphere (0 : X) 1, (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2)
        ∂(volume : Measure X).toSphere := by
    rw [hmul]
    have hsub : 0 ≤ ∫ θ : sphere (0 : X) 1,
        ((∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2) -
          (a ^ 2 / (b ^ 2 * (b - a) ^ 2)) *
            (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2))
        ∂(volume : Measure X).toSphere :=
      integral_nonneg fun θ => sub_nonneg.mpr (hray θ)
    have hsplit := MeasureTheory.integral_sub
      (f := fun θ : sphere (0 : X) 1 =>
        ∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2)
      (g := fun θ : sphere (0 : X) 1 =>
        (a ^ 2 / (b ^ 2 * (b - a) ^ 2)) * ∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
      hIB (hIA.const_mul (a ^ 2 / (b ^ 2 * (b - a) ^ 2)))
    linarith [hsub, hsplit]
  -- conclude
  have hcpos : 0 < a ^ 2 / (b ^ 2 * (b - a) ^ 2) := by positivity
  have hcast : (b * (b - a) / a) ^ 2 = (a ^ 2 / (b ^ 2 * (b - a) ^ 2))⁻¹ := by
    rw [inv_div]
    field_simp
  rw [hcast]
  have hstep : (a ^ 2 / (b ^ 2 * (b - a) ^ 2))⁻¹ *
      ((a ^ 2 / (b ^ 2 * (b - a) ^ 2)) *
        (∫ θ : sphere (0 : X) 1, (∫ r in a..b, r ^ 2 * ‖f (r • (θ : X))‖ ^ 2)
          ∂(volume : Measure X).toSphere))
      ≤ (a ^ 2 / (b ^ 2 * (b - a) ^ 2))⁻¹ *
        (∫ θ : sphere (0 : X) 1, (∫ r in a..b, r ^ 2 * ‖gradVec f (r • (θ : X))‖ ^ 2)
          ∂(volume : Measure X).toSphere) :=
    mul_le_mul_of_nonneg_left hmono (inv_nonneg.mpr hcpos.le)
  rwa [← mul_assoc, inv_mul_cancel₀ hcpos.ne', one_mul] at hstep

end QW5.S14bT
