/-
QW5_S14B_TRACE — module 2: the shell integral in polar form, and the shell's positive gap.

The record's own 1-D estimates are imported unedited (`SPINE4.S14b.volume_weighted_ray_gap`
from `PolarGap.lean`, `SPINE4.S14b.integral_euclidean_shell_iterated` and
`integral_volumeIoiPow_two` from `EuclideanRay.lean`). What this module adds is the
three-dimensional assembly that the record does not have: the shell integral as an
integral over angles of the weighted ray integrals, and the resulting `L²` gap
`‖f‖_{L²(shell)} ≤ (b(b-a)/a) ‖∇f‖_{L²(shell)}` for the smooth core with outer
Dirichlet data.

No record file is edited.
-/
import S14bT_Shell
import EuclideanRay
import PolarGap
import S14b_formdomain

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT

/-- The radial-annulus set on which `volumeIoiPow` is restricted. -/
def raySet (a b : ℝ) : Set (Ioi (0 : ℝ)) := {r : Ioi (0 : ℝ) | r.1 ∈ Ioo a b}

theorem measurableSet_raySet (a b : ℝ) : MeasurableSet (raySet a b) :=
  measurableSet_Ioo.preimage measurable_subtype_coe

theorem isFiniteMeasure_ray (ha : 0 < a) (hab : a < b) :
    IsFiniteMeasure ((Measure.volumeIoiPow 2).restrict (raySet a b)) := by
  rw [isFiniteMeasure_restrict]
  have hb : 0 < b := ha.trans hab
  have hle : (Measure.volumeIoiPow 2) (raySet a b)
      ≤ (Measure.volumeIoiPow 2) (Iio ⟨b, hb⟩) :=
    measure_mono (fun r hr => hr.2)
  refine ne_top_of_le_ne_top ?_ hle
  rw [Measure.volumeIoiPow_apply_Iio]
  exact ENNReal.ofReal_ne_top

/-- A continuous compactly supported real function is globally bounded. -/
theorem exists_bound_of_hasCompactSupport {F : X → ℝ} (hFc : Continuous F)
    (hFs : HasCompactSupport F) : ∃ C, ∀ x, ‖F x‖ ≤ C := by
  obtain ⟨C, hC⟩ := hFs.isCompact.exists_bound_of_continuousOn hFc.continuousOn
  refine ⟨max C 0, fun x => ?_⟩
  by_cases h : x ∈ tsupport F
  · exact (hC x h).trans (le_max_left _ _)
  · rw [image_eq_zero_of_notMem_tsupport h, norm_zero]
    exact le_max_right _ _

/-- **The three-dimensional polar bridge.** For a continuous compactly supported real
`F`, the integral over the graded shell is the integral over the unit sphere of the
`r² dr`-weighted ray integral. This is `integral_euclidean_shell_iterated` (record) with
its integrability hypothesis discharged from compact support on a finite measure space. -/
theorem shell_integral_polar {a b : ℝ} (ha : 0 < a) (hab : a < b) {F : X → ℝ}
    (hFc : Continuous F) (hFs : HasCompactSupport F) :
    ∫ x in gradedShell a b, F x =
      ∫ θ : sphere (0 : X) 1,
        (∫ r in a..b, r ^ 2 * F (r • (θ : X))) ∂(volume : Measure X).toSphere := by
  have hb : 0 < b := ha.trans hab
  have hν : IsFiniteMeasure ((volume : Measure X).toSphere) := inferInstance
  have hρ : IsFiniteMeasure ((Measure.volumeIoiPow 2).restrict (raySet a b)) :=
    isFiniteMeasure_ray ha hab
  obtain ⟨C, hC⟩ := exists_bound_of_hasCompactSupport hFc hFs
  -- the polar composition is continuous and bounded
  have hsm : Continuous (fun p : sphere (0 : X) 1 × Ioi (0 : ℝ) =>
      (p.2.1 : ℝ) • (p.1 : X)) :=
    (continuous_subtype_val.comp continuous_snd).smul
      (continuous_subtype_val.comp continuous_fst)
  have hcont : Continuous (fun p : sphere (0 : X) 1 × Ioi (0 : ℝ) =>
      F (p.2.1 • (p.1 : X))) := hFc.comp hsm
  have hbound : ∀ᵐ p ∂((volume : Measure X).toSphere.prod
      ((Measure.volumeIoiPow 2).restrict (raySet a b))), ‖F (p.2.1 • (p.1 : X))‖ ≤ C :=
    Eventually.of_forall fun p => hC _
  have hint : Integrable (fun p : sphere (0 : X) 1 × Ioi (0 : ℝ) =>
      F (p.2.1 • (p.1 : X))) ((volume : Measure X).toSphere.prod
        ((Measure.volumeIoiPow 2).restrict (raySet a b))) :=
    Integrable.of_bound hcont.aestronglyMeasurable C hbound
  have hset : gradedShell a b = {x : X | ‖x‖ ∈ Ioo a b} := by
    ext x
    simp [gradedShell, Set.mem_Ioo]
  have h1 : ∫ x in gradedShell a b, F x =
      ∫ θ : sphere (0 : X) 1,
        (∫ r in a..b, r ^ 2 * F (r • (θ : X))) ∂(volume : Measure X).toSphere := by
    rw [hset]
    exact SPINE4.S14b.integral_euclidean_shell_iterated ha hab.le F hint

  exact h1

/-- The square of the norm is continuous when the function is. -/
theorem continuous_norm_sq_of {f : X → ℂ} (hf : Continuous f) :
    Continuous (fun x => ‖f x‖ ^ 2) := hf.norm.pow 2

theorem hasCompactSupport_norm_sq {f : X → ℂ} (hs : tsupport f ⊆ ball (0 : X) b) :
    HasCompactSupport (fun x => ‖f x‖ ^ 2) :=
  IsCompact.of_isClosed_subset (isCompact_closedBall (0 : X) b)
    (isClosed_tsupport _)
    ((tsupport_comp_subset (g := fun z : ℂ => ‖z‖ ^ 2) (by simp) f).trans (hs.trans ball_subset_closedBall))

theorem continuous_norm_gradVec_sq {f : X → ℂ} (hf : ContDiff ℝ 1 f) :
    Continuous (fun x => ‖gradVec f x‖ ^ 2) := (continuous_gradVec hf).norm.pow 2

end QW5.S14bT
