import QWMD_Poincare
import QWMD_Shapes
import QWMD_D1
import Mathlib.Analysis.FunctionalSpaces.SobolevInequality
import Mathlib.MeasureTheory.Function.LpSeminorm.LpNorm

/-!
# QW5_S2B_MULTID — `PoincareTest` for bounded domains in dimension at least two

The frozen `PoincareTest C Ω` is the inequality `∫_Ω u^2 ≤ C ∫_Ω ‖∇u‖^2` for every
`u : SmoothCC Ω`. `QWMD_Poincare1` proves it at `E = R`, `Ω = Ioo a b` (the record's interval,
constant `(b-a)^2`). This module proves it for **every bounded measurable `Ω`** in every
finite-dimensional real inner product space of dimension `n = finrank R E ≥ 2`, with an
explicit constant built from the pinned Gagliardo–Nirenberg–Sobolev inequality
`MeasureTheory.eLpNorm_le_eLpNorm_fderiv_of_le` of
`Mathlib.Analysis.FunctionalSpaces.SobolevInequality`.

The two dimension classes are the two admissible exponents:

* `n ≥ 3`: `p = q = 2 < n`, one application of GNS;
* `n = 2`: `p = 1`, `q = 2`, GNS followed by the single Hölder step `L^1 -> L^2` on the finite
  measure `volume.restrict Ω` (`eLpNorm_le_eLpNorm_mul_rpow_measure_univ`).

No geometry of `Ω` enters beyond measurability and boundedness; the ball and the cube are
bounded measurable sets. `d = 1` needs no new argument: the ball and the cube in `R` are
intervals, covered by `poincareTest_interval`.
-/

noncomputable section

open MeasureTheory Filter
open scoped ContDiff ENNReal NNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

set_option maxHeartbeats 1600000

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E}

/-! ## Support of the gradient on a test function -/

theorem grd_of_notMem_tsupport (u : SmoothCC Ω) {x : E} (hx : x ∉ tsupport u.1) :
    grd u.1 x = 0 := by
  rw [grd_def, fderiv_of_notMem_tsupport ℝ hx, map_zero]

theorem support_grd_subset (u : SmoothCC Ω) : (grd u.1).support ⊆ Ω := by
  intro x hx
  by_contra hxΩ
  exact hx (grd_of_notMem_tsupport u (fun h => hxΩ (u.tsupport_subset h)))

theorem support_subset_Ω (u : SmoothCC Ω) : u.1.support ⊆ Ω :=
  (subset_tsupport u.1).trans u.tsupport_subset

/-! ## Integrals over `μΩ Ω` versus `volume`, for functions supported in `Ω` -/

theorem integral_sq_μΩ_eq (u : SmoothCC Ω) :
    (∫ x, u.1 x ^ 2 ∂(μΩ Ω)) = ∫ x, u.1 x ^ 2 ∂(volume : Measure E) := by
  rw [μΩ]
  exact setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by
    simp [image_eq_zero_of_notMem_tsupport (fun h => hx (u.tsupport_subset h))]

theorem integral_grd_sq_μΩ_eq (u : SmoothCC Ω) :
    (∫ x, ‖grd u.1 x‖ ^ 2 ∂(μΩ Ω)) = ∫ x, ‖grd u.1 x‖ ^ 2 ∂(volume : Measure E) := by
  rw [μΩ]
  exact setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by
    have hx' : x ∉ tsupport u.1 := fun h => hx (u.tsupport_subset h)
    simp [grd_of_notMem_tsupport u hx']

/-- A measurable bounded `Ω` carries a finite restricted volume. -/
theorem isFiniteMeasure_of_isBounded (hΩm : MeasurableSet Ω)
    (hΩb : Bornology.IsBounded Ω) : IsFiniteMeasure (μΩ Ω) := by
  obtain ⟨r, hr⟩ := hΩb.subset_closedBall (0 : E)
  exact isFiniteMeasure_restrict_of_subset_compact
    (isCompact_closedBall (0 : E) r) hΩm hr

/-- The `volume` of a bounded set is finite. -/
theorem volume_ne_top_of_isBounded (hΩm : MeasurableSet Ω) (hΩb : Bornology.IsBounded Ω) :
    (volume Ω : ℝ≥0∞) ≠ (⊤ : ℝ≥0∞) := by
  have h : (μΩ Ω) Set.univ < (⊤ : ℝ≥0∞) :=
    (isFiniteMeasure_of_isBounded hΩm hΩb).measure_univ_lt_top
  have h' : (volume Ω : ℝ≥0∞) < (⊤ : ℝ≥0∞) := by
    simpa [μΩ, Measure.restrict_apply_univ] using h
  exact h'.ne

/-! ## Squared `L²` norms as integrals -/

theorem norm_toLp_sq_eq_integral {μ : Measure E} {f : E → ℝ} (hf : MemLp f 2 μ) :
    ‖hf.toLp f‖ ^ 2 = ∫ x, f x ^ 2 ∂μ := by
  rw [lp_norm_sq (hf.toLp f)]
  refine integral_congr_ae ?_
  filter_upwards [MemLp.coeFn_toLp hf] with x hx
  rw [hx, Real.norm_eq_abs, sq_abs]

theorem norm_toLp_sq_eq_integral_vec {μ : Measure E} {g : E → E} (hg : MemLp g 2 μ) :
    ‖hg.toLp g‖ ^ 2 = ∫ x, ‖g x‖ ^ 2 ∂μ := by
  rw [lp_norm_sq (hg.toLp g)]
  refine integral_congr_ae ?_
  filter_upwards [MemLp.coeFn_toLp hg] with x hx
  rw [hx]

/-! ## ENNReal `eLpNorm` estimate to a real norm estimate -/

/-- If `eLpNorm f 2 ≤ K * eLpNorm g 2` then `‖f‖ ≤ K ‖g‖` for the `L²` elements. The two
codomains may differ. -/
theorem norm_toLp_le_of_eLpNorm_le {μ : Measure E} {F G : Type*}
    [NormedAddCommGroup F] [NormedAddCommGroup G]
    {f : E → F} {g : E → G} (hf : MemLp f 2 μ) (hg : MemLp g 2 μ) {K : ℝ≥0}
    (h : eLpNorm f 2 μ ≤ (K : ℝ≥0∞) * eLpNorm g 2 μ) :
    ‖hf.toLp f‖ ≤ (K : ℝ) * ‖hg.toLp g‖ := by
  have hfin : (K : ℝ≥0∞) * eLpNorm g 2 μ ≠ (⊤ : ℝ≥0∞) :=
    ENNReal.mul_ne_top (by simp) hg.eLpNorm_ne_top
  have h' : lpNorm f 2 μ ≤ (K : ℝ) * lpNorm g 2 μ := by
    simpa only [ENNReal.toReal_mul, ENNReal.coe_toReal,
      toReal_eLpNorm hf.aestronglyMeasurable, toReal_eLpNorm hg.aestronglyMeasurable]
      using ENNReal.toReal_mono hfin h
  simpa only [Lp.norm_toLp, MeasureTheory.toReal_eLpNorm hf.aestronglyMeasurable,
    MeasureTheory.toReal_eLpNorm hg.aestronglyMeasurable] using h'

/-! ## `PoincareTest` for `n ≥ 3` -/

/-- **`PoincareTest` for every bounded measurable `Ω`, dimension `n ≥ 3`**, with the explicit
GNS constant `C = (eLpNormLESNormFDerivOfLeConst R volume Ω 2 2)^2`. -/
theorem poincareTest_of_three_le (h3 : 2 < Module.finrank ℝ E) (hΩm : MeasurableSet Ω)
    (hΩb : Bornology.IsBounded Ω) :
    PoincareTest ((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 2 2 : ℝ) ^ 2) Ω := by
  intro u
  have hf : MemLp u.1 2 (volume : Measure E) := u.memLp_volume
  have hgr : MemLp (grd u.1) 2 (volume : Measure E) := u.memLp_grd_volume
  have hcont : ContDiff ℝ 1 u.1 := u.contDiff.of_le (by simp)
  have hgns := eLpNorm_le_eLpNorm_fderiv (μ := (volume : Measure E)) (F := ℝ) (s := Ω)
    (u := u.1) hcont (support_subset_Ω u) (p := (2 : ℝ≥0)) (by norm_num)
    (by exact_mod_cast h3) hΩb
  have hcongr : eLpNorm (fderiv ℝ u.1) 2 (volume : Measure E) =
      eLpNorm (grd u.1) 2 (volume : Measure E) :=
    eLpNorm_congr_norm_ae (Filter.Eventually.of_forall fun x => (norm_grd u.1 x).symm)
  have hE : eLpNorm u.1 2 (volume : Measure E) ≤
      (eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 2 2 : ℝ≥0∞) *
        eLpNorm (grd u.1) 2 (volume : Measure E) := by
    simpa [hcongr] using hgns
  have hnorm : ‖hf.toLp u.1‖ ≤
      (eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 2 2 : ℝ) *
        ‖hgr.toLp (grd u.1)‖ :=
    norm_toLp_le_of_eLpNorm_le hf hgr hE
  have hsq : ‖hf.toLp u.1‖ ^ 2 ≤
      ((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 2 2 : ℝ) *
        ‖hgr.toLp (grd u.1)‖) ^ 2 :=
    pow_le_pow_left₀ (norm_nonneg _) hnorm 2
  have hleft : ‖hf.toLp u.1‖ ^ 2 = ∫ x, u.1 x ^ 2 ∂(volume : Measure E) :=
    norm_toLp_sq_eq_integral hf
  have hright : ‖hgr.toLp (grd u.1)‖ ^ 2 =
      ∫ x, ‖grd u.1 x‖ ^ 2 ∂(volume : Measure E) :=
    norm_toLp_sq_eq_integral_vec hgr
  have hmain : (∫ x, u.1 x ^ 2 ∂(volume : Measure E)) ≤
      ((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 2 2 : ℝ) ^ 2) *
        ∫ x, ‖grd u.1 x‖ ^ 2 ∂(volume : Measure E) := by
    calc (∫ x, u.1 x ^ 2 ∂(volume : Measure E)) = ‖hf.toLp u.1‖ ^ 2 := hleft.symm
      _ ≤ ((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 2 2 : ℝ) *
            ‖hgr.toLp (grd u.1)‖) ^ 2 := hsq
      _ = ((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 2 2 : ℝ) ^ 2) *
            ‖hgr.toLp (grd u.1)‖ ^ 2 := by ring
      _ = ((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 2 2 : ℝ) ^ 2) *
            ∫ x, ‖grd u.1 x‖ ^ 2 ∂(volume : Measure E) := by rw [hright]
  rw [integral_sq_μΩ_eq u, integral_grd_sq_μΩ_eq u]
  exact hmain

/-! ## `PoincareTest` for `n = 2` -/

/-- **`PoincareTest` for every bounded measurable `Ω`, dimension `n = 2`**, with the explicit
constant `C = (C1 * vol(Ω)^(1/2))^2`, `C1 = eLpNormLESNormFDerivOfLeConst R volume Ω 1 2`. -/
theorem poincareTest_of_finrank_two (h2 : Module.finrank ℝ E = 2) (hΩm : MeasurableSet Ω)
    (hΩb : Bornology.IsBounded Ω) :
    PoincareTest
      (((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ) *
        (volume Ω).toReal ^ (1 / 2 : ℝ)) ^ 2) Ω := by
  intro u
  have hf : MemLp u.1 2 (volume : Measure E) := u.memLp_volume
  have hgr : MemLp (grd u.1) 2 (volume : Measure E) := u.memLp_grd_volume
  have hcont : ContDiff ℝ 1 u.1 := u.contDiff.of_le (by simp)
  -- GNS at p = 1, q = 2
  have hgns := eLpNorm_le_eLpNorm_fderiv_of_le (μ := (volume : Measure E)) (F := ℝ) (s := Ω)
    (u := u.1) (p := (1 : ℝ≥0)) (q := (2 : ℝ≥0)) hcont (support_subset_Ω u)
    (by norm_num) (by rw [h2]; norm_num) (by rw [h2]; norm_num) hΩb
  have hcongr : eLpNorm (fderiv ℝ u.1) 1 (volume : Measure E) =
      eLpNorm (grd u.1) 1 (volume : Measure E) :=
    eLpNorm_congr_norm_ae (Filter.Eventually.of_forall fun x => (norm_grd u.1 x).symm)
  have hres1 : eLpNorm (grd u.1) 1 (volume.restrict Ω) =
      eLpNorm (grd u.1) 1 (volume : Measure E) :=
    eLpNorm_restrict_eq_of_support_subset (support_grd_subset u)
  have hres2 : eLpNorm (grd u.1) 2 (volume.restrict Ω) =
      eLpNorm (grd u.1) 2 (volume : Measure E) :=
    eLpNorm_restrict_eq_of_support_subset (support_grd_subset u)
  have hV : (volume Ω : ℝ≥0∞) ≠ (⊤ : ℝ≥0∞) := volume_ne_top_of_isBounded hΩm hΩb
  -- Hölder, `L^1 -> L^2`, on the finite measure `volume.restrict Ω`
  have hholder : eLpNorm (grd u.1) 1 (volume : Measure E) ≤
      eLpNorm (grd u.1) 2 (volume : Measure E) * (volume Ω : ℝ≥0∞) ^ (1 / 2 : ℝ) := by
    have h := eLpNorm_le_eLpNorm_mul_rpow_measure_univ
      (μ := (volume.restrict Ω : Measure E)) (f := grd u.1)
      (p := (1 : ℝ≥0∞)) (q := (2 : ℝ≥0∞)) (by norm_num)
      hgr.aestronglyMeasurable.restrict
    rw [Measure.restrict_apply_univ] at h
    have hexp : (1 : ℝ) / (1 : ℝ≥0∞).toReal - 1 / (2 : ℝ≥0∞).toReal = (1 : ℝ) / 2 := by
      norm_num
    rw [hexp] at h
    rwa [hres1, hres2] at h
  let s : ℝ≥0 := ⟨(volume Ω).toReal ^ (1 / 2 : ℝ),
    Real.rpow_nonneg (ENNReal.toReal_nonneg (a := volume Ω)) (1 / 2 : ℝ)⟩
  have hE : eLpNorm u.1 2 (volume : Measure E) ≤
      ((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ≥0) * s :
        ℝ≥0∞) * eLpNorm (grd u.1) 2 (volume : Measure E) := by
    have hC : (((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ≥0) * s :
        ℝ≥0) : ℝ≥0∞) =
        (eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ≥0∞) *
          (volume Ω : ℝ≥0∞) ^ (1 / 2 : ℝ) := by
      rw [ENNReal.coe_mul]
      congr 1
      rw [show (s : ℝ≥0∞) = ENNReal.ofReal ((volume Ω).toReal ^ (1 / 2 : ℝ)) from
        (ENNReal.ofReal_coe_nnreal (p := s)).symm]
      rw [← ENNReal.ofReal_rpow_of_nonneg (ENNReal.toReal_nonneg (a := volume Ω))
        (by norm_num : (0 : ℝ) ≤ 1 / 2)]
      rw [ENNReal.ofReal_toReal hV]
    rw [← ENNReal.coe_mul, hC]
    calc eLpNorm u.1 2 (volume : Measure E)
        ≤ (eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ≥0∞) *
            eLpNorm (fderiv ℝ u.1) 1 (volume : Measure E) := hgns
      _ = (eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ≥0∞) *
            eLpNorm (grd u.1) 1 (volume : Measure E) := by rw [hcongr]
      _ ≤ (eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ≥0∞) *
            (eLpNorm (grd u.1) 2 (volume : Measure E) *
              (volume Ω : ℝ≥0∞) ^ (1 / 2 : ℝ)) := by
          gcongr
      _ = ((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ≥0∞) *
            (volume Ω : ℝ≥0∞) ^ (1 / 2 : ℝ)) *
              eLpNorm (grd u.1) 2 (volume : Measure E) := by ring
  have hscoe : (s : ℝ) = (volume Ω).toReal ^ (1 / 2 : ℝ) := rfl
  have hnorm : ‖hf.toLp u.1‖ ≤
      ((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ) *
        (volume Ω).toReal ^ (1 / 2 : ℝ)) * ‖hgr.toLp (grd u.1)‖ := by
    have h := norm_toLp_le_of_eLpNorm_le hf hgr hE
    simpa only [NNReal.coe_mul, hscoe] using h
  have hsq : ‖hf.toLp u.1‖ ^ 2 ≤
      (((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ) *
        (volume Ω).toReal ^ (1 / 2 : ℝ)) * ‖hgr.toLp (grd u.1)‖) ^ 2 :=
    pow_le_pow_left₀ (norm_nonneg _) hnorm 2
  have hleft : ‖hf.toLp u.1‖ ^ 2 = ∫ x, u.1 x ^ 2 ∂(volume : Measure E) :=
    norm_toLp_sq_eq_integral hf
  have hright : ‖hgr.toLp (grd u.1)‖ ^ 2 =
      ∫ x, ‖grd u.1 x‖ ^ 2 ∂(volume : Measure E) :=
    norm_toLp_sq_eq_integral_vec hgr
  have hmain : (∫ x, u.1 x ^ 2 ∂(volume : Measure E)) ≤
      (((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ) *
        (volume Ω).toReal ^ (1 / 2 : ℝ)) ^ 2) *
        ∫ x, ‖grd u.1 x‖ ^ 2 ∂(volume : Measure E) := by
    calc (∫ x, u.1 x ^ 2 ∂(volume : Measure E)) = ‖hf.toLp u.1‖ ^ 2 := hleft.symm
      _ ≤ (((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ) *
            (volume Ω).toReal ^ (1 / 2 : ℝ)) * ‖hgr.toLp (grd u.1)‖) ^ 2 := hsq
      _ = (((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ) *
            (volume Ω).toReal ^ (1 / 2 : ℝ)) ^ 2) *
            ‖hgr.toLp (grd u.1)‖ ^ 2 := by ring
      _ = (((eLpNormLESNormFDerivOfLeConst ℝ (volume : Measure E) Ω 1 2 : ℝ) *
            (volume Ω).toReal ^ (1 / 2 : ℝ)) ^ 2) *
            ∫ x, ‖grd u.1 x‖ ^ 2 ∂(volume : Measure E) := by rw [hright]
  rw [integral_sq_μΩ_eq u, integral_grd_sq_μΩ_eq u]
  exact hmain

/-! ## The combined statement and the resulting minimiser theorem -/

/-- **`PoincareTest` for every bounded measurable `Ω`**, in every dimension `n ≥ 2`: the
constant is the one of `poincareTest_of_three_le` for `n ≥ 3`, and that of
`poincareTest_of_finrank_two` for `n = 2`. -/
theorem exists_poincareTest_of_bounded (h2 : 2 ≤ Module.finrank ℝ E)
    (hΩm : MeasurableSet Ω) (hΩb : Bornology.IsBounded Ω) :
    ∃ C : ℝ, 0 ≤ C ∧ PoincareTest C Ω := by
  rcases lt_or_ge 2 (Module.finrank ℝ E) with h3 | hle
  · exact ⟨_, sq_nonneg _, poincareTest_of_three_le h3 hΩm hΩb⟩
  · have hEq : Module.finrank ℝ E = 2 := le_antisymm hle h2
    exact ⟨_, sq_nonneg _, poincareTest_of_finrank_two hEq hΩm hΩb⟩

/-- **`ExistsUniqueMin` for every bounded measurable `Ω`**, dimension `n ≥ 2`: the direct
method with the Poincare input of this module and the unconditional `WeakSeqCompact`. -/
theorem existsUniqueMin_of_bounded (h2 : 2 ≤ Module.finrank ℝ E) (hΩm : MeasurableSet Ω)
    (hΩb : Bornology.IsBounded Ω) (K : SOB1.Coef) (ell : H Ω →L[ℝ] ℝ) :
    ExistsUniqueMin K Ω ell := by
  obtain ⟨C, hC0, hC⟩ := exists_poincareTest_of_bounded h2 hΩm hΩb
  exact existsUniqueMin_of_poincare K hC hC0 (isFiniteMeasure_of_isBounded hΩm hΩb) ell

/-! ## Explicitly: the ball and the cube in `R^d`, `d = 2, 3` -/

/-- **The ball**: `ExistsUniqueMin` on `Metric.ball c r` in dimension `n ≥ 2`. -/
theorem existsUniqueMin_ball (h2 : 2 ≤ Module.finrank ℝ E) (c : E) (r : ℝ)
    (K : SOB1.Coef) (ell : H (Metric.ball c r) →L[ℝ] ℝ) :
    ExistsUniqueMin K (Metric.ball c r) ell :=
  existsUniqueMin_of_bounded h2 measurableSet_ball Metric.isBounded_ball K ell

/-- **The closed ball**: `ExistsUniqueMin` on `Metric.closedBall c r`. -/
theorem existsUniqueMin_closedBall (h2 : 2 ≤ Module.finrank ℝ E) (c : E) (r : ℝ)
    (K : SOB1.Coef) (ell : H (Metric.closedBall c r) →L[ℝ] ℝ) :
    ExistsUniqueMin K (Metric.closedBall c r) ell :=
  existsUniqueMin_of_bounded h2 measurableSet_closedBall (isCompact_closedBall c r).isBounded K ell

/-- **The cube** `[0,L]^d` in `EuclideanSpace R (Fin d)`: `ExistsUniqueMin` for `d ≥ 2`.
The cube is the image under `EuclideanSpace.equiv` of the compact product of the intervals
`[0,L]`, hence compact, measurable and bounded. -/
theorem existsUniqueMin_cube {d : ℕ} (hd : 2 ≤ d) (L : ℝ) (K : SOB1.Coef)
    (ell : H ((EuclideanSpace.equiv (Fin d) ℝ).symm '' Set.pi Set.univ
      (fun _ : Fin d => Set.Icc (0 : ℝ) L)) →L[ℝ] ℝ) :
    ExistsUniqueMin K ((EuclideanSpace.equiv (Fin d) ℝ).symm '' Set.pi Set.univ
      (fun _ : Fin d => Set.Icc (0 : ℝ) L)) ell := by
  have hbox : IsCompact (Set.pi Set.univ (fun _ : Fin d => Set.Icc (0 : ℝ) L)) :=
    isCompact_univ_pi fun _ => isCompact_Icc
  have hK : IsCompact ((EuclideanSpace.equiv (Fin d) ℝ).symm '' Set.pi Set.univ
      (fun _ : Fin d => Set.Icc (0 : ℝ) L)) :=
    hbox.image (EuclideanSpace.equiv (Fin d) ℝ).symm.continuous
  refine existsUniqueMin_of_bounded ?_ hK.isClosed.measurableSet hK.isBounded K ell
  simpa using hd

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
