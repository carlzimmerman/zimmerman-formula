import LCC28_Setting

/-!
# LCC28, part 2: sums over space as sums over directions and distances

`dirs` is the surface measure of the unit sphere: 4 pi in all. A sum over the far zone is a sum over directions of sums along rays with
the weight r². A patch of directions of radius 1/5 holds at least one part in 8000 of all directions, wherever it lies.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ENNReal

namespace LCC28

noncomputable section

/-- the directions: all places at distance one from the middle -/
abbrev Dir := sphere (0 : Space) 1

/-- how many directions there are in a set of directions: its surface on the unit sphere -/
def dirs : Measure Dir := (volume : Measure Space).toSphere

instance : IsFiniteMeasure dirs := by unfold dirs; infer_instance

/-- a direction has length one -/
theorem dir_norm (w : Dir) : ‖(w : Space)‖ = 1 := norm_eq_of_mem_sphere w

/-- 4 pi directions in all -/
theorem dirs_univ : dirs univ = ENNReal.ofReal (4 * Real.pi) := by
  rw [dirs, Measure.toSphere_apply_univ, EuclideanSpace.volume_ball_fin_three, finrank_euclideanSpace, Fintype.card_fin]
  rw [ENNReal.ofReal_one, one_pow, one_mul, ← ENNReal.ofReal_natCast, ← ENNReal.ofReal_mul (by norm_num)]
  congr 1; push_cast; ring

/-- a patch of radius 1/5 is at least one part in 8000 of all directions -/
theorem patch (w : Dir) : ENNReal.ofReal (4 * Real.pi / 8000) ≤ dirs (ball w (1 / 5)) := by
  have h := Measure.toSphereBallBound_mul_measure_unitBall_le_toSphere_ball (volume : Measure Space) (ε := 1 / 5) (by norm_num) w
  refine le_trans (le_of_eq ?_) h
  rw [EuclideanSpace.volume_ball_fin_three, finrank_euclideanSpace, Fintype.card_fin, ENNReal.ofReal_one, one_pow, one_mul,
    Measure.toSphereBallBound, ite_eq_left ⟨by norm_num, by norm_num⟩]
  have e : min (Real.toNNReal (1 / 5)) 2 = Real.toNNReal (1 / 5) := by
    rw [min_eq_left]
    rw [show (2 : NNReal) = Real.toNNReal 2 by simp]
    exact Real.toNNReal_le_toNNReal (by norm_num)
  have e2 : ((3 : ℕ) * (min (Real.toNNReal (1 / 5)) 2 / 4) ^ 3 : NNReal) = Real.toNNReal (3 / 8000) := by
    rw [e]
    apply NNReal.coe_injective
    push_cast
    rw [Real.coe_toNNReal _ (by norm_num), Real.coe_toNNReal _ (by norm_num)]
    norm_num
  rw [e2, ENNReal.ofNNReal_toNNReal, ← ENNReal.ofReal_mul (by norm_num)]
  congr 1; ring

/-- the middle taken out, space is directions times distances, a distance r with the weight r² -/
theorem polar_map : MeasurePreserving (homeomorphUnitSphereProd Space) (Measure.comap Subtype.val (volume : Measure Space))
    (dirs.prod (Measure.volumeIoiPow 2)) := by
  have h := (volume : Measure Space).measurePreserving_homeomorphUnitSphereProd
  rwa [show Module.finrank ℝ Space - 1 = 2 by rw [finrank_euclideanSpace, Fintype.card_fin]] at h

/-- from its direction and its distance one gets a place back -/
theorem polar_back (x : ({0}ᶜ : Set Space)) :
    (((homeomorphUnitSphereProd Space x).2 : ℝ)) • ((homeomorphUnitSphereProd Space x).1 : Space) = x := by
  have h : ((homeomorphUnitSphereProd Space).symm (homeomorphUnitSphereProd Space x) : Space) = x := by
    rw [Homeomorph.symm_apply_apply]
  rwa [homeomorphUnitSphereProd_symm_apply_coe] at h

/-- a sum over all space but the middle is a sum over directions and distances -/
theorem polar_all {G : Space → ℝ≥0∞} (hG : AEMeasurable G volume) :
    AEMeasurable (fun p : Dir × Ioi (0 : ℝ) => G ((p.2 : ℝ) • (p.1 : Space))) (dirs.prod (Measure.volumeIoiPow 2)) ∧
    ∫⁻ x in ({0}ᶜ : Set Space), G x = ∫⁻ p, G ((p.2 : ℝ) • (p.1 : Space)) ∂(dirs.prod (Measure.volumeIoiPow 2)) := by
  have hm0 : MeasurableSet ({0}ᶜ : Set Space) := (measurableSet_singleton 0).compl
  have he := (homeomorphUnitSphereProd Space).measurableEmbedding
  have e : (fun p : Dir × Ioi (0 : ℝ) => G ((p.2 : ℝ) • (p.1 : Space))) ∘ homeomorphUnitSphereProd Space
      = fun x : ({0}ᶜ : Set Space) => G x := funext fun x => congrArg G (polar_back x)
  constructor
  · rw [← polar_map.aemeasurable_comp_iff he, e]
    exact (aemeasurable_restrict_iff_comap_subtype hm0).mp hG.restrict
  · rw [← lintegral_subtype_comap hm0, ← polar_map.lintegral_comp_emb he]
    exact lintegral_congr fun x => (congrFun e x).symm

/-- the sum over distances with the weight r², written out -/
theorem weight (h : ℝ → ℝ≥0∞) :
    ∫⁻ r : Ioi (0 : ℝ), h r ∂(Measure.volumeIoiPow 2) = ∫⁻ r in Ioi (0 : ℝ), ENNReal.ofReal (r ^ 2) * h r := by
  have hd : Measurable fun r : Ioi (0 : ℝ) => ENNReal.ofReal ((r : ℝ) ^ 2) := by fun_prop
  rw [Measure.volumeIoiPow, lintegral_withDensity_eq_lintegral_mul_non_measurable _ hd
    (ae_of_all _ fun _ => ENNReal.ofReal_lt_top)]
  exact lintegral_subtype_comap measurableSet_Ioi fun r : ℝ => ENNReal.ofReal (r ^ 2) * h r

/-- **Polar coordinates.** -/
theorem lintegral_polar {R : ℝ} (hR : 0 ≤ R) {g : Space → ℝ≥0∞} (hg : AEMeasurable g (volume.restrict (far R))) :
    ∫⁻ x in far R, g x = ∫⁻ w, (∫⁻ r in Ioi R, ENNReal.ofReal (r ^ 2) * g (r • (w : Space))) ∂dirs := by
  have hm : MeasurableSet (far R) := (isOpen_far R).measurableSet
  have hm0 : MeasurableSet ({0}ᶜ : Set Space) := (measurableSet_singleton 0).compl
  have h1 : ∫⁻ x in far R, g x = ∫⁻ x in ({0}ᶜ : Set Space), (far R).indicator g x := by
    rw [← lintegral_indicator hm, ← lintegral_indicator hm0]
    refine lintegral_congr fun x => ?_
    by_cases hx : x ∈ ({0}ᶜ : Set Space)
    · rw [indicator_of_mem hx]
    · rw [indicator_of_notMem hx]
      have h0 : x = 0 := by simpa using hx
      rw [indicator_of_notMem]
      rw [h0, far, mem_ofPred_eq, norm_zero]; exact not_lt.mpr hR
  have h2 := polar_all ((aemeasurable_indicator_iff hm).mpr hg)
  rw [h1, h2.2, lintegral_prod _ h2.1]
  refine lintegral_congr fun w => ?_
  rw [weight fun r => (far R).indicator g (r • (w : Space)), ← lintegral_indicator measurableSet_Ioi,
    ← lintegral_indicator measurableSet_Ioi]
  refine lintegral_congr fun r => ?_
  by_cases hr : R < r
  · rw [indicator_of_mem (mem_Ioi.mpr (hR.trans_lt hr)), indicator_of_mem (mem_Ioi.mpr hr),
      indicator_of_mem (ray_mem hR (dir_norm w) hr)]
  · rw [indicator_of_notMem (s := Ioi R) (by simpa using hr)]
    by_cases hr0 : 0 < r
    · rw [indicator_of_mem (mem_Ioi.mpr hr0), indicator_of_notMem, mul_zero]
      rw [far, mem_ofPred_eq, ray_norm (dir_norm w) hr0.le]; exact hr
    · rw [indicator_of_notMem (by simpa using hr0)]

end

end LCC28
