import Mathlib

/-!
# LCC24, tools for part B: smoothing, cutting off, and functions without slope

Nothing here speaks of slices. E is a real inner product space of finite dimension.
1. An equation tested with every smooth function of bounded reach also holds tested with every Lipschitz function of bounded reach.
2. The cut-off max(w - eps, 0) has the slope of w where w > eps and no slope elsewhere; if w goes to zero far away its reach is bounded.
3. A Lipschitz function of bounded reach whose slope is zero almost everywhere is zero.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Convolution

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E]

/-! ## 1. Smoothing -/

/-- psi smoothed with the bump b -/
def smooth (b : ContDiffBump (0 : E)) (ψ : E → ℝ) : E → ℝ :=
  b.normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] ψ

theorem bump_integrable (b : ContDiffBump (0 : E)) : Integrable (b.normed (volume : Measure E)) :=
  b.continuous_normed.integrable_of_hasCompactSupport b.hasCompactSupport_normed

theorem smooth_hasFDerivAt (b : ContDiffBump (0 : E)) {ψ : E → ℝ} {K : ℝ≥0} (hψ : LipschitzWith K ψ) (x : E) :
    HasFDerivAt (smooth b ψ) (∫ t, b.normed volume t • fderiv ℝ ψ (x - t)) x := by
  have hcont : ∀ y, Continuous (fun t => b.normed (volume : Measure E) t • ψ (y - t)) := fun y =>
    b.continuous_normed.smul (hψ.continuous.comp (continuous_const.sub continuous_id))
  have h := hasFDerivAt_integral_of_dominated_loc_of_lip (μ := (volume : Measure E)) (𝕜 := ℝ) (s := univ) (x₀ := x)
    (F := fun y t => b.normed volume t • ψ (y - t)) (F' := fun t => b.normed volume t • fderiv ℝ ψ (x - t))
    (bound := fun t => b.normed volume t * K) univ_mem (Eventually.of_forall fun y => (hcont y).aestronglyMeasurable)
    ?_ ?_ ?_ ((bump_integrable b).mul_const _) ?_
  · exact h.2
  · exact (hcont x).integrable_of_hasCompactSupport b.hasCompactSupport_normed.smul_right
  · exact (b.continuous_normed.measurable.smul
      ((measurable_fderiv ℝ ψ).comp (measurable_const.sub measurable_id))).aestronglyMeasurable
  · refine ae_of_all _ fun t => LipschitzOnWith.of_dist_le_mul fun y _ z _ => ?_
    have h1 := hψ.dist_le_mul (y - t) (z - t)
    have h2 : 0 ≤ b.normed (volume : Measure E) t := b.nonneg_normed t
    rw [dist_sub_right] at h1
    rw [Real.coe_nnabs, abs_of_nonneg (mul_nonneg h2 K.coe_nonneg), dist_smul₀, Real.norm_of_nonneg h2, mul_assoc]
    exact mul_le_mul_of_nonneg_left h1 h2
  · have h2 := (Measure.measurePreserving_sub_left (volume : Measure E) x).quasiMeasurePreserving.ae
      (hψ.ae_differentiableAt (μ := volume))
    filter_upwards [h2] with t ht
    have h3 : HasFDerivAt (fun y => ψ (y - t)) (fderiv ℝ ψ (x - t)) x := by
      have := ht.hasFDerivAt.comp x ((hasFDerivAt_id x).sub_const t)
      rw [ContinuousLinearMap.comp_id] at this
      exact this
    exact h3.fun_const_smul (b.normed volume t)

theorem smooth_contDiff (b : ContDiffBump (0 : E)) {ψ : E → ℝ} {K : ℝ≥0} (hψ : LipschitzWith K ψ) :
    ContDiff ℝ ∞ (smooth b ψ) :=
  b.hasCompactSupport_normed.contDiff_convolution_left _ b.contDiff_normed hψ.continuous.locallyIntegrable

theorem smooth_compact (b : ContDiffBump (0 : E)) {ψ : E → ℝ} (hc : HasCompactSupport ψ) :
    HasCompactSupport (smooth b ψ) := b.hasCompactSupport_normed.convolution _ hc

theorem smooth_fderiv_le (b : ContDiffBump (0 : E)) {ψ : E → ℝ} {K : ℝ≥0} (hψ : LipschitzWith K ψ) (x : E) :
    ‖fderiv ℝ (smooth b ψ) x‖ ≤ K := by
  rw [(smooth_hasFDerivAt b hψ x).fderiv]
  have h := norm_integral_le_of_norm_le ((bump_integrable b).mul_const (K : ℝ))
    (f := fun t => b.normed volume t • fderiv ℝ ψ (x - t)) (ae_of_all _ fun t => by
      rw [norm_smul, Real.norm_of_nonneg (b.nonneg_normed t)]
      exact mul_le_mul_of_nonneg_left (norm_fderiv_le_of_lipschitz ℝ hψ) (b.nonneg_normed t))
  rwa [integral_mul_const, b.integral_normed, one_mul] at h

theorem smooth_le (b : ContDiffBump (0 : E)) {ψ : E → ℝ} {M : ℝ} (hM : ∀ x, ‖ψ x‖ ≤ M) (x : E) :
    ‖smooth b ψ x‖ ≤ M := by
  have h := norm_integral_le_of_norm_le ((bump_integrable b).mul_const M)
    (f := fun t => b.normed volume t • ψ (x - t)) (ae_of_all _ fun t => by
      rw [norm_smul, Real.norm_of_nonneg (b.nonneg_normed t)]
      exact mul_le_mul_of_nonneg_left (hM _) (b.nonneg_normed t))
  rwa [integral_mul_const, b.integral_normed, one_mul] at h

/-- outside the reach of psi and of the bump together nothing is left -/
theorem smooth_outside (b : ContDiffBump (0 : E)) {ψ : E → ℝ} {K : ℝ≥0} (hψ : LipschitzWith K ψ) {R : ℝ}
    (hR : tsupport ψ ⊆ closedBall 0 R) (hb : b.rOut ≤ 1) {x : E} (hx : x ∉ closedBall (0 : E) (R + 1)) :
    smooth b ψ x = 0 ∧ fderiv ℝ (smooth b ψ) x = 0 := by
  have key : ∀ t, b.normed (volume : Measure E) t = 0 ∨ x - t ∉ tsupport ψ := fun t => by
    by_contra hcon
    rw [not_or, not_not] at hcon
    have h1 : t ∈ ball (0 : E) b.rOut := by rw [← b.support_normed_eq (μ := volume)]; exact hcon.1
    have h2 := hR hcon.2
    rw [mem_ball_zero_iff] at h1
    rw [mem_closedBall_zero_iff] at h2 hx
    have h3 := norm_add_le (x - t) t
    rw [sub_add_cancel] at h3
    linarith
  constructor
  · change ∫ t, b.normed volume t • ψ (x - t) = 0
    refine integral_eq_zero_of_ae (ae_of_all _ fun t => ?_)
    rcases key t with h | h
    · simp [h]
    · simp [image_eq_zero_of_notMem_tsupport h]
  · rw [(smooth_hasFDerivAt b hψ x).fderiv]
    refine integral_eq_zero_of_ae (ae_of_all _ fun t => ?_)
    rcases key t with h | h
    · simp [h]
    · simp [fderiv_of_notMem_tsupport ℝ h]

/-- smaller and smaller bumps -/
def bumps (n : ℕ) : ContDiffBump (0 : E) where
  rIn := 1 / (2 * ((n : ℝ) + 1))
  rOut := 1 / ((n : ℝ) + 1)
  rIn_pos := by positivity
  rIn_lt_rOut := by
    have : (0 : ℝ) < (n : ℝ) + 1 := by positivity
    exact one_div_lt_one_div_of_lt this (by linarith)

theorem bumps_tendsto : Tendsto (fun n => (bumps (E := E) n).rOut) atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat

theorem bumps_le (n : ℕ) : (bumps (E := E) n).rOut ≤ 1 := by
  have h : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  exact (div_le_one (by linarith)).mpr (by linarith)

theorem smooth_fderiv_tendsto {ψ : E → ℝ} {K : ℝ≥0} (hψ : LipschitzWith K ψ) :
    ∀ᵐ x, Tendsto (fun n => fderiv ℝ (smooth (bumps n) ψ) x) atTop (𝓝 (fderiv ℝ ψ x)) := by
  have hloc : LocallyIntegrable (fderiv ℝ ψ) (volume : Measure E) := by
    refine (locallyIntegrable_const (K : ℝ)).mono (measurable_fderiv ℝ ψ).aestronglyMeasurable (ae_of_all _ fun x => ?_)
    rw [Real.norm_of_nonneg K.coe_nonneg]; exact norm_fderiv_le_of_lipschitz ℝ hψ
  have h := ContDiffBump.ae_convolution_tendsto_right_of_locallyIntegrable (φ := bumps (E := E)) (l := atTop) (K := 2)
    bumps_tendsto (Eventually.of_forall fun n => ?_) hloc
  · filter_upwards [h] with x hx
    refine hx.congr fun n => ?_
    rw [(smooth_hasFDerivAt (bumps n) hψ x).fderiv]; rfl
  · have : (0 : ℝ) < (n : ℝ) + 1 := by positivity
    change 1 / ((n : ℝ) + 1) ≤ 2 * (1 / (2 * ((n : ℝ) + 1)))
    apply le_of_eq; field_simp

theorem smooth_tendsto {ψ : E → ℝ} (hψ : Continuous ψ) (x : E) :
    Tendsto (fun n => smooth (bumps n) ψ x) atTop (𝓝 (ψ x)) :=
  ContDiffBump.convolution_tendsto_right_of_continuous bumps_tendsto hψ x

/-- a flow F and a source h, both with finite amounts in every bounded piece, tested with psi, give a finite integral -/
theorem test_integrable {F : E → E} {h : E → ℝ} (hF : LocallyIntegrable F volume) (hh : LocallyIntegrable h volume)
    {ψ : E → ℝ} {K : ℝ≥0} (hψ : LipschitzWith K ψ) (hc : HasCompactSupport ψ) :
    Integrable (fun x => fderiv ℝ ψ x (F x) + h x * ψ x) := by
  obtain ⟨M, hM⟩ := hψ.continuous.bounded_above_of_compact_support hc
  have hb : Integrable ((tsupport ψ).indicator fun x => K * ‖F x‖ + ‖h x‖ * M) :=
    (integrable_indicator_iff (isClosed_tsupport ψ).measurableSet).mpr
      (((hF.integrableOn_isCompact hc).norm.const_mul _).add ((hh.integrableOn_isCompact hc).norm.mul_const _))
  refine hb.mono' ?_ (ae_of_all _ fun x => ?_)
  · exact (ContinuousLinearMap.aestronglyMeasurable_comp₂ (ContinuousLinearMap.id ℝ (E →L[ℝ] ℝ))
      (measurable_fderiv ℝ ψ).aestronglyMeasurable hF.aestronglyMeasurable).add
      (hh.aestronglyMeasurable.mul hψ.continuous.aestronglyMeasurable)
  · by_cases hx : x ∈ tsupport ψ
    · rw [indicator_of_mem hx]
      refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
      · exact ((fderiv ℝ ψ x).le_opNorm _).trans
          (mul_le_mul_of_nonneg_right (norm_fderiv_le_of_lipschitz ℝ hψ) (norm_nonneg _))
      · rw [norm_mul]; exact mul_le_mul_of_nonneg_left (hM x) (norm_nonneg _)
    · rw [indicator_of_notMem hx, fderiv_of_notMem_tsupport ℝ hx, image_eq_zero_of_notMem_tsupport hx]; simp

/-- where psi is zero all around x, at least as far as the bump reaches, the smoothed psi is zero at x -/
theorem smooth_zero_at (b : ContDiffBump (0 : E)) {ψ : E → ℝ} {x : E} {δ : ℝ} (hb : b.rOut ≤ δ)
    (h : ∀ y ∈ ball x δ, ψ y = 0) : smooth b ψ x = 0 := by
  change ∫ t, b.normed volume t • ψ (x - t) = 0
  refine integral_eq_zero_of_ae (ae_of_all _ fun t => ?_)
  by_cases ht : b.normed (volume : Measure E) t = 0
  · simp [ht]
  · have h1 : t ∈ ball (0 : E) b.rOut := by rw [← b.support_normed_eq (μ := volume)]; exact ht
    rw [mem_ball_zero_iff] at h1
    have h2 : ψ (x - t) = 0 := h _ (by rw [mem_ball, dist_eq_norm]; simpa using lt_of_lt_of_le h1 hb)
    simp [h2]

/-- **From smooth tests to Lipschitz tests.** If Int [grad phi . F + h phi] = 0 for all but finitely many of the smoothed versions phi of a
Lipschitz psi of bounded reach, then also for psi itself. -/
theorem test_of_smooth {F : E → E} {h : E → ℝ} (hF : LocallyIntegrable F volume) (hh : LocallyIntegrable h volume)
    {ψ : E → ℝ} {K : ℝ≥0} (hψ : LipschitzWith K ψ) (hc : HasCompactSupport ψ)
    (H : ∀ᶠ n in atTop, ∫ x, (fderiv ℝ (smooth (bumps n) ψ) x (F x) + h x * smooth (bumps n) ψ x) = 0) :
    ∫ x, (fderiv ℝ ψ x (F x) + h x * ψ x) = 0 := by
  obtain ⟨R, hR⟩ := hc.isBounded.subset_closedBall (0 : E)
  obtain ⟨M, hM⟩ := hψ.continuous.bounded_above_of_compact_support hc
  have hK : IsCompact (closedBall (0 : E) (R + 1)) := isCompact_closedBall _ _
  have hlim := tendsto_integral_of_dominated_convergence (μ := (volume : Measure E))
    (F := fun n x => fderiv ℝ (smooth (bumps n) ψ) x (F x) + h x * smooth (bumps n) ψ x)
    (f := fun x => fderiv ℝ ψ x (F x) + h x * ψ x)
    ((closedBall (0 : E) (R + 1)).indicator fun x => K * ‖F x‖ + ‖h x‖ * M) (fun n => ?_) ?_ (fun n => ?_) ?_
  · exact tendsto_nhds_unique hlim (tendsto_const_nhds.congr' (H.mono fun n hn => hn.symm))
  · have hs := smooth_contDiff (bumps n) hψ
    exact (ContinuousLinearMap.aestronglyMeasurable_comp₂ (ContinuousLinearMap.id ℝ (E →L[ℝ] ℝ))
      (measurable_fderiv ℝ _).aestronglyMeasurable hF.aestronglyMeasurable).add
      (hh.aestronglyMeasurable.mul hs.continuous.aestronglyMeasurable)
  · exact (integrable_indicator_iff measurableSet_closedBall).mpr
      (((hF.integrableOn_isCompact hK).norm.const_mul _).add ((hh.integrableOn_isCompact hK).norm.mul_const _))
  · refine ae_of_all _ fun x => ?_
    by_cases hx : x ∈ closedBall (0 : E) (R + 1)
    · rw [indicator_of_mem hx]
      refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
      · exact ((fderiv ℝ _ x).le_opNorm _).trans
          (mul_le_mul_of_nonneg_right (smooth_fderiv_le _ hψ x) (norm_nonneg _))
      · rw [norm_mul]; exact mul_le_mul_of_nonneg_left (smooth_le _ hM x) (norm_nonneg _)
    · have := smooth_outside (bumps n) hψ hR (bumps_le n) hx
      rw [indicator_of_notMem hx, this.1, this.2]; simp
  · filter_upwards [smooth_fderiv_tendsto hψ] with x hx
    have h1 : Tendsto (fun n => fderiv ℝ (smooth (bumps n) ψ) x (F x)) atTop (𝓝 (fderiv ℝ ψ x (F x))) :=
      ((ContinuousLinearMap.apply ℝ ℝ (F x)).continuous.tendsto _).comp hx
    exact h1.add ((smooth_tendsto hψ.continuous x).const_mul _)

/-- the same when the equation holds for every smooth phi of bounded reach -/
theorem test_lipschitz {F : E → E} {h : E → ℝ} (hF : LocallyIntegrable F volume) (hh : LocallyIntegrable h volume)
    (H : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∫ x, (fderiv ℝ φ x (F x) + h x * φ x) = 0)
    {ψ : E → ℝ} {K : ℝ≥0} (hψ : LipschitzWith K ψ) (hc : HasCompactSupport ψ) :
    ∫ x, (fderiv ℝ ψ x (F x) + h x * ψ x) = 0 :=
  test_of_smooth hF hh hψ hc (Eventually.of_forall fun _ => H _ (smooth_contDiff _ hψ) (smooth_compact _ hc))

/-! ## 2. Cutting off -/

/-- w cut off at the height eps: max(w - eps, 0) -/
def cut (ε : ℝ) (w : E → ℝ) (x : E) : ℝ := max (w x - ε) 0

theorem cut_nonneg (ε : ℝ) (w : E → ℝ) (x : E) : 0 ≤ cut ε w x := le_max_right _ _

theorem cut_lipschitz {w : E → ℝ} {K : ℝ≥0} (hw : LipschitzWith K w) (ε : ℝ) : LipschitzWith K (cut ε w) := by
  have h : LipschitzWith K (fun x => w x - ε) := LipschitzWith.of_dist_le_mul fun x y => by
    rw [dist_sub_right]; exact hw.dist_le_mul x y
  exact h.max_const 0

/-- the slope of the cut-off: that of w where w > eps, none elsewhere -/
theorem cut_fderiv {w : E → ℝ} (hw : Continuous w) (ε : ℝ) (x : E) :
    fderiv ℝ (cut ε w) x = if ε < w x then fderiv ℝ w x else 0 := by
  split_ifs with hx
  · have h : cut ε w =ᶠ[𝓝 x] fun y => w y - ε := by
      filter_upwards [hw.continuousAt.eventually (lt_mem_nhds hx)] with y hy
      exact max_eq_left (by linarith)
    rw [h.fderiv_eq, fderiv_sub_const]
  · refine IsLocalMin.fderiv_eq_zero (Eventually.of_forall fun y => ?_)
    have : cut ε w x = 0 := max_eq_right (by linarith [not_lt.mp hx])
    rw [this]; exact cut_nonneg ε w y

/-- if w stays below eps far away, the cut-off has a bounded reach -/
theorem cut_compact' {w : E → ℝ} {ε : ℝ} (far : ∀ᶠ x in cocompact E, w x < ε) : HasCompactSupport (cut ε w) := by
  rw [hasCompactSupport_iff_eventuallyEq, coclosedCompact_eq_cocompact]
  filter_upwards [far] with x hx
  exact max_eq_right (by linarith)

theorem cut_compact {w : E → ℝ} (far : Tendsto w (cocompact E) (𝓝 0)) {ε : ℝ} (hε : 0 < ε) :
    HasCompactSupport (cut ε w) := cut_compact' (far.eventually (gt_mem_nhds hε))

/-- where w is zero, the cut-off is zero all around, at least as far as eps / K, if w changes by at most K per length -/
theorem cut_zero_near {w : E → ℝ} {K : ℝ≥0} (hw : LipschitzWith K w) (ε : ℝ) {x : E} (hx : w x = 0) :
    ∀ y ∈ ball x (ε / (K + 1)), cut ε w y = 0 := fun y hy => by
  have hK : (0 : ℝ) < K + 1 := by have := K.coe_nonneg; linarith
  have h1 := hw.dist_le_mul y x
  rw [mem_ball, lt_div_iff₀ hK] at hy
  rw [hx, Real.dist_eq, sub_zero] at h1
  have h2 : 0 ≤ dist y x := dist_nonneg
  exact max_eq_right (by nlinarith [le_abs_self (w y)])

/-! ## 3. Functions without slope -/

/-- **No slope, no function.** A Lipschitz function of bounded reach whose slope is zero almost everywhere is zero. -/
theorem zero_of_no_slope [Nontrivial E] {ψ : E → ℝ} {K : ℝ≥0} (hψ : LipschitzWith K ψ) (hc : HasCompactSupport ψ)
    (h0 : ∀ᵐ x, fderiv ℝ ψ x = 0) : ψ = 0 := by
  have : NoncompactSpace E := NormedSpace.noncompactSpace ℝ E
  have hzero : ∀ n x, smooth (bumps n) ψ x = 0 := fun n x => by
    have hd : ∀ y, fderiv ℝ (smooth (bumps n) ψ) y = 0 := fun y => by
      rw [(smooth_hasFDerivAt (bumps n) hψ y).fderiv]
      refine integral_eq_zero_of_ae ?_
      filter_upwards [(Measure.measurePreserving_sub_left (volume : Measure E) y).quasiMeasurePreserving.ae h0] with t ht
      simp [ht]
    have hconst := is_const_of_fderiv_eq_zero ((smooth_contDiff (bumps n) hψ).differentiable (by simp)) hd
    obtain ⟨y, hy⟩ : ∃ y, y ∉ tsupport (smooth (bumps n) ψ) := by
      by_contra hcon
      push Not at hcon
      have : tsupport (smooth (bumps n) ψ) = univ := eq_univ_of_forall hcon
      exact noncompact_univ E (this ▸ (smooth_compact (bumps n) hc))
    rw [hconst x y]; exact image_eq_zero_of_notMem_tsupport hy
  funext x
  have h := smooth_tendsto hψ.continuous x
  simp only [hzero] at h
  exact tendsto_nhds_unique h tendsto_const_nhds

/-- where a Lipschitz function is zero it has no slope, but for a set of no volume -/
theorem no_slope_at_zeros {w : E → ℝ} {K : ℝ≥0} (hw : LipschitzWith K w) : ∀ᵐ x, w x = 0 → fderiv ℝ w x = 0 := by
  have hn : LipschitzWith K (fun x => -w x) := hw.neg
  filter_upwards [(cut_lipschitz hw 0).ae_differentiableAt (μ := volume), (cut_lipschitz hn 0).ae_differentiableAt (μ := volume)]
    with x h1 h2 hx
  have e : w = fun y => cut 0 w y - cut 0 (fun z => -w z) y := by
    funext y
    simp only [cut, sub_zero]
    rcases le_total (w y) 0 with h | h
    · rw [max_eq_right h, max_eq_left (by linarith)]; ring
    · rw [max_eq_left h, max_eq_right (by linarith)]; ring
  rw [e, fderiv_fun_sub h1 h2, cut_fderiv hw.continuous, cut_fderiv hn.continuous]
  simp [hx]

end

end LCC24

#print axioms LCC24.bump_integrable
#print axioms LCC24.smooth_hasFDerivAt
#print axioms LCC24.smooth_contDiff
#print axioms LCC24.smooth_compact
#print axioms LCC24.smooth_fderiv_le
#print axioms LCC24.smooth_le
#print axioms LCC24.smooth_outside
#print axioms LCC24.bumps_tendsto
#print axioms LCC24.bumps_le
#print axioms LCC24.smooth_fderiv_tendsto
#print axioms LCC24.smooth_tendsto
#print axioms LCC24.test_integrable
#print axioms LCC24.smooth_zero_at
#print axioms LCC24.test_of_smooth
#print axioms LCC24.test_lipschitz
#print axioms LCC24.cut_nonneg
#print axioms LCC24.cut_lipschitz
#print axioms LCC24.cut_fderiv
#print axioms LCC24.cut_compact'
#print axioms LCC24.cut_compact
#print axioms LCC24.cut_zero_near
#print axioms LCC24.zero_of_no_slope
#print axioms LCC24.no_slope_at_zeros
