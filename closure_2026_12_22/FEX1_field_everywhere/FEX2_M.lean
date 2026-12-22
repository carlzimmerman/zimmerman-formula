import FEX2_Statement
import Mathlib

/-! FEX2, part M: a potential and its field are approached by test functions and their gradients in mean square on any ball.
Route: mollify with a smooth bump and multiply by a cutoff that is 1 on a larger ball. The mean square error of the mollified function
is at most the average (over the bump) of the errors of the translates, and translations are continuous in L2. -/
noncomputable section
open MeasureTheory Metric Filter Topology Set
open scoped ContDiff ENNReal Convolution
namespace FEX2.M
open Astra63.Gap (Space)
open FEX1 (Test Potential)

instance : Fact ((2:ℝ≥0∞) ≠ ⊤) := ⟨by norm_num⟩

lemma sq_eLp {α F : Type*} [MeasurableSpace α] [NormedAddCommGroup F] {μ : Measure α} (f : α → F) :
    eLpNorm f 2 μ ^ 2 = ∫⁻ x, ‖f x‖ₑ ^ 2 ∂μ := by
  have h := eLpNorm_nnreal_pow_eq_lintegral (f := f) (μ := μ) (p := 2) (by norm_num)
  simpa using h

/-- Jensen for the square on a probability space -/
lemma jensen {α F : Type*} [MeasurableSpace α] [NormedAddCommGroup F] {ν : Measure α} [IsProbabilityMeasure ν]
    {f : α → F} (hf : AEStronglyMeasurable f ν) : (∫⁻ x, ‖f x‖ₑ ∂ν) ^ 2 ≤ ∫⁻ x, ‖f x‖ₑ ^ 2 ∂ν := by
  rw [← eLpNorm_one_eq_lintegral_enorm, ← sq_eLp]
  exact pow_le_pow_left' (eLpNorm_le_eLpNorm_of_exponent_le (by norm_num) hf) 2

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]

omit [NormedSpace ℝ E] [CompleteSpace E] in
/-- translations are continuous in mean square -/
lemma transl {V : Space → E} (hV : MemLp V 2 volume) {η : ℝ≥0∞} (hη : 0 < η) :
    ∃ δ > 0, ∀ t : Space, ‖t‖ < δ → ∫⁻ x, ‖V (x - t) - V x‖ₑ ^ 2 ≤ η := by
  obtain ⟨θ, hθ, hθη⟩ : ∃ θ : ℝ≥0∞, 0 < θ ∧ θ ^ 2 ≤ η := by
    refine ⟨min η 1, lt_min hη one_pos, ?_⟩
    calc (min η 1) ^ 2 = min η 1 * min η 1 := sq _
      _ ≤ η * 1 := mul_le_mul' (min_le_left _ _) (min_le_right _ _)
      _ = η := mul_one _
  have hc : Continuous fun t : Space => DomAddAct.mk (-t) +ᵥ hV.toLp V :=
    (DomAddAct.continuous_mk.comp continuous_neg).vadd continuous_const
  have h0 := hc.tendsto 0
  rw [EMetric.tendsto_nhds_nhds] at h0
  obtain ⟨δ, hδ, H⟩ := h0 θ hθ
  obtain ⟨r, hr, hrδ⟩ := ENNReal.lt_iff_exists_real_btwn.1 hδ
  refine ⟨r, ENNReal.ofReal_pos.1 hrδ.1, fun t ht => ?_⟩
  have h1 := H (x := t) (by
    rw [edist_zero_right, ← ofReal_norm]
    exact ((ENNReal.ofReal_le_ofReal ht.le).trans_lt hrδ.2))
  rw [DomAddAct.mk_vadd_toLp, neg_zero, DomAddAct.mk_vadd_toLp, Lp.edist_toLp_toLp] at h1
  refine le_trans ?_ hθη
  refine le_trans (le_of_eq ?_) (pow_le_pow_left' h1.le 2)
  rw [sq_eLp]
  simp [vadd_eq_add, sub_eq_neg_add]

omit [NormedSpace ℝ E] [CompleteSpace E] in
/-- square integrable on balls gives locally integrable -/
lemma locInt {h : Space → E} (hm : AEStronglyMeasurable h volume)
    (hs : ∀ R : ℝ, IntegrableOn (fun x => ‖h x‖ ^ 2) (ball 0 R) volume) : LocallyIntegrable h volume := by
  intro x
  refine ⟨ball 0 (‖x‖ + 1), isOpen_ball.mem_nhds (by simp), ?_⟩
  have : IsFiniteMeasure (volume.restrict (ball (0:Space) (‖x‖ + 1))) :=
    ⟨by rw [Measure.restrict_apply_univ]; exact measure_ball_lt_top⟩
  exact ((memLp_two_iff_integrable_sq_norm hm.restrict).2 (hs _)).integrable (by norm_num)

/-- mollifying is close to the identity in mean square on a ball -/
lemma moll {h : Space → E} (hm : AEStronglyMeasurable h volume)
    (hs : ∀ R : ℝ, IntegrableOn (fun x => ‖h x‖ ^ 2) (ball 0 R) volume) (R : ℝ) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, ∀ ρ : ContDiffBump (0:Space), ρ.rOut < δ →
      ∫ x in ball (0:Space) R, ‖(∫ t, ρ.normed volume t • h (x - t)) - h x‖ ^ 2 < ε := by
  set V : Space → E := (ball (0:Space) (R + 1)).indicator h with hVd
  have hV : MemLp V 2 volume := (memLp_indicator_iff_restrict measurableSet_ball).2
    ((memLp_two_iff_integrable_sq_norm hm.restrict).2 (hs _))
  obtain ⟨δ, hδ, H⟩ := transl hV (η := ENNReal.ofReal (ε / 2)) (by simpa using hε)
  refine ⟨min δ 1, lt_min hδ one_pos, fun ρ hρ => ?_⟩
  have hρδ := hρ.trans_le (min_le_left _ _)
  have hρ1 := hρ.trans_le (min_le_right _ _)
  have hρm : Measurable fun t => ENNReal.ofReal (ρ.normed volume t) :=
    (ENNReal.continuous_ofReal.comp ρ.continuous_normed).measurable
  set ν : Measure Space := volume.withDensity fun t => ENNReal.ofReal (ρ.normed volume t) with hν
  have hνp : IsProbabilityMeasure ν := ⟨by
    rw [hν, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ,
      ← ofReal_integral_eq_lintegral_ofReal ρ.integrable_normed (Eventually.of_forall fun t => ρ.nonneg_normed t),
      ρ.integral_normed, ENNReal.ofReal_one]⟩
  have hνb : ∀ᵐ t ∂ν, ‖t‖ < ρ.rOut := by
    rw [hν, ae_withDensity_iff hρm]
    refine Eventually.of_forall fun t ht => ?_
    have h1 : t ∈ Function.support (ρ.normed volume) := fun h0 => ht (by simp [h0])
    rw [ρ.support_normed_eq] at h1
    simpa using h1
  have hνi (F : Space → E) : ∫ t, ρ.normed volume t • F t = ∫ t, F t ∂ν := by
    rw [hν, integral_withDensity_eq_integral_toReal_smul hρm (by simp)]
    simp [ENNReal.toReal_ofReal (ρ.nonneg_normed (μ := volume) _)]
  have hVl : LocallyIntegrable V volume := hV.locallyIntegrable (by norm_num)
  have hνI (x : Space) : Integrable (fun t => V (x - t)) ν := by
    rw [hν, integrable_withDensity_iff_integrable_smul' hρm (by simp)]
    have := (ρ.hasCompactSupport_normed (μ := volume)).convolutionExists_left (μ := volume) (ContinuousLinearMap.lsmul ℝ ℝ)
      ρ.continuous_normed hVl x
    simpa [ConvolutionExistsAt, ENNReal.toReal_ofReal (ρ.nonneg_normed _)] using this
  have hpt : ∀ x ∈ ball (0:Space) R, ‖(∫ t, ρ.normed volume t • h (x - t)) - h x‖ₑ ^ 2 ≤
      ∫⁻ t, ‖V (x - t) - V x‖ₑ ^ 2 ∂ν := by
    intro x hx
    have hx' := mem_ball_zero_iff.1 hx
    have e1 : h x = V x := (indicator_of_mem (mem_ball_zero_iff.2 (by linarith)) h).symm
    have e2 : ∫ t, h (x - t) ∂ν = ∫ t, V (x - t) ∂ν := by
      refine integral_congr_ae (hνb.mono fun t ht => ?_)
      refine (indicator_of_mem (mem_ball_zero_iff.2 ?_) h).symm
      linarith [norm_sub_le x t]
    have e3 : (∫ t, V (x - t) ∂ν) - V x = ∫ t, (V (x - t) - V x) ∂ν := by
      rw [integral_sub (hνI x) (integrable_const _)]; simp
    rw [hνi, e2, e1, e3]
    exact (pow_le_pow_left' (enorm_integral_le_lintegral_enorm _) 2).trans
      (jensen ((hνI x).sub (integrable_const _)).aestronglyMeasurable)
  have hbd : ∫⁻ x in ball (0:Space) R, ‖(∫ t, ρ.normed volume t • h (x - t)) - h x‖ₑ ^ 2 ≤ ENNReal.ofReal (ε / 2) := by
    calc _ ≤ ∫⁻ x in ball (0:Space) R, ∫⁻ t, ‖V (x - t) - V x‖ₑ ^ 2 ∂ν := setLIntegral_mono' measurableSet_ball hpt
      _ ≤ ∫⁻ x, ∫⁻ t, ‖V (x - t) - V x‖ₑ ^ 2 ∂ν := setLIntegral_le_lintegral _ _
      _ = ∫⁻ t, (∫⁻ x, ‖V (x - t) - V x‖ₑ ^ 2) ∂ν := by
        apply lintegral_lintegral_swap
        have a1 : AEStronglyMeasurable (fun p : Space × Space => V (p.1 - p.2)) (volume.prod ν) :=
          hV.1.comp_quasiMeasurePreserving (quasiMeasurePreserving_sub_of_right_invariant volume ν)
        exact ((a1.sub hV.1.comp_fst).enorm).pow_const 2
      _ ≤ ∫⁻ _, ENNReal.ofReal (ε / 2) ∂ν := lintegral_mono_ae (hνb.mono fun t ht => H t (ht.trans hρδ))
      _ = _ := by simp
  by_cases hi : Integrable (fun x => ‖(∫ t, ρ.normed volume t • h (x - t)) - h x‖ ^ 2) (volume.restrict (ball (0:Space) R))
  · have h1 := ofReal_integral_eq_lintegral_ofReal hi (Eventually.of_forall fun x => by positivity)
    simp_rw [ENNReal.ofReal_pow (norm_nonneg _), ofReal_norm] at h1
    rw [← h1] at hbd
    have := (ENNReal.ofReal_le_ofReal_iff (by linarith)).1 hbd
    linarith
  · rw [integral_undef hi]; exact hε

/-- the gradient of the mollified potential is the mollified field -/
lemma gradMoll {v : Space → ℝ} {w : Space → Space} (hvw : Potential v w) (hv : LocallyIntegrable v volume)
    (hw : LocallyIntegrable w volume) (ρ : ContDiffBump (0:Space)) (x : Space) :
    gradient (v ⋆[ContinuousLinearMap.mul ℝ ℝ, volume] ρ.normed volume) x = ∫ t, ρ.normed volume t • w (x - t) := by
  set r := ρ.normed volume with hr
  have hrc : ContDiff ℝ ∞ r := ρ.contDiff_normed (n := ⊤)
  have hr1 : ContDiff ℝ 1 r := hrc.of_le (by simp)
  have hrs : HasCompactSupport r := ρ.hasCompactSupport_normed
  have hψ : Test fun y => r (x - y) :=
    ⟨hrc.comp (contDiff_const.sub contDiff_id), hrs.comp_homeomorph (Homeomorph.subLeft x)⟩
  have hψd (y e : Space) : inner ℝ (gradient (fun y => r (x - y)) y) e = - fderiv ℝ r (x - y) e := by
    have h1 : HasFDerivAt (fun y => r (x - y)) ((fderiv ℝ r (x - y)).comp (-ContinuousLinearMap.id ℝ Space)) y :=
      ((hr1.differentiable (by simp)) (x - y)).hasFDerivAt.comp y ((hasFDerivAt_id y).const_sub x)
    rw [gradient, InnerProductSpace.toDual_symm_apply, h1.fderiv]; simp
  refine ext_inner_right ℝ fun e => ?_
  have hW : Integrable (fun t => r t • w (x - t)) volume := by
    have := hrs.convolutionExists_left (μ := volume) (ContinuousLinearMap.lsmul ℝ ℝ) hr1.continuous hw x
    simpa [ConvolutionExistsAt] using this
  have hR : inner ℝ (∫ t, r t • w (x - t)) e = ∫ t, r t * inner ℝ (w (x - t)) e := by
    rw [real_inner_comm, ← integral_inner hW]
    simp only [inner_smul_right, real_inner_comm]
  rw [hR, gradient, InnerProductSpace.toDual_symm_apply,
    (hrs.hasFDerivAt_convolution_right (ContinuousLinearMap.mul ℝ ℝ) hv hr1 x).fderiv,
    convolution_precompR_apply _ hv (hrs.fderiv ℝ) (hr1.continuous_fderiv (by simp)), convolution_def]
  have hwk := hvw.weak _ hψ e
  simp only [hψd, mul_neg, integral_neg, neg_inj] at hwk
  simp only [ContinuousLinearMap.mul_apply']
  rw [hwk, ← integral_sub_left_eq_self _ volume x]
  simp

theorem smoothApprox : FEX2.SmoothApprox := by
  intro v w hvw R ε hε
  have hsv : ∀ R : ℝ, IntegrableOn (fun x => ‖v x‖ ^ 2) (ball 0 R) volume := by simpa using hvw.sq_u
  have hv := locInt hvw.meas_u hsv
  have hw := locInt hvw.meas_g hvw.sq_g
  obtain ⟨δ1, h1, H1⟩ := moll hvw.meas_u hsv R hε
  obtain ⟨δ2, h2, H2⟩ := moll hvw.meas_g hvw.sq_g R hε
  have hδ : 0 < min δ1 δ2 := lt_min h1 h2
  let ρ : ContDiffBump (0:Space) := ⟨min δ1 δ2 / 4, min δ1 δ2 / 2, by linarith, by linarith⟩
  have hρ : ρ.rOut < min δ1 δ2 := by change min δ1 δ2 / 2 < _; linarith
  let χ : ContDiffBump (0:Space) := ⟨|R| + 1, |R| + 2, by positivity, by linarith⟩
  set Φ := v ⋆[ContinuousLinearMap.mul ℝ ℝ, volume] ρ.normed volume with hΦ
  have hΦs : ContDiff ℝ ∞ Φ :=
    ρ.hasCompactSupport_normed.contDiff_convolution_right (n := ⊤) _ hv (ρ.contDiff_normed (n := ⊤))
  have hΦv (x : Space) : Φ x = ∫ t, ρ.normed volume t • v (x - t) := by
    rw [hΦ, convolution_def, ← integral_sub_left_eq_self _ volume x]
    simp [mul_comm]
  have hloc : ∀ x ∈ ball (0:Space) R, (fun y => χ y * Φ y) =ᶠ[𝓝 x] Φ := by
    intro x hx
    have hx1 : x ∈ ball (0:Space) χ.rIn := by
      rw [mem_ball_zero_iff] at hx ⊢
      change _ < |R| + 1
      linarith [le_abs_self R]
    filter_upwards [χ.eventuallyEq_one_of_mem_ball hx1] with y hy
    simp [hy]
  refine ⟨fun y => χ y * Φ y, ⟨χ.contDiff.mul hΦs, χ.hasCompactSupport.mul_right⟩, ?_, ?_⟩
  · refine lt_of_eq_of_lt (setIntegral_congr_fun measurableSet_ball fun x hx => ?_) (H1 ρ (hρ.trans_le (min_le_left _ _)))
    have : χ x * Φ x = Φ x := (hloc x hx).eq_of_nhds
    simp only [this, Real.norm_eq_abs, sq_abs]
    rw [hΦv]
  · refine lt_of_eq_of_lt (setIntegral_congr_fun measurableSet_ball fun x hx => ?_) (H2 ρ (hρ.trans_le (min_le_right _ _)))
    have : gradient (fun y => χ y * Φ y) x = gradient Φ x := by simp only [gradient, (hloc x hx).fderiv_eq]
    simp only [this]
    rw [hΦ, gradMoll hvw hv hw]

end FEX2.M
#print axioms FEX2.M.smoothApprox
