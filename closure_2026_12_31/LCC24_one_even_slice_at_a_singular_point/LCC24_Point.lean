import LCC24_Bend

/-!
# LCC24, beyond the brief: what "without the rule" and "the rule" say, in terms of the shape of the slice

1. A slice that is twice smooth but for finitely many places obeys the equation WITHOUT the rule if and only if the trace of its bending is
   zero at every other place, and nothing more is hidden in the definition: the total flow near a singular point is finite by itself.
2. Every singular point then pulls on the slice with a number of its own, as charges do. The RULE says that all these numbers are zero.
3. So: a slice with trace K = 0 wherever it is smooth and with the time T far away is the flat slice if and only if no point pulls on it.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [CompleteSpace E]
  [MeasurableSpace E] [BorelSpace E]

/-! ## 1. From the tested equation to the shape -/

theorem expansion_continuousAt {f : E → ℝ} {x : E} (h : ContDiffAt ℝ 2 f x) (hs : ‖∇ f x‖ < 1) : ContinuousAt (expansion f) x := by
  have h1 : ContinuousAt (fun y => fderiv ℝ (fun y => flux (∇ f y)) y) x :=
    ((flow_contDiffAt h hs).fderiv_right (m := 0) (by norm_num)).continuousAt
  exact (LinearMap.continuous_of_finiteDimensional
    ((LinearMap.trace ℝ E).comp (ContinuousLinearMap.coeLM ℝ))).continuousAt.comp h1

/-- Where the slice is twice smooth, the tested equation says that the trace of its bending is zero, place by place. -/
theorem EvenWithoutRule.expansion_zero {S : Set (E × ℝ)} {f : E → ℝ} (e : EvenWithoutRule S f) (hf : Slice S f)
    (hc : IsClosed {y | (y, f y) ∈ S}) {x : E} (hx : (x, f x) ∉ S) (h2 : ContDiffAt ℝ 2 f x) : expansion f x = 0 := by
  have h3 : ∀ᶠ y in 𝓝 x, ContDiffAt ℝ 2 f y ∧ (y, f y) ∉ S :=
    (h2.eventually (by simp)).and (hc.isOpen_compl.mem_nhds hx)
  obtain ⟨U, hU, hUo, hxU⟩ := _root_.eventually_nhds_iff.mp h3
  have hcont : ContinuousOn (expansion f) U := fun y hy =>
    (expansion_continuousAt (hU y hy).1 (hf.space y (hU y hy).2)).continuousWithinAt
  have h4 : ∀ᵐ y, y ∈ U → expansion f y = 0 :=
    hUo.ae_eq_zero_of_integral_contDiff_smul_eq_zero (hcont.locallyIntegrableOn hUo.measurableSet) fun φ h5 h6 h7 => by
      have h8 := (by_parts (fun y hy => flow_contDiffAt (hU y (h7 hy)).1 (hf.space y (hU y (h7 hy)).2))
        (h5.of_le (by simp)) h6).2.2
      have h9 := e.tested φ h5 h6 fun y hy => image_eq_zero_of_notMem_tsupport fun h => (hU y (h7 h)).2 hy
      simp only [inner_grad] at h9
      rw [h9] at h8
      exact neg_eq_zero.mp h8.symm
  exact Measure.eqOn_open_of_ae_eq ((ae_restrict_iff' hUo.measurableSet).mpr h4) hUo hcont continuousOn_const hxU

/-! ## 2. From the shape to the tested equation -/

/-- **Zero around the places P, or only at them: the same.** If a flow F passes every smooth test that is zero around the places P, then it
passes every Lipschitz test that is zero at them. P is any set. -/
theorem test_at_of_near {F : E → E} (hF : LocallyIntegrable F volume) {P : Set E}
    (H : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → Disjoint (tsupport φ) P → ∫ x, fderiv ℝ φ x (F x) = 0)
    {φ : E → ℝ} {K : ℝ≥0} (hφ : LipschitzWith K φ) (hc : HasCompactSupport φ) (h0 : ∀ x ∈ P, φ x = 0) :
    ∫ x, fderiv ℝ φ x (F x) = 0 := by
  have hL : LocallyIntegrable (fun _ : E => (0 : ℝ)) volume := locallyIntegrable_const 0
  have hI : ∀ ψ : E → ℝ, LipschitzWith K ψ → HasCompactSupport ψ → Integrable (fun x => fderiv ℝ ψ x (F x)) := fun ψ h1 h2 => by
    simpa using test_integrable hF hL h1 h2
  have hm : ∀ ψ : E → ℝ, LipschitzWith K ψ → ∀ ε : ℝ, MeasurableSet {x | ε < ψ x} := fun ψ h ε =>
    (isOpen_lt continuous_const h.continuous).measurableSet
  have half : ∀ ψ : E → ℝ, LipschitzWith K ψ → HasCompactSupport ψ → (∀ x ∈ P, ψ x = 0) →
      ∫ x, {x | 0 < ψ x}.indicator (fun x => fderiv ℝ ψ x (F x)) x = 0 := fun ψ lψ cψ zψ => by
    have step : ∀ ε : ℝ, 0 < ε → ∫ x, {x | ε < ψ x}.indicator (fun x => fderiv ℝ ψ x (F x)) x = 0 := fun ε hε => by
      have lc := cut_lipschitz lψ ε
      have cc : HasCompactSupport (cut ε ψ) := cut_compact' (by
        have h1 := hasCompactSupport_iff_eventuallyEq.mp cψ
        rw [coclosedCompact_eq_cocompact] at h1
        filter_upwards [h1] with x hx
        rw [hx]; exact hε)
      have hδ : 0 < ε / ((K : ℝ) + 1) / 2 := by positivity
      have h1 := test_of_smooth hF hL lc cc (by
        filter_upwards [(bumps_tendsto (E := E)).eventually (gt_mem_nhds hδ)] with n hn
        have h2 : Disjoint (tsupport (smooth (bumps n) (cut ε ψ))) P := by
          rw [Set.disjoint_right]
          intro x hx hmem
          refine (notMem_tsupport_iff_eventuallyEq.mpr ?_) hmem
          filter_upwards [ball_mem_nhds x hδ] with y hy
          refine smooth_zero_at (bumps n) hn.le fun z hz => cut_zero_near lψ ε (zψ x hx) z ?_
          rw [mem_ball] at *
          have := dist_triangle z y x
          linarith
        simpa using H _ (smooth_contDiff _ lc) (smooth_compact _ cc) h2)
      simp only [zero_mul, add_zero, cut_fderiv lψ.continuous] at h1
      refine (integral_congr_ae (ae_of_all _ fun x => ?_)).trans h1
      simp only [indicator_apply, mem_ofPred_eq]
      split_ifs <;> simp
    have hlim := tendsto_integral_of_dominated_convergence (μ := (volume : Measure E))
      (F := fun (n : ℕ) x => {x | 1 / ((n : ℝ) + 1) < ψ x}.indicator (fun x => fderiv ℝ ψ x (F x)) x)
      (f := fun x => {x | 0 < ψ x}.indicator (fun x => fderiv ℝ ψ x (F x)) x) (fun x => ‖fderiv ℝ ψ x (F x)‖)
      (fun n => (hI ψ lψ cψ).aestronglyMeasurable.indicator (hm ψ lψ _)) (hI ψ lψ cψ).norm
      (fun n => ae_of_all _ fun x => norm_indicator_le_norm_self _ _) (ae_of_all _ fun x => ?_)
    · simp only [fun n : ℕ => step (1 / ((n : ℝ) + 1)) Nat.one_div_pos_of_nat] at hlim
      exact (tendsto_nhds_unique hlim tendsto_const_nhds)
    · by_cases hx : 0 < ψ x
      · refine tendsto_const_nhds.congr' ?_
        filter_upwards [tendsto_one_div_add_atTop_nhds_zero_nat.eventually (gt_mem_nhds hx)] with n hn
        rw [indicator_of_mem (show x ∈ {x | 0 < ψ x} from hx), indicator_of_mem (show x ∈ {x | 1 / ((n : ℝ) + 1) < ψ x} from hn)]
      · refine tendsto_const_nhds.congr fun n => ?_
        rw [indicator_of_notMem (show x ∉ {x | 0 < ψ x} from hx), indicator_of_notMem]
        exact fun h => hx (lt_trans Nat.one_div_pos_of_nat h)
  have hn : LipschitzWith K fun x => -φ x := hφ.neg
  have cn : HasCompactSupport fun x => -φ x := hc.neg
  have h1 := half φ hφ hc h0
  have h2 := half (fun x => -φ x) hn cn fun x hx => by rw [h0 x hx, neg_zero]
  have h3 : (fun x => fderiv ℝ φ x (F x)) =ᵐ[volume] fun x => {x | 0 < φ x}.indicator (fun x => fderiv ℝ φ x (F x)) x
      - {x | 0 < -φ x}.indicator (fun x => fderiv ℝ (fun x => -φ x) x (F x)) x := by
    filter_upwards [no_slope_at_zeros hφ] with x hx
    simp only [indicator_apply, mem_ofPred_eq, fderiv_fun_neg, neg_pos]
    rcases lt_trichotomy (φ x) 0 with h | h | h
    · rw [ite_eq_right h.le.not_gt, ite_eq_left h]; simp
    · rw [ite_eq_right h.le.not_gt, ite_eq_right h.ge.not_gt, hx h]; simp
    · rw [ite_eq_left h, ite_eq_right h.le.not_gt, sub_zero]
  rw [integral_congr_ae h3, integral_sub ((hI φ hφ hc).indicator (hm φ hφ 0)) ((hI _ hn cn).indicator (hm _ hn 0)), h1, h2, sub_zero]

/-- a slope that is zero up to the height eps and tends to one above it as eps -> 0 -/
def rampSlope (ε u : ℝ) : ℝ := max (|u| - ε) 0 / max |u| ε

/-- a once smooth step with that slope -/
def ramp (ε s : ℝ) : ℝ := ∫ u in (0 : ℝ)..s, rampSlope ε u

section ramp

variable {ε : ℝ} (hε : 0 < ε)
include hε

theorem rampSlope_continuous : Continuous (rampSlope ε) :=
  Continuous.div (by fun_prop) (by fun_prop) fun _ => (lt_max_of_lt_right hε).ne'

theorem rampSlope_nonneg (u : ℝ) : 0 ≤ rampSlope ε u := div_nonneg (le_max_right _ _) (lt_max_of_lt_right hε).le

theorem rampSlope_le (u : ℝ) : rampSlope ε u ≤ 1 :=
  (div_le_one (lt_max_of_lt_right hε)).mpr (max_le ((by linarith : |u| - ε ≤ |u|).trans (le_max_left _ _))
    (lt_max_of_lt_right hε).le)

theorem rampSlope_zero {u : ℝ} (hu : |u| ≤ ε) : rampSlope ε u = 0 := by
  rw [rampSlope, max_eq_right (by linarith), zero_div]

theorem ramp_hasDerivAt (s : ℝ) : HasDerivAt (ramp ε) (rampSlope ε s) s :=
  ((rampSlope_continuous hε).integral_hasStrictDerivAt 0 s).hasDerivAt

theorem ramp_contDiff : ContDiff ℝ 1 (ramp ε) :=
  contDiff_one_iff_deriv.mpr ⟨fun s => (ramp_hasDerivAt hε s).differentiableAt, by
    rw [show deriv (ramp ε) = rampSlope ε from funext fun s => (ramp_hasDerivAt hε s).deriv]; exact rampSlope_continuous hε⟩

theorem ramp_zero {s : ℝ} (hs : |s| ≤ ε) : ramp ε s = 0 := by
  rw [ramp, intervalIntegral.integral_congr (g := fun _ => 0) fun u hu => rampSlope_zero hε ?_, intervalIntegral.integral_zero]
  have h1 : |u - 0| ≤ |s - 0| := abs_sub_left_of_mem_uIcc hu
  simpa using h1.trans (by simpa using hs)

theorem ramp_le (s : ℝ) : |ramp ε s| ≤ |s| := by
  have h := intervalIntegral.norm_integral_le_of_norm_le_const (a := (0 : ℝ)) (b := s) (f := rampSlope ε) (C := 1) fun u _ => by
    rw [Real.norm_of_nonneg (rampSlope_nonneg hε u)]; exact rampSlope_le hε u
  rw [one_mul, sub_zero] at h; exact h

end ramp

theorem rampSlope_tendsto {u : ℝ} (hu : u ≠ 0) : Tendsto (fun n : ℕ => rampSlope (1 / ((n : ℝ) + 1)) u) atTop (𝓝 1) := by
  have h0 : 0 < |u| := abs_pos.mpr hu
  have h1 : Tendsto (fun n : ℕ => (|u| - 1 / ((n : ℝ) + 1)) / |u|) atTop (𝓝 ((|u| - 0) / |u|)) :=
    (tendsto_one_div_add_atTop_nhds_zero_nat.const_sub _).div_const _
  rw [sub_zero, div_self h0.ne'] at h1
  refine h1.congr' ?_
  filter_upwards [tendsto_one_div_add_atTop_nhds_zero_nat.eventually (gt_mem_nhds h0)] with n hn
  rw [rampSlope, max_eq_left (by linarith), max_eq_left hn.le]

theorem flow_measurable (f : E → ℝ) : Measurable fun x => flux (∇ f x) := by
  have h1 : Measurable fun x => ∇ f x := (InnerProductSpace.toDual ℝ E).symm.continuous.measurable.comp (measurable_fderiv ℝ f)
  exact ((measurable_const.sub (h1.norm.pow_const 2)).sqrt.inv).smul h1

/-- the flow is not longer than one plus twice its product with the slope -/
theorem flux_le {v : E} (hv : ‖v‖ < 1) : ‖flux v‖ ≤ 1 + 2 * ⟪v, flux v⟫_ℝ := by
  have h1 := one_sub_sq_pos hv
  have h2 := Real.sqrt_pos.mpr h1
  have h3 := Real.sq_sqrt h1.le
  have hn := norm_nonneg v
  rw [flux, norm_smul, Real.norm_of_nonneg (inv_nonneg.mpr h2.le), real_inner_smul_right, real_inner_self_eq_norm_sq]
  rcases le_total ‖v‖ (1 / 2) with h | h
  · have h4 : ‖v‖ ≤ √(1 - ‖v‖ ^ 2) := by
      refine Real.le_sqrt_of_sq_le ?_; nlinarith
    have h5 : (√(1 - ‖v‖ ^ 2))⁻¹ * ‖v‖ ≤ 1 := by rw [inv_mul_le_iff₀ h2, mul_one]; exact h4
    have h6 : 0 ≤ (√(1 - ‖v‖ ^ 2))⁻¹ * ‖v‖ ^ 2 := by positivity
    linarith
  · have h4 : ‖v‖ ≤ 2 * ‖v‖ ^ 2 := by nlinarith
    have h5 := mul_le_mul_of_nonneg_left h4 (inv_nonneg.mpr h2.le)
    linarith

/-- **The flow near a singular point is finite by itself.** f: a slice that never outruns light, twice smooth around x0 but not at x0, with the
trace of its bending zero there. Then A(grad f) has a finite total near x0. So nothing is asked by asking for it. -/
theorem flux_finite_at {f : E → ℝ} {x₀ : E} (lf : LipschitzWith 1 f) {r : ℝ} (hr : 0 < r)
    (h2 : ∀ x ∈ ball x₀ (2 * r), x ≠ x₀ → ContDiffAt ℝ 2 f x) (hs : ∀ x ∈ ball x₀ (2 * r), x ≠ x₀ → ‖∇ f x‖ < 1)
    (h0 : ∀ x ∈ ball x₀ (2 * r), x ≠ x₀ → expansion f x = 0) :
    IntegrableAtFilter (fun x => flux (∇ f x)) (𝓝 x₀) volume := by
  let χ : ContDiffBump x₀ := ⟨r / 2, r, by positivity, by linarith⟩
  have hts : tsupport χ = closedBall x₀ r := χ.tsupport_eq
  have hin : ∀ x ∈ tsupport χ, x ∈ ball x₀ (2 * r) := fun x hx => by
    rw [hts] at hx; exact closedBall_subset_ball (by linarith) hx
  have hAc : ∀ x ∈ tsupport χ, x ≠ x₀ → ContDiffAt ℝ 1 (fun x => flux (∇ f x)) x := fun x hx hne =>
    flow_contDiffAt (h2 x (hin x hx) hne) (hs x (hin x hx) hne)
  have hχd : Differentiable ℝ χ := χ.contDiff.differentiable (n := 1) one_ne_zero
  have hoff : ∀ x ∉ tsupport χ, χ =ᶠ[𝓝 x] 0 := fun x hx => notMem_tsupport_iff_eventuallyEq.mp hx
  -- the flow through the edge of the bump
  have hJ : Integrable fun x => fderiv ℝ χ x (flux (∇ f x)) := by
    have hcont : Continuous fun x => fderiv ℝ χ x (flux (∇ f x)) := continuous_iff_continuousAt.mpr fun x => by
      by_cases hx : x ∈ tsupport χ
      · rcases eq_or_ne x x₀ with rfl | hne
        · refine (continuousAt_const (y := (0 : ℝ))).congr ?_
          filter_upwards [ball_mem_nhds x χ.rIn_pos] with y hy
          have h3 : (χ : E → ℝ) =ᶠ[𝓝 y] fun _ => 1 := by
            filter_upwards [isOpen_ball.mem_nhds hy] with z hz using χ.one_of_mem_closedBall (ball_subset_closedBall hz)
          rw [h3.fderiv_eq, fderiv_const_apply]; simp
        · exact (χ.contDiff.continuous_fderiv (n := 1) one_ne_zero).continuousAt.clm_apply (hAc x hx hne).continuousAt
      · refine (continuousAt_const (y := (0 : ℝ))).congr ?_
        filter_upwards [(isClosed_tsupport χ).isOpen_compl.mem_nhds hx] with y hy
        rw [fderiv_of_notMem_tsupport ℝ hy]; simp
    refine hcont.integrable_of_hasCompactSupport ((χ.hasCompactSupport.fderiv ℝ).mono fun x hx => ?_)
    contrapose! hx
    simp only [Function.mem_support, not_not] at hx ⊢
    rw [hx]; simp
  have hheight : ∀ x ∈ tsupport χ, |f x - f x₀| ≤ r := fun x hx => by
    have h3 := lf.dist_le_mul x x₀
    rw [hts, mem_closedBall] at hx
    rw [Real.dist_eq, NNReal.coe_one, one_mul] at h3
    exact h3.trans hx
  -- the tests: bump times step
  have key : ∀ ε : ℝ, 0 < ε → Integrable (fun x => χ x * (rampSlope ε (f x - f x₀) * ⟪∇ f x, flux (∇ f x)⟫_ℝ)) ∧
      ∫ x, χ x * (rampSlope ε (f x - f x₀) * ⟪∇ f x, flux (∇ f x)⟫_ℝ) ≤ ∫ x, r * ‖fderiv ℝ χ x (flux (∇ f x))‖ := fun ε hε => by
    have hnear : ∀ᶠ x in 𝓝 x₀, ramp ε (f x - f x₀) = 0 := by
      filter_upwards [ball_mem_nhds x₀ hε] with x hx
      have h3 := lf.dist_le_mul x x₀
      rw [Real.dist_eq, NNReal.coe_one, one_mul] at h3
      exact ramp_zero hε (h3.trans (mem_ball.mp hx).le)
    have hφ : ContDiff ℝ 1 fun x => χ x * ramp ε (f x - f x₀) := contDiff_iff_contDiffAt.mpr fun x => by
      by_cases hx : x ∈ tsupport χ
      · rcases eq_or_ne x x₀ with rfl | hne
        · refine (contDiffAt_const (c := (0 : ℝ))).congr_of_eventuallyEq ?_
          filter_upwards [hnear] with y hy
          rw [hy, mul_zero]
        · have h3 : ContDiffAt ℝ 1 (fun y => f y - f x₀) x := ((h2 x (hin x hx) hne).of_le (by norm_num)).sub contDiffAt_const
          exact χ.contDiffAt.mul ((ramp_contDiff hε).contDiffAt.comp x h3)
      · refine (contDiffAt_const (c := (0 : ℝ))).congr_of_eventuallyEq ?_
        filter_upwards [hoff x hx] with y hy
        rw [hy]; simp
    have hc : HasCompactSupport fun x => χ x * ramp ε (f x - f x₀) := χ.hasCompactSupport.mul_right
    have hsub : ∀ x ∈ tsupport (fun x => χ x * ramp ε (f x - f x₀)), x ∈ tsupport χ ∧ x ≠ x₀ := fun x hx =>
      ⟨tsupport_mul_subset_left hx, fun h => by
        refine notMem_tsupport_iff_eventuallyEq.mpr ?_ hx
        rw [h]
        filter_upwards [hnear] with y hy
        rw [hy]; simp⟩
    obtain ⟨i1, -, h3⟩ := by_parts (A := fun x => flux (∇ f x)) (fun x hx => hAc x (hsub x hx).1 (hsub x hx).2) hφ hc
    have h4 : ∫ x, fderiv ℝ (fun x => χ x * ramp ε (f x - f x₀)) x (flux (∇ f x)) = 0 := by
      rw [h3, neg_eq_zero]
      refine integral_eq_zero_of_ae (ae_of_all _ fun x => ?_)
      change χ x * ramp ε (f x - f x₀) * expansion f x = 0
      by_cases hx : x ∈ tsupport (fun x => χ x * ramp ε (f x - f x₀))
      · rw [h0 x (hin x (hsub x hx).1) (hsub x hx).2, mul_zero]
      · rw [show χ x * ramp ε (f x - f x₀) = 0 from
          image_eq_zero_of_notMem_tsupport (f := fun x => χ x * ramp ε (f x - f x₀)) hx, zero_mul]
    have h5 : ∀ x, fderiv ℝ (fun x => χ x * ramp ε (f x - f x₀)) x (flux (∇ f x))
        = ramp ε (f x - f x₀) * fderiv ℝ χ x (flux (∇ f x))
          + χ x * (rampSlope ε (f x - f x₀) * ⟪∇ f x, flux (∇ f x)⟫_ℝ) := fun x => by
      by_cases hx : x ∈ tsupport χ
      · rcases eq_or_ne x x₀ with rfl | hne
        · have h6 : (fun y => χ y * ramp ε (f y - f x)) =ᶠ[𝓝 x] fun _ => 0 := by
            filter_upwards [hnear] with y hy
            rw [hy, mul_zero]
          rw [h6.fderiv_eq, fderiv_const_apply, sub_self, ramp_zero hε (by simpa using hε.le),
            rampSlope_zero hε (by simpa using hε.le)]
          simp
        · have h6 : HasFDerivAt (fun y => f y - f x₀) (fderiv ℝ f x) x :=
            ((h2 x (hin x hx) hne).differentiableAt (by norm_num)).hasFDerivAt.sub_const _
          have h7 := (hχd x).hasFDerivAt.fun_mul ((ramp_hasDerivAt hε (f x - f x₀)).comp_hasFDerivAt x h6)
          have h8 : fderiv ℝ (fun x => χ x * ramp ε (f x - f x₀)) x = _ := h7.fderiv
          rw [h8, inner_gradient_left]
          simp only [add_apply, smul_apply, smul_eq_mul, Function.comp_apply]
          ring
      · have h6 : (fun y => χ y * ramp ε (f y - f x₀)) =ᶠ[𝓝 x] fun _ => 0 := by
          filter_upwards [hoff x hx] with y hy
          rw [hy]; simp
        rw [h6.fderiv_eq, fderiv_const_apply, fderiv_of_notMem_tsupport ℝ hx, image_eq_zero_of_notMem_tsupport hx]; simp
    have hb : ∀ x, ‖ramp ε (f x - f x₀) * fderiv ℝ χ x (flux (∇ f x))‖ ≤ r * ‖fderiv ℝ χ x (flux (∇ f x))‖ := fun x => by
      rw [norm_mul]
      by_cases hx : x ∈ tsupport χ
      · exact mul_le_mul_of_nonneg_right ((ramp_le hε _).trans (hheight x hx)) (norm_nonneg _)
      · rw [fderiv_of_notMem_tsupport ℝ hx]; simp
    have i2 : Integrable fun x => ramp ε (f x - f x₀) * fderiv ℝ χ x (flux (∇ f x)) :=
      (hJ.norm.const_mul r).mono' (((ramp_contDiff hε).continuous.comp
        (lf.continuous.sub continuous_const)).aestronglyMeasurable.mul hJ.aestronglyMeasurable) (ae_of_all _ hb)
    have i3 : Integrable fun x => χ x * (rampSlope ε (f x - f x₀) * ⟪∇ f x, flux (∇ f x)⟫_ℝ) := by
      refine (i1.sub i2).congr (ae_of_all _ fun x => ?_)
      simp only [Pi.sub_apply]
      rw [h5 x]; ring
    refine ⟨i3, ?_⟩
    simp only [h5] at h4
    rw [integral_add i2 i3] at h4
    have h6 := norm_integral_le_of_norm_le (hJ.norm.const_mul r) (ae_of_all _ hb)
    have h7 := neg_abs_le (∫ x, ramp ε (f x - f x₀) * fderiv ℝ χ x (flux (∇ f x)))
    rw [Real.norm_eq_abs] at h6
    linarith
  -- the limit
  have hG : ∀ x, 0 ≤ ⟪∇ f x, flux (∇ f x)⟫_ℝ := fun x => by
    rw [flux, real_inner_smul_right]; exact mul_nonneg (inv_nonneg.mpr (Real.sqrt_nonneg _)) real_inner_self_nonneg
  set g : ℕ → E → ℝ := fun n x => χ x * (rampSlope (1 / ((n : ℝ) + 1)) (f x - f x₀) * ⟪∇ f x, flux (∇ f x)⟫_ℝ) with hg
  have hgi : ∀ n, Integrable (g n) := fun n => (key _ Nat.one_div_pos_of_nat).1
  have hg0 : ∀ n x, 0 ≤ g n x := fun n x =>
    mul_nonneg χ.nonneg (mul_nonneg (rampSlope_nonneg Nat.one_div_pos_of_nat _) (hG x))
  have hlim : ∀ x, Tendsto (fun n => g n x) atTop (𝓝 (if f x = f x₀ then 0 else χ x * ⟪∇ f x, flux (∇ f x)⟫_ℝ)) := fun x => by
    split_ifs with hx
    · refine tendsto_const_nhds.congr fun n => ?_
      rw [hg]; simp only
      rw [hx, sub_self, rampSlope_zero Nat.one_div_pos_of_nat (by rw [abs_zero]; exact Nat.one_div_pos_of_nat.le), zero_mul, mul_zero]
    · have h3 := ((rampSlope_tendsto (sub_ne_zero.mpr hx)).mul_const ⟪∇ f x, flux (∇ f x)⟫_ℝ).const_mul (χ x)
      rwa [one_mul] at h3
  have hfin : Integrable fun x => if f x = f x₀ then 0 else χ x * ⟪∇ f x, flux (∇ f x)⟫_ℝ := by
    refine ⟨aestronglyMeasurable_of_tendsto_ae atTop (fun n => (hgi n).aestronglyMeasurable) (ae_of_all _ hlim), ?_⟩
    have h3 : ∫⁻ x, ‖(if f x = f x₀ then 0 else χ x * ⟪∇ f x, flux (∇ f x)⟫_ℝ : ℝ)‖ₑ ≤ liminf (fun n => ∫⁻ x, ‖g n x‖ₑ) atTop := by
      refine le_trans (le_of_eq (lintegral_congr fun x => ?_)) (lintegral_liminf_le' fun n => (hgi n).aestronglyMeasurable.enorm)
      exact ((hlim x).enorm.liminf_eq).symm
    have h4 : ∀ n, ∫⁻ x, ‖g n x‖ₑ ≤ ENNReal.ofReal (∫ x, r * ‖fderiv ℝ χ x (flux (∇ f x))‖) := fun n => by
      have h5 : ∫ x, ‖g n x‖ = ∫ x, g n x := integral_congr_ae (ae_of_all _ fun x => Real.norm_of_nonneg (hg0 n x))
      rw [← ofReal_integral_norm_eq_lintegral_enorm (hgi n), h5]
      exact ENNReal.ofReal_le_ofReal (key (1 / ((n : ℝ) + 1)) Nat.one_div_pos_of_nat).2
    have h5 : liminf (fun n => ∫⁻ x, ‖g n x‖ₑ) atTop ≤ ENNReal.ofReal (∫ x, r * ‖fderiv ℝ χ x (flux (∇ f x))‖) :=
      (liminf_le_liminf (Eventually.of_forall h4)).trans (le_of_eq (liminf_const _))
    exact (h3.trans h5).trans_lt ENNReal.ofReal_lt_top
  have h3 : ∀ᵐ x, f x - f x₀ = 0 → fderiv ℝ (fun x => f x - f x₀) x = 0 :=
    no_slope_at_zeros (K := 1) (LipschitzWith.of_dist_le_mul fun x y => by rw [dist_sub_right]; exact lf.dist_le_mul x y)
  refine ⟨ball x₀ (r / 2), ball_mem_nhds _ (by positivity), ?_⟩
  have hfr : IsFiniteMeasure ((volume : Measure E).restrict (ball x₀ (r / 2))) :=
    ⟨by rw [Measure.restrict_apply_univ]; exact measure_ball_lt_top⟩
  refine Integrable.mono' ((integrable_const (1 : ℝ)).add ((hfin.restrict (s := ball x₀ (r / 2))).const_mul 2))
    (flow_measurable f).aestronglyMeasurable ?_
  rw [ae_restrict_iff' measurableSet_ball]
  filter_upwards [h3] with x hx hxb
  have h4 : χ x = 1 := χ.one_of_mem_closedBall (ball_subset_closedBall hxb)
  have h5 : x ∈ ball x₀ (2 * r) := ball_subset_ball (by linarith) hxb
  simp only [Pi.add_apply]
  split_ifs with hfx
  · have h6 := hx (sub_eq_zero.mpr hfx)
    rw [fderiv_sub_const] at h6
    have h7 : ∇ f x = 0 := by rw [← norm_eq_zero, norm_grad, h6, norm_zero]
    rw [h7, flux_zero, norm_zero]; norm_num
  · have hne : x ≠ x₀ := fun h => hfx (by rw [h])
    rw [h4, one_mul]
    exact flux_le (hs x h5 hne)

/-- the flow is finite near every place, if the slice passes through finitely many singular events -/
theorem flux_finite {S : Set (E × ℝ)} {f : E → ℝ} (hf : Slice S f) (hP : {x | (x, f x) ∈ S}.Finite)
    (h2 : ∀ x, (x, f x) ∉ S → ContDiffAt ℝ 2 f x) (h0 : ∀ x, (x, f x) ∉ S → expansion f x = 0) :
    LocallyIntegrable (fun x => flux (∇ f x)) volume := fun x₀ => by
  by_cases hx : (x₀, f x₀) ∈ S
  · have h3 : ({x | (x, f x) ∈ S} \ {x₀})ᶜ ∈ 𝓝 x₀ := (hP.sdiff).isClosed.isOpen_compl.mem_nhds fun h => h.2 rfl
    obtain ⟨δ, hδ, hb⟩ := Metric.mem_nhds_iff.mp h3
    have h4 : ∀ x ∈ ball x₀ (2 * (δ / 2)), x ≠ x₀ → (x, f x) ∉ S := fun x hx1 hne hS =>
      hb (by rwa [mul_div_cancel₀ δ two_ne_zero] at hx1) ⟨hS, hne⟩
    exact flux_finite_at hf.lipschitz (half_pos hδ) (fun x h hne => h2 x (h4 x h hne)) (fun x h hne => hf.space x (h4 x h hne))
      fun x h hne => h0 x (h4 x h hne)
  · exact (flow_contDiffAt (h2 x₀ hx) (hf.space x₀ hx)).continuousAt.tendsto.integrableAtFilter
      (flow_measurable f).aestronglyMeasurable.stronglyMeasurableAtFilter (Measure.finiteAt_nhds _ _)

theorem without_rule_of_expansion {S : Set (E × ℝ)} {f : E → ℝ} (hf : Slice S f)
    (h2 : ∀ x, (x, f x) ∉ S → ContDiffAt ℝ 2 f x) (h0 : ∀ x, (x, f x) ∉ S → expansion f x = 0)
    (hl : LocallyIntegrable (fun x => flux (∇ f x)) volume) : EvenWithoutRule S f :=
  ⟨hl, fun φ h1 h3 h4 => by
    obtain ⟨K, hK⟩ := h1.lipschitzWith_of_hasCompactSupport h3 (by simp)
    simp only [inner_grad]
    refine test_at_of_near hl (P := {x | (x, f x) ∈ S}) (fun ψ h5 h6 h7 => ?_) hK h3 h4
    have hoff : ∀ y ∈ tsupport ψ, (y, f y) ∉ S := fun y hy => disjoint_left.mp h7 hy
    rw [(by_parts (fun y hy => flow_contDiffAt (h2 y (hoff y hy)) (hf.space y (hoff y hy))) (h5.of_le (by simp)) h6).2.2, neg_eq_zero]
    refine integral_eq_zero_of_ae (ae_of_all _ fun y => ?_)
    change ψ y * expansion f y = 0
    by_cases hy : y ∈ tsupport ψ
    · rw [h0 y (hoff y hy), mul_zero]
    · rw [image_eq_zero_of_notMem_tsupport hy, zero_mul]⟩

/-- **Without the rule = the trace of the bending is zero wherever the slice is smooth, and nothing more.** -/
theorem without_rule_iff {S : Set (E × ℝ)} {f : E → ℝ} (hf : Slice S f) (hP : {x | (x, f x) ∈ S}.Finite)
    (h2 : ∀ x, (x, f x) ∉ S → ContDiffAt ℝ 2 f x) :
    EvenWithoutRule S f ↔ ∀ x, (x, f x) ∉ S → ∀ B, IsBending f x B → LinearMap.trace ℝ E B.toLinearMap = 0 := by
  refine ⟨fun e x hx B hB => ?_, fun h => ?_⟩
  · rw [trace_of_bending (h2 x hx) (hf.space x hx) hB]
    exact e.expansion_zero hf hP.isClosed hx (h2 x hx)
  · have h0 : ∀ x, (x, f x) ∉ S → expansion f x = 0 := fun x hx => h x hx _ (bending (h2 x hx) (hf.space x hx))
    exact without_rule_of_expansion hf h2 h0 (flux_finite hf hP h2 h0)

end

end LCC24

#print axioms LCC24.expansion_continuousAt
#print axioms LCC24.EvenWithoutRule.expansion_zero
#print axioms LCC24.test_at_of_near
#print axioms LCC24.rampSlope_continuous
#print axioms LCC24.rampSlope_nonneg
#print axioms LCC24.rampSlope_le
#print axioms LCC24.rampSlope_zero
#print axioms LCC24.ramp_hasDerivAt
#print axioms LCC24.ramp_contDiff
#print axioms LCC24.ramp_zero
#print axioms LCC24.ramp_le
#print axioms LCC24.rampSlope_tendsto
#print axioms LCC24.flow_measurable
#print axioms LCC24.flux_le
#print axioms LCC24.flux_finite_at
#print axioms LCC24.flux_finite
#print axioms LCC24.without_rule_of_expansion
#print axioms LCC24.without_rule_iff
