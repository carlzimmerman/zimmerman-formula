import LCC28_Polar

/-!
# LCC28, part 3: rises along a line and the sums that pay for them

Nothing here speaks of slices. A function of one number that has a slope everywhere cannot rise by more than the sum of the size of its
slope. The sums are taken in the numbers from nil to infinity, infinity allowed, so nothing has to be assumed about them.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ENNReal

namespace LCC28

noncomputable section

/-- a rise between two places is paid for by the slope between them -/
theorem rise_le {h : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b) (hd : ∀ s ∈ Icc a b, DifferentiableAt ℝ h s) :
    ENNReal.ofReal |h b - h a| ≤ ∫⁻ s in Ioc a b, ENNReal.ofReal |deriv h s| := by
  by_cases ht : ∫⁻ s in Ioc a b, ENNReal.ofReal |deriv h s| = ∞
  · rw [ht]; exact le_top
  have hi : IntegrableOn (deriv h) (Ioc a b) := by
    refine ⟨(measurable_deriv h).aestronglyMeasurable, ?_⟩
    have e : ∫⁻ s in Ioc a b, ‖deriv h s‖ₑ = ∫⁻ s in Ioc a b, ENNReal.ofReal |deriv h s| :=
      lintegral_congr fun s => Real.enorm_eq_ofReal_abs _
    rw [HasFiniteIntegral, e]; exact lt_top_iff_ne_top.mpr ht
  have h1 : ∫ s in a..b, deriv h s = h b - h a :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s hs => (hd s (by rwa [uIcc_of_le hab] at hs)).hasDerivAt)
      ((intervalIntegrable_iff_integrableOn_Ioc_of_le hab).mpr hi)
  rw [← h1, intervalIntegral.integral_of_le hab, ← Real.enorm_eq_ofReal_abs]
  refine (enorm_integral_le_lintegral_enorm _).trans (le_of_eq ?_)
  exact lintegral_congr fun s => Real.enorm_eq_ofReal_abs _

/-- the same out to infinity, where the function goes to `M` -/
theorem rise_to {h : ℝ → ℝ} {a M : ℝ} (hd : ∀ s, a ≤ s → DifferentiableAt ℝ h s) (hM : Tendsto h atTop (𝓝 M)) :
    ENNReal.ofReal (M - h a) ≤ ∫⁻ s in Ioi a, ENNReal.ofReal |deriv h s| := by
  have h1 : Tendsto (fun b => ENNReal.ofReal (h b - h a)) atTop (𝓝 (ENNReal.ofReal (M - h a))) :=
    (ENNReal.continuous_ofReal.tendsto _).comp (hM.sub_const _)
  refine le_of_tendsto h1 ?_
  filter_upwards [eventually_ge_atTop a] with b hb
  calc ENNReal.ofReal (h b - h a) ≤ ENNReal.ofReal |h b - h a| := ENNReal.ofReal_le_ofReal (le_abs_self _)
    _ ≤ ∫⁻ s in Ioc a b, ENNReal.ofReal |deriv h s| := rise_le hb fun s hs => hd s hs.1
    _ ≤ _ := lintegral_mono_set Ioc_subset_Ioi_self

/-- the sum of a slope that is nowhere negative is the rise -/
theorem sum_slope {F g : ℝ → ℝ} {a M : ℝ} (hF : ∀ s ∈ Ici a, HasDerivAt F (g s) s) (hg : ∀ s ∈ Ioi a, 0 ≤ g s)
    (hM : Tendsto F atTop (𝓝 M)) : ∫⁻ s in Ioi a, ENNReal.ofReal (g s) = ENNReal.ofReal (M - F a) := by
  rw [← integral_Ioi_of_hasDerivAt_of_nonneg' hF hg hM, ofReal_integral_eq_lintegral_ofReal
    (integrableOn_Ioi_deriv_of_nonneg' hF hg hM)]
  exact (ae_restrict_mem measurableSet_Ioi).mono fun s hs => hg s hs

/-- the same on a bounded stretch; the slope need be known only strictly inside -/
theorem sum_slope_between {F g : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b) (hc : ContinuousOn F (Icc a b))
    (hF : ∀ s ∈ Ioo a b, HasDerivAt F (g s) s) (hg : ∀ s ∈ Ioo a b, 0 ≤ g s) :
    ∫⁻ s in Ioo a b, ENNReal.ofReal (g s) = ENNReal.ofReal (F b - F a) := by
  have hi := intervalIntegral.integrableOn_deriv_of_nonneg hc hF hg
  have h1 := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hab hc hF
    ((intervalIntegrable_iff_integrableOn_Ioc_of_le hab).mpr hi)
  have hi' : IntegrableOn g (Ioo a b) := hi.mono_set Ioo_subset_Ioc_self
  rw [← h1, intervalIntegral.integral_of_le hab, integral_Ioc_eq_integral_Ioo, ofReal_integral_eq_lintegral_ofReal hi']
  exact (ae_restrict_mem measurableSet_Ioo).mono fun s hs => hg s hs

/-- the sum of `c / s²` beyond `a` is `c / a` -/
theorem sum_inv_sq {a c : ℝ} (ha : 0 < a) (hc : 0 ≤ c) :
    ∫⁻ s in Ioi a, ENNReal.ofReal (c / s ^ 2) = ENNReal.ofReal (c / a) := by
  have h := sum_slope (F := fun s => -(c / s)) (g := fun s => c / s ^ 2) (a := a) (M := 0) (fun s hs => ?_) (fun s hs => ?_) ?_
  · rw [h]; congr 1; ring
  · have hs0 : s ≠ 0 := (ha.trans_le hs).ne'
    have h1 := ((hasDerivAt_inv hs0).const_mul c).neg
    refine (h1.congr_deriv ?_).congr_of_eventuallyEq (Eventually.of_forall fun y => ?_)
    · field_simp
    · simp [div_eq_mul_inv]
  · positivity
  · have h1 := (tendsto_inv_atTop_zero (𝕜 := ℝ)).const_mul (-c)
    rw [mul_zero] at h1
    exact h1.congr fun s => by rw [div_eq_mul_inv]; ring

/-- the sum of `c / (s √s)` beyond `a` is `2 c / √a` -/
theorem sum_three_half {a c : ℝ} (ha : 0 < a) (hc : 0 ≤ c) :
    ∫⁻ s in Ioi a, ENNReal.ofReal (c / (s * √s)) = ENNReal.ofReal (2 * c / √a) := by
  have h := sum_slope (F := fun s => -(2 * c / √s)) (g := fun s => c / (s * √s)) (a := a) (M := 0)
    (fun s hs => ?_) (fun s hs => ?_) ?_
  · rw [h]; congr 1; ring
  · have hs0 : 0 < s := ha.trans_le hs
    have hq := Real.sqrt_pos.mpr hs0
    have h1 := (((Real.hasDerivAt_sqrt hs0.ne').inv hq.ne').const_mul (2 * c)).neg
    refine (h1.congr_deriv ?_).congr_of_eventuallyEq (Eventually.of_forall fun y => ?_)
    · rw [Real.sq_sqrt hs0.le]; field_simp
    · simp [div_eq_mul_inv]
  · have hs0 : 0 < s := ha.trans hs
    positivity
  · have h1 := ((tendsto_inv_atTop_zero (𝕜 := ℝ)).comp Real.tendsto_sqrt_atTop).const_mul (-(2 * c))
    rw [mul_zero] at h1
    exact h1.congr fun s => by simp only [Function.comp, div_eq_mul_inv]; ring

/-- going out along a ray one leaves every bounded piece of space -/
theorem ray_out {w : Space} (hw : ‖w‖ = 1) : Tendsto (fun r : ℝ => r • w) atTop (cocompact Space) := by
  rw [← cobounded_eq_cocompact, ← tendsto_norm_atTop_iff_cobounded]
  exact tendsto_id.congr' ((eventually_ge_atTop 0).mono fun r hr => (ray_norm hw hr).symm)

/-- what has a limit far away has it along every ray -/
theorem ray_tendsto {g : Space → ℝ} {M : ℝ} (h : Tendsto g (cocompact Space) (𝓝 M)) {w : Space} (hw : ‖w‖ = 1) :
    Tendsto (ray g w) atTop (𝓝 M) := h.comp (ray_out hw)

/-- If `x ≤ a θ + b/θ + c` for every `θ > 0`, then `x² ≤ 8 a b + 2 c²`. This stands in for the inequality of Cauchy and Schwarz. -/
theorem best_split {x a b c : ℝ} (hx : 0 ≤ x) (ha : 0 < a) (hb : 0 ≤ b)
    (h : ∀ θ : ℝ, 0 < θ → x ≤ a * θ + b / θ + c) : x ^ 2 ≤ 8 * (a * b) + 2 * c ^ 2 := by
  have key : x ≤ 2 * √(a * b) + c := by
    refine le_of_forall_pos_le_add fun e he => ?_
    rcases hb.eq_or_lt with rfl | hb
    · have h1 := h (e / a) (div_pos he ha)
      rw [mul_zero, Real.sqrt_zero, zero_div, mul_div_cancel₀ _ ha.ne'] at *
      linarith
    · have hab := Real.sqrt_pos.mpr (mul_pos ha hb)
      have h1 := h (√(a * b) / a) (div_pos hab ha)
      have e1 : a * (√(a * b) / a) = √(a * b) := by field_simp
      have e2 : b / (√(a * b) / a) = √(a * b) := by
        rw [div_div_eq_mul_div, div_eq_iff hab.ne', Real.mul_self_sqrt (mul_pos ha hb).le]; ring
      rw [e1, e2] at h1
      linarith
  have h2 := Real.sq_sqrt (mul_nonneg ha.le hb)
  have h3 := Real.sqrt_nonneg (a * b)
  nlinarith [sq_nonneg (2 * √(a * b) - c)]

end

end LCC28
