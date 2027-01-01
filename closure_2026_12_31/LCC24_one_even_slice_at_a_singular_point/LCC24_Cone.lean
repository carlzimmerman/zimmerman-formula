import LCC24_Space

/-!
# LCC24, beyond the brief: where in space-time the gap lies

Without the rule an event (x, t) may lie on more than one even slice. Singular event: p alone. Slices of any shape.
Inside p's light cone and on it (but not at time 0) there is one slice through the event; outside the cone, off time 0, there are exactly
two. With the rule there is one everywhere (`one_moment`).
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

/-- more pull, more slope -/
theorem slope_lt {C D s : ℝ} (hs : 0 < s) (h : C < D) : slope C s < slope D s := by
  have hu := slope_abs_lt C hs
  have hv := slope_abs_lt D hs
  have h1 := (pull_eq_iff hs hu).mpr rfl
  have h2 := (pull_eq_iff hs hv).mpr rfl
  by_contra hcon
  push Not at hcon
  rcases hcon.eq_or_lt with h3 | h3
  · rw [h3] at h2; linarith
  · have h4 := flux_monotone (E := ℝ) (v := slope C s) (w := slope D s) hu hv h3.ne'
    have e : ∀ u : ℝ, flux u = u / √(1 - u ^ 2) := fun u => by
      rw [flux, Real.norm_eq_abs, sq_abs, smul_eq_mul]; ring
    rw [e, e, real_inner_eq_re_inner] at h4
    simp only [inner, RCLike.re_to_real] at h4
    have h5 : 0 < slope C s - slope D s := by linarith
    have h6 : 0 < slope C s / √(1 - slope C s ^ 2) - slope D s / √(1 - slope D s ^ 2) :=
      pos_of_mul_pos_of_pos_left' h4 h5
    have h7 := mul_pos (pow_pos hs 2) h6
    rw [mul_sub, h1, h2] at h7
    linarith
where
  pos_of_mul_pos_of_pos_left' {a b : ℝ} (h : 0 < b * a) (hb : 0 < b) : 0 < a := by
    by_contra hc
    push Not at hc
    nlinarith

theorem hang_of_pos (T : ℝ) {r : ℝ} (hr : 0 < r) : hang T r = ∫ s in (0 : ℝ)..r, slope (T / A0 * |T / A0|) s := by
  rw [hang, prof_of_pos _ _ hr, zero_add]

theorem signed_square_lt {u v : ℝ} (h : u < v) : u * |u| < v * |v| := by
  rcases le_total 0 u with hu | hu
  · rw [abs_of_nonneg hu, abs_of_nonneg (hu.trans h.le)]; nlinarith
  · rcases le_total 0 v with hv | hv
    · rw [abs_of_nonpos hu, abs_of_nonneg hv]
      rcases hu.eq_or_lt with rfl | hu'
      · nlinarith
      · nlinarith [mul_pos_of_neg_of_neg hu' hu']
    · rw [abs_of_nonpos hu, abs_of_nonpos hv]; nlinarith

/-- at each place the slices that hang on p rise with their far time -/
theorem hang_strictMono {r : ℝ} (hr : 0 < r) : StrictMono fun T => hang T r := fun S T h => by
  have h1 : S / A0 * |S / A0| < T / A0 * |T / A0| := signed_square_lt (div_lt_div_of_pos_right h A0_pos)
  simp only [hang_of_pos _ hr]
  refine intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt hr (slope_continuous _).continuousOn
    (slope_continuous _).continuousOn (fun s hs => (slope_lt hs.1 h1).le) ⟨r, ⟨hr.le, le_rfl⟩, slope_lt hr h1⟩

theorem hang_continuous {r : ℝ} (hr : 0 < r) : Continuous fun T => hang T r := by
  simp only [hang_of_pos _ hr]
  refine intervalIntegral.continuous_of_dominated_interval (bound := fun _ => 1)
    (fun T => (slope_continuous _).aestronglyMeasurable) (fun T => ae_of_all _ fun s hs => ?_)
    intervalIntegrable_const (ae_of_all _ fun s hs => ?_)
  · rw [uIoc_of_le hr.le] at hs
    exact (slope_abs_lt _ hs.1).le
  · rw [uIoc_of_le hr.le] at hs
    have hs0 : 0 < s := hs.1
    unfold slope
    refine Continuous.div (by fun_prop) (by fun_prop) fun T => ?_
    have : 0 < s ^ 4 + (T / A0 * |T / A0|) ^ 2 := by positivity
    exact (Real.sqrt_pos.mpr this).ne'

theorem hang_neg (T r : ℝ) : hang (-T) r = -hang T r := by
  have h : ∀ s, slope (-T / A0 * |-T / A0|) s = -slope (T / A0 * |T / A0|) s := fun s => by
    have e : -T / A0 * |-T / A0| = -(T / A0 * |T / A0|) := by rw [neg_div, abs_neg]; ring
    rw [e, slope, slope, neg_sq, neg_div]
  simp only [hang, prof, h, intervalIntegral.integral_neg, zero_add]

/-- at the distance r the slices that hang on p come as near to the light from p as one likes -/
theorem hang_reaches {r t : ℝ} (hr : 0 < r) (ht : 0 ≤ t) (htr : t < r) : ∃ T, 0 ≤ T ∧ t ≤ hang T r := by
  have hu0 : 0 ≤ t / r := div_nonneg ht hr.le
  have hu1 : t / r < 1 := (div_lt_one hr).mpr htr
  set C := r ^ 2 * (t / r / √(1 - (t / r) ^ 2)) with hC
  have hC0 : 0 ≤ C := by positivity
  have h1 : t / r = slope C r := (pull_eq_iff hr (abs_lt.mpr ⟨by linarith, hu1⟩)).mp hC.symm
  have hT : √C * A0 / A0 * |√C * A0 / A0| = C := by
    rw [mul_div_cancel_right₀ _ A0_pos.ne', abs_of_nonneg (Real.sqrt_nonneg C), Real.mul_self_sqrt hC0]
  refine ⟨√C * A0, mul_nonneg (Real.sqrt_nonneg _) A0_pos.le, ?_⟩
  rw [hang_of_pos _ hr, hT]
  have h2 : ∫ _ in (0 : ℝ)..r, t / r ≤ ∫ s in (0 : ℝ)..r, slope C s := by
    refine intervalIntegral.integral_mono_on hr.le intervalIntegrable_const ((slope_continuous C).intervalIntegrable _ _)
      fun s hs => ?_
    rw [h1]
    rcases hC0.eq_or_lt with h0 | h0
    · rw [← h0, slope_zero, slope_zero]
    · unfold slope
      refine div_le_div_of_nonneg_left hC0 (Real.sqrt_pos.mpr (by positivity)) (Real.sqrt_le_sqrt ?_)
      have := pow_le_pow_left₀ hs.1 hs.2 4
      linarith
  rw [intervalIntegral.integral_const, sub_zero, smul_eq_mul, mul_div_cancel₀ _ hr.ne'] at h2
  exact h2

/-- **The slices that hang on p fill the outside of its light cone,** each event once. -/
theorem hang_fills {r t : ℝ} (hr : 0 < r) (ht : |t| < r) : ∃! T, hang T r = t := by
  have hex : ∀ t : ℝ, 0 ≤ t → t < r → ∃ T, hang T r = t := fun t h0 h1 => by
    obtain ⟨T, hT, h2⟩ := hang_reaches hr h0 h1
    have h3 : hang 0 r = 0 := by rw [hang, zero_div, zero_mul, prof_zero_pull]
    obtain ⟨T', -, h4⟩ := intermediate_value_Icc hT (hang_continuous hr).continuousOn ⟨h3.le.trans h0, h2⟩
    exact ⟨T', h4⟩
  have h1 := abs_lt.mp ht
  rcases le_total 0 t with h0 | h0
  · obtain ⟨T, hT⟩ := hex t h0 h1.2
    exact ⟨T, hT, fun T' hT' => (hang_strictMono hr).injective (hT'.trans hT.symm)⟩
  · obtain ⟨T, hT⟩ := hex (-t) (by linarith) (by linarith)
    refine ⟨-T, by simp only [hang_neg, hT, neg_neg], fun T' hT' => (hang_strictMono hr).injective ?_⟩
    simp only [hang_neg, hT, neg_neg, hT']

/-- the even slices, of any shape, without the rule, that have a far time and pass through the event (x, t) -/
def moments (x : Space) (t : ℝ) : Set (Space → ℝ) :=
  {f | (Slice {p} f ∧ EvenWithoutRule {p} f ∧ ∃ T, Tendsto f (cocompact Space) (𝓝 T)) ∧ f x = t}

theorem moments_eq (x : Space) (t : ℝ) : moments x t = {f | f = (fun _ => t) ∨ ∃ T, f = around (hang T) ∧ hang T ‖x‖ = t} := by
  ext f
  simp only [moments, mem_ofPred_eq]
  constructor
  · rintro ⟨⟨h1, h2, T, h3⟩, h4⟩
    have h5 : f ∈ ({(fun _ => T), around (hang T)} : Set (Space → ℝ)) := by
      rw [← without_rule_in_space T]; exact ⟨h1, h2, h3⟩
    rcases h5 with rfl | h5
    · left; funext y; exact h4
    · rw [mem_singleton_iff] at h5
      subst h5; exact Or.inr ⟨T, rfl, h4⟩
  · rintro (rfl | ⟨T, rfl, h⟩)
    · have h5 : (fun _ : Space => t) ∈ ({(fun _ => t), around (hang t)} : Set (Space → ℝ)) := by simp
      rw [← without_rule_in_space t] at h5
      exact ⟨⟨h5.1, h5.2.1, t, h5.2.2⟩, rfl⟩
    · have h5 : around (hang T) ∈ ({(fun _ => T), around (hang T)} : Set (Space → ℝ)) := by simp
      rw [← without_rule_in_space T] at h5
      exact ⟨⟨h5.1, h5.2.1, T, h5.2.2⟩, h⟩

/-- **No gap inside.** An event that light from p reaches, or from which light reaches p, lies on one even slice, with or without the rule. -/
theorem one_moment_inside {x : Space} {t : ℝ} (ht : t ≠ 0) (hx : ‖x‖ ≤ |t|) : moments x t = {fun _ => t} := by
  rw [moments_eq]
  ext f
  simp only [mem_ofPred_eq, mem_singleton_iff]
  refine ⟨fun h => h.resolve_right ?_, Or.inl⟩
  rintro ⟨T, -, h⟩
  rcases (norm_nonneg x).eq_or_lt with h0 | h0
  · rw [← h0, hang_centre] at h; exact ht h.symm
  · have := below_light (hang_slice T) (hang_centre T) h0
    rw [h] at this; linarith

/-- **The gap lies outside.** An event outside p's light cone, and not at p's own time, lies on exactly two even slices without the rule. -/
theorem two_moments_outside {x : Space} {t : ℝ} (ht : t ≠ 0) (hx : |t| < ‖x‖) : (moments x t).ncard = 2 := by
  have h0 : 0 < ‖x‖ := lt_of_le_of_lt (abs_nonneg t) hx
  obtain ⟨T, hT, huniq⟩ := hang_fills h0 hx
  have e : moments x t = {(fun _ => t), around (hang T)} := by
    rw [moments_eq]
    ext f
    simp only [mem_ofPred_eq, mem_insert_iff, mem_singleton_iff]
    refine or_congr_right ⟨?_, fun h => ⟨T, h, hT⟩⟩
    rintro ⟨T', h1, h2⟩
    rw [h1, huniq T' h2]
  rw [e]
  refine ncard_pair fun h => ?_
  have := congrFun h 0
  rw [around, norm_zero, hang_centre] at this
  exact ht this

end

end LCC24

#print axioms LCC24.slope_lt
#print axioms LCC24.hang_of_pos
#print axioms LCC24.signed_square_lt
#print axioms LCC24.hang_strictMono
#print axioms LCC24.hang_continuous
#print axioms LCC24.hang_neg
#print axioms LCC24.hang_reaches
#print axioms LCC24.hang_fills
#print axioms LCC24.moments_eq
#print axioms LCC24.one_moment_inside
#print axioms LCC24.two_moments_outside
