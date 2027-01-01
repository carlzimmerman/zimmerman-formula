import LCC24_AnyRate

/-!
# LCC24, beyond the brief: one even slice at each moment in ANY space-time that has an even clock, with matter, of any shape

Take a space-time with an even clock: time t, rate N(t, x), lengths h(t, x) on the slice t, where x marks the lines at right angles to the
slices, so that ds^2 = -N^2 dt^2 + h. H is the inverse of h. The slice t is even (trace K = 0) exactly when the volume density sqrt(det h)
does not change along those lines. That the lines are marked by the same x at all t, but for a set of places of no volume, says that no line
begins or ends at a singular point: the clock itself obeys the rule.

A second slice t = f(x) has the volume Int sqrt(det h) sqrt(1 - N^2 H(grad f, grad f)) dx, taken at t = f(x). It is even if this volume does not
change to first order; with the rule, also for changes that do not vanish at the singular points.

Proved: for every far time T there is exactly one even slice, the moment T of the clock. No field equation and no property of the matter is
used. What is used: lengths and rate change by a bounded factor per unit of t. That such a clock exists is assumed, not proved.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [CompleteSpace E]
  [MeasurableSpace E] [BorelSpace E]

/-- The comparison with a source that is bounded by the flow. Where w > eps the flow F goes up w, and the source h is not below
-C times that. Then w stays below eps, if it does so far away. -/
theorem stays_below_src [Nontrivial E] {F : E → E} {h w : E → ℝ} {K : ℝ≥0} {ε C : ℝ} (hC : 0 ≤ C) (hF : LocallyIntegrable F volume)
    (hh : LocallyIntegrable h volume)
    (H : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∫ x, (fderiv ℝ φ x (F x) + h x * φ x) = 0)
    (lw : LipschitzWith K w) (far : ∀ᶠ x in cocompact E, w x < ε)
    (up : ∀ᵐ x, ε < w x → fderiv ℝ w x ≠ 0 → 0 < fderiv ℝ w x (F x))
    (src : ∀ᵐ x, ε < w x → -(C * fderiv ℝ w x (F x)) ≤ h x) (x : E) : w x ≤ ε := by
  by_contra hcon
  push Not at hcon
  -- the highest place
  obtain ⟨x₀, hx₀⟩ := (cut_lipschitz lw ε).continuous.exists_forall_ge_of_hasCompactSupport (cut_compact' far)
  have h0 : ε < w x₀ := by
    have h1 : w x - ε ≤ cut ε w x := le_max_left _ _
    have h2 := hx₀ x
    by_contra h3
    have h4 : cut ε w x₀ = 0 := max_eq_right (by linarith [not_lt.mp h3])
    linarith
  have hmax : ∀ y, w y ≤ w x₀ := fun y => by
    have h1 : w y - ε ≤ cut ε w y := le_max_left _ _
    have h2 := hx₀ y
    have h3 : cut ε w x₀ = w x₀ - ε := max_eq_left (by linarith)
    linarith
  have hC1 : 0 < C + 1 := by linarith
  have hd : 0 < 1 / (C + 1) := by positivity
  -- a level close below it
  set k := max ε (w x₀ - 1 / (C + 1)) with hk
  have hk1 : ε ≤ k := le_max_left _ _
  have hk2 : k < w x₀ := max_lt h0 (by linarith)
  have hk3 : ∀ y, w y - k ≤ 1 / (C + 1) := fun y => by
    have := le_max_right ε (w x₀ - 1 / (C + 1))
    linarith [hmax y]
  have lc := cut_lipschitz lw k
  have cc : HasCompactSupport (cut k w) := cut_compact' (far.mono fun y hy => lt_of_lt_of_le hy hk1)
  have h1 := test_lipschitz hF hh H lc cc
  have h2 := test_integrable hF hh lc cc
  have hup : ∀ᵐ y, k < w y → 0 ≤ fderiv ℝ w y (F y) := by
    filter_upwards [up] with y h3 h4
    by_cases h5 : fderiv ℝ w y = 0
    · rw [h5]; simp
    · exact (h3 (lt_of_le_of_lt hk1 h4) h5).le
  have hpos : ∀ᵐ y, 1 / (C + 1) * fderiv ℝ (cut k w) y (F y) ≤ fderiv ℝ (cut k w) y (F y) + h y * cut k w y ∧
      0 ≤ fderiv ℝ (cut k w) y (F y) := by
    filter_upwards [hup, src] with y h3 h4
    rw [cut_fderiv lw.continuous]
    split_ifs with hy
    · have h5 := h3 hy
      have h6 := h4 (lt_of_le_of_lt hk1 hy)
      have h7 : cut k w y = w y - k := max_eq_left (by linarith)
      have h8 : 0 < w y - k := by linarith
      have h9 := hk3 y
      refine ⟨?_, h5⟩
      rw [h7]
      have h10 := mul_le_mul_of_nonneg_right h6 h8.le
      have h11 := mul_le_mul_of_nonneg_left h9 (mul_nonneg hC h5)
      have h12 : 1 / (C + 1) * fderiv ℝ w y (F y) = fderiv ℝ w y (F y) - C * fderiv ℝ w y (F y) * (1 / (C + 1)) := by
        field_simp; ring
      rw [h12]; linarith
    · rw [show cut k w y = 0 from max_eq_right (by linarith [not_lt.mp hy])]; simp
  have h3 := (integral_eq_zero_iff_of_nonneg_ae (hpos.mono fun y hy => (mul_nonneg hd.le hy.2).trans hy.1) h2).mp h1
  have h4 : cut k w = 0 := by
    refine zero_of_no_slope lc cc ?_
    filter_upwards [up, hpos, h3] with y h5 h6 h7
    have h8 : fderiv ℝ (cut k w) y (F y) = 0 := by
      have h9 : fderiv ℝ (cut k w) y (F y) + h y * cut k w y = 0 := h7
      have h10 : 1 / (C + 1) * fderiv ℝ (cut k w) y (F y) ≤ 0 := by linarith [h6.1]
      have h11 := h6.2
      by_contra h12
      have h13 : 0 < fderiv ℝ (cut k w) y (F y) := lt_of_le_of_ne h11 (Ne.symm h12)
      have := mul_pos hd h13
      linarith
    rw [cut_fderiv lw.continuous] at h8 ⊢
    split_ifs with hy
    · rw [ite_eq_left hy] at h8
      by_contra h9
      exact (h5 (lt_of_le_of_lt hk1 hy) h9).ne' h8
    · rfl
  have h5 := congrFun h4 x₀
  have h6 : w x₀ - k ≤ 0 := by rw [← show cut k w x₀ = 0 from h5]; exact le_max_left _ _
  linarith

/-! ## Space-time with an even clock -/

/-- the square of the slope v, compared to light, at the time t and the place x: N^2 H(v, v) -/
def steep (N : ℝ → E → ℝ) (H : ℝ → E → E →L[ℝ] E) (t : ℝ) (x v : E) : ℝ := N t x ^ 2 * ⟪H t x v, v⟫_ℝ

/-- the volume density of the slice t of the clock: sqrt(det h) = 1 / sqrt(det H) -/
def dens (H : ℝ → E → E →L[ℝ] E) (t : ℝ) (x : E) : ℝ := 1 / √(LinearMap.det (H t x).toLinearMap)

/-- the volume, per unit of x, of a slice that passes the place x at the time t with the slope v -/
def volAt (N : ℝ → E → ℝ) (H : ℝ → E → E →L[ℝ] E) (t : ℝ) (x v : E) : ℝ := dens H t x * √(1 - steep N H t x v)

/-- Each moment of the clock (N, H) is an even slice: at almost every place the rate is positive, H is a positive map, and the volume
density does not change with t (that is trace K = 0). -/
structure EvenMoments (N : ℝ → E → ℝ) (H : ℝ → E → E →L[ℝ] E) : Prop where
  rate : ∀ᵐ x, ∀ t, 0 < N t x
  pos : ∀ᵐ x, ∀ t v, v ≠ 0 → 0 < ⟪H t x v, v⟫_ℝ
  full : ∀ᵐ x, ∀ t, 0 < LinearMap.det (H t x).toLinearMap
  even : ∀ᵐ x, ∀ s t, dens H s x = dens H t x

/-- (N, H) is an even clock for this file: each moment is an even slice, and within any bounded stretch of time N^2 H changes by a bounded
factor per unit of t. (Near a point that forms in a collapse there may be no such bound. The file Largest does without it.) -/
structure EvenClock (N : ℝ → E → ℝ) (H : ℝ → E → E →L[ℝ] E) : Prop extends EvenMoments N H where
  mild : ∀ a b : ℝ, ∃ C : ℝ, ∀ᵐ x, ∀ t ∈ Icc a b, ∀ v, DifferentiableAt ℝ (fun t => steep N H t x v) t ∧
    |deriv (fun t => steep N H t x v) t| ≤ C * steep N H t x v

/-- The slice t = f(x) is even, with the rule: it stays below the speed of light, and its volume does not change to first order when f is
changed by any smooth phi of bounded reach, also where phi is not zero at a singular point. -/
structure EvenIn (N : ℝ → E → ℝ) (H : ℝ → E → E →L[ℝ] E) (f : E → ℝ) : Prop where
  lip : ∃ K, LipschitzWith K f
  space : ∀ᵐ x, steep N H (f x) x (∇ f x) < 1
  flow : LocallyIntegrable (fun x => ∇ (volAt N H (f x) x) (∇ f x)) volume
  src : LocallyIntegrable (fun x => deriv (fun t => volAt N H t x (∇ f x)) (f x)) volume
  tested : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
    ∫ x, (⟪∇ (volAt N H (f x) x) (∇ f x), ∇ φ x⟫_ℝ + deriv (fun t => volAt N H t x (∇ f x)) (f x) * φ x) = 0

section

variable {N : ℝ → E → ℝ} {H : ℝ → E → E →L[ℝ] E}

/-- how the volume changes when the slope v is stretched -/
theorem volAt_along {t : ℝ} {x v : E} (hs : steep N H t x v < 1) :
    fderiv ℝ (volAt N H t x) v v = -(dens H t x * steep N H t x v / √(1 - steep N H t x v)) := by
  have h1 : HasFDerivAt (fun v => steep N H t x v) (N t x ^ 2 • ((fderivInnerCLM ℝ (H t x v, v)).comp
      ((H t x).prod (ContinuousLinearMap.id ℝ E)))) v :=
    (((H t x).hasFDerivAt.inner ℝ (hasFDerivAt_id v))).const_mul _
  have h0 : 0 < 1 - steep N H t x v := by linarith
  have h2 := ((h1.const_sub 1).sqrt h0.ne').const_mul (dens H t x)
  have h3 : fderiv ℝ (volAt N H t x) v = _ := h2.fderiv
  rw [h3]
  have hw := Real.sqrt_pos.mpr h0
  simp only [smul_apply, neg_apply, smul_eq_mul, ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.prod_apply, ContinuousLinearMap.id_apply, fderivInnerCLM_apply]
  unfold steep
  field_simp
  ring

/-- how it changes with the time, if the density does not -/
theorem volAt_time {t : ℝ} {x v : E} (hs : steep N H t x v < 1) (he : ∀ s t, dens H s x = dens H t x)
    (hd : DifferentiableAt ℝ (fun t => steep N H t x v) t) :
    deriv (fun t => volAt N H t x v) t
      = -(dens H t x * deriv (fun t => steep N H t x v) t / (2 * √(1 - steep N H t x v))) := by
  have h0 : 0 < 1 - steep N H t x v := by linarith
  have e : (fun s => volAt N H s x v) = fun s => dens H t x * √(1 - steep N H s x v) := funext fun s => by rw [volAt, he s t]
  rw [e, (((hd.hasDerivAt.const_sub 1).sqrt h0.ne').const_mul (dens H t x)).deriv]
  ring

theorem steep_nonneg {t : ℝ} {x : E} (h : ∀ v, v ≠ 0 → 0 < ⟪H t x v, v⟫_ℝ) (v : E) : 0 ≤ steep N H t x v := by
  rcases eq_or_ne v 0 with rfl | hv
  · simp [steep]
  · exact mul_nonneg (sq_nonneg _) (h v hv).le

/-- every moment of the clock is an even slice and obeys the rule -/
theorem moment_even (h : EvenMoments N H) (T : ℝ) : EvenIn N H (fun _ : E => T) := by
  have h0 : ∀ x : E, ∇ (fun _ : E => T) x = 0 := fun x => by rw [← norm_eq_zero, norm_grad, fderiv_const_apply, norm_zero]
  have h1 : (fun x : E => ∇ (volAt N H T x) (∇ (fun _ : E => T) x)) =ᵐ[volume] fun _ => 0 := by
    filter_upwards [h.pos] with x hx
    rw [h0, ← norm_eq_zero, norm_grad]
    have h2 : IsLocalMax (volAt N H T x) 0 := Eventually.of_forall fun v => by
      have h3 := steep_nonneg (N := N) (hx T) v
      have h4 : steep N H T x 0 = 0 := by simp [steep]
      rw [volAt, volAt, h4]
      refine mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (by linarith)) ?_
      rw [dens]; positivity
    rw [h2.fderiv_eq_zero, norm_zero]
  have h2 : (fun x : E => deriv (fun t => volAt N H t x (∇ (fun _ : E => T) x)) T) =ᵐ[volume] fun _ => 0 := by
    filter_upwards [h.even] with x hx
    have h3 : (fun t => volAt N H t x (∇ (fun _ : E => T) x)) = fun _ => dens H T x := funext fun t => by
      rw [h0, volAt, steep, map_zero, inner_zero_left, mul_zero, sub_zero, Real.sqrt_one, mul_one, hx t T]
    rw [h3, deriv_const]
  refine ⟨⟨0, LipschitzWith.const T⟩, ae_of_all _ fun x => ?_, (locallyIntegrable_const 0).congr h1.symm,
    (locallyIntegrable_const 0).congr h2.symm, fun φ _ _ => ?_⟩
  · rw [h0]; simp [steep]
  · refine integral_eq_zero_of_ae ?_
    filter_upwards [h1, h2] with x h3 h4
    rw [h3, h4]; simp

/-- a continuous function with a value far away is bounded -/
theorem bounded_of_far {f : E → ℝ} (hf : Continuous f) {T : ℝ} (far : Tendsto f (cocompact E) (𝓝 T)) :
    ∃ a b : ℝ, ∀ x, f x ∈ Icc a b := by
  obtain ⟨k, hk, hk1⟩ := mem_cocompact.mp (far.eventually (Icc_mem_nhds (by linarith : T - 1 < T) (by linarith : T < T + 1)))
  obtain ⟨M, hM⟩ := hk.exists_bound_of_continuousOn hf.continuousOn
  refine ⟨min (-M) (T - 1), max M (T + 1), fun x => ?_⟩
  by_cases hx : x ∈ k
  · have := abs_le.mp (hM x hx)
    exact ⟨(min_le_left _ _).trans this.1, this.2.trans (le_max_left _ _)⟩
  · have h1 : f x ∈ Icc (T - 1) (T + 1) := hk1 hx
    exact ⟨(min_le_right _ _).trans h1.1, h1.2.trans (le_max_right _ _)⟩

/-- **One even slice at each moment.** In a space-time with an even clock, of any shape, with any matter and with singular points at any places
of no volume, an even slice that obeys the rule and has the time T far away is the moment T of the clock. -/
theorem even_slice_is_moment [Nontrivial E] (h : EvenClock N H) {f : E → ℝ} {T : ℝ} (e : EvenIn N H f)
    (far : Tendsto f (cocompact E) (𝓝 T)) : f = fun _ => T := by
  obtain ⟨K, lf⟩ := e.lip
  obtain ⟨a, b, hab⟩ := bounded_of_far lf.continuous far
  obtain ⟨C, hC⟩ := h.mild a b
  set G : E → E := fun x => ∇ (volAt N H (f x) x) (∇ f x) with hG
  set B : E → ℝ := fun x => deriv (fun t => volAt N H t x (∇ f x)) (f x) with hB
  have H0 : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∫ x, (fderiv ℝ φ x (G x) + B x * φ x) = 0 := fun φ h3 h4 => by
    simpa only [inner_grad] using e.tested φ h3 h4
  have H1 : ∀ φ : E → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∫ x, (fderiv ℝ φ x (-G x) + -B x * φ x) = 0 := fun φ h3 h4 => by
    have h5 := H0 φ h3 h4
    rw [← neg_eq_zero, ← integral_neg] at h5
    refine (integral_congr_ae (ae_of_all _ fun x => ?_)).trans h5
    simp only [map_neg]; ring
  -- the flow goes down f, and the source is bounded by it
  have key : ∀ᵐ x, (fderiv ℝ f x ≠ 0 → fderiv ℝ f x (G x) < 0) ∧ |B x| ≤ max C 0 * -fderiv ℝ f x (G x) := by
    filter_upwards [h.rate, h.pos, h.full, h.even, hC, e.space] with x h1 h2 h3 h4 h5 h6
    have h7 : fderiv ℝ f x (G x) = -(dens H (f x) x * steep N H (f x) x (∇ f x) / √(1 - steep N H (f x) x (∇ f x))) := by
      rw [← volAt_along h6, ← inner_grad, ← inner_grad, real_inner_comm]
    have h8 := steep_nonneg (N := N) (h2 (f x)) (∇ f x)
    have h9 : 0 < √(1 - steep N H (f x) x (∇ f x)) := Real.sqrt_pos.mpr (by linarith)
    have h10 : 0 < dens H (f x) x := by rw [dens]; exact one_div_pos.mpr (Real.sqrt_pos.mpr (h3 _))
    refine ⟨fun h11 => ?_, ?_⟩
    · have h12 : ∇ f x ≠ 0 := fun h => h11 (by rw [← norm_eq_zero, ← norm_grad, h, norm_zero])
      have h13 : 0 < steep N H (f x) x (∇ f x) := mul_pos (pow_pos (h1 _) 2) (h2 _ _ h12)
      rw [h7, neg_lt_zero]; positivity
    · obtain ⟨h11, h12⟩ := h5 (f x) (hab x) (∇ f x)
      have h13 : |deriv (fun t => steep N H t x (∇ f x)) (f x)| ≤ max C 0 * steep N H (f x) x (∇ f x) :=
        h12.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) h8)
      have h14 : 0 ≤ max C 0 * steep N H (f x) x (∇ f x) := mul_nonneg (le_max_right _ _) h8
      rw [hB]
      simp only
      rw [volAt_time h6 h4 h11, h7, neg_neg, abs_neg, abs_div, abs_mul, abs_of_pos h10, abs_of_pos (mul_pos two_pos h9),
        div_le_iff₀ (mul_pos two_pos h9)]
      have h15 : max C 0 * (dens H (f x) x * steep N H (f x) x (∇ f x) / √(1 - steep N H (f x) x (∇ f x)))
          * (2 * √(1 - steep N H (f x) x (∇ f x))) = 2 * (dens H (f x) x * (max C 0 * steep N H (f x) x (∇ f x))) := by
        field_simp
      rw [h15]
      have h16 := mul_le_mul_of_nonneg_left h13 h10.le
      have h17 := mul_nonneg h10.le h14
      linarith
  have far0 : Tendsto (fun x => f x - T) (cocompact E) (𝓝 0) := by simpa using far.sub_const T
  have far1 : Tendsto (fun x => T - f x) (cocompact E) (𝓝 0) := by simpa using far0.neg
  have l0 : LipschitzWith K fun x => f x - T := LipschitzWith.of_dist_le_mul fun x y => by rw [dist_sub_right]; exact lf.dist_le_mul x y
  have l1 : LipschitzWith K fun x => T - f x := LipschitzWith.of_dist_le_mul fun x y => by rw [dist_sub_left]; exact lf.dist_le_mul x y
  funext x
  refine le_antisymm (le_of_forall_pos_le_add fun ε hε => ?_) (le_of_forall_pos_le_add fun ε hε => ?_)
  · have h3 := stays_below_src (ε := ε) (le_max_right C 0) e.flow.neg e.src.neg H1 l0 (far0.eventually (gt_mem_nhds hε)) ?_ ?_ x
    · linarith
    · filter_upwards [key] with y h4 _ h5
      rw [fderiv_sub_const] at h5 ⊢
      have h6 := h4.1 h5
      simp only [Pi.neg_apply, map_neg]
      exact neg_pos.mpr h6
    · filter_upwards [key] with y h4 _
      rw [fderiv_sub_const]
      simp only [Pi.neg_apply, map_neg]
      have h5 := (abs_le.mp h4.2).2
      change -(max C 0 * -fderiv ℝ f y (G y)) ≤ -B y
      linarith
  · have h3 := stays_below_src (ε := ε) (le_max_right C 0) e.flow e.src H0 l1 (far1.eventually (gt_mem_nhds hε)) ?_ ?_ x
    · linarith
    · filter_upwards [key] with y h4 _ h5
      rw [fderiv_const_sub] at h5 ⊢
      have h6 := h4.1 (fun h => h5 (by rw [h, neg_zero]))
      rw [neg_apply]
      exact neg_pos.mpr h6
    · filter_upwards [key] with y h4 _
      rw [fderiv_const_sub, neg_apply]
      have h5 := (abs_le.mp h4.2).1
      change -(max C 0 * -fderiv ℝ f y (G y)) ≤ B y
      linarith

/-- the same, counted: for every far time there is exactly one -/
theorem one_even_slice [Nontrivial E] (h : EvenClock N H) (T : ℝ) :
    ∃! f : E → ℝ, EvenIn N H f ∧ Tendsto f (cocompact E) (𝓝 T) :=
  ⟨fun _ => T, ⟨moment_even h.toEvenMoments T, tendsto_const_nhds⟩, fun _ hf => even_slice_is_moment h hf.1 hf.2⟩

/-- **Static space-times of any shape**, round or not: the clock at rest is even, so with the rule it is the only one. -/
theorem static_clock {α : E → ℝ} {H₀ : E → E →L[ℝ] E} (h1 : ∀ᵐ x, 0 < α x) (h2 : ∀ᵐ x, ∀ v, v ≠ 0 → 0 < ⟪H₀ x v, v⟫_ℝ)
    (h3 : ∀ᵐ x, 0 < LinearMap.det (H₀ x).toLinearMap) : EvenClock (fun _ => α) (fun _ => H₀) where
  rate := h1.mono fun _ h _ => h
  pos := h2.mono fun _ h _ => h
  full := h3.mono fun _ h _ => h
  even := ae_of_all _ fun _ _ _ => rfl
  mild _ _ := ⟨0, ae_of_all _ fun x t _ v => by
    have : (fun t : ℝ => steep (fun _ => α) (fun _ => H₀) t x v) = fun _ => α x ^ 2 * ⟪H₀ x v, v⟫_ℝ := rfl
    rw [this]; exact ⟨differentiableAt_const _, by simp⟩⟩

end

/-- **An even clock that changes with time,** so the hypotheses can be met by more than static space-times: flat slices, and the rate
N = 2 + sin(t) / (1 + abs(x)^2). -/
theorem changing_clock : EvenClock (fun (t : ℝ) (x : E) => 2 + Real.sin t / (1 + ‖x‖ ^ 2)) (fun _ _ => ContinuousLinearMap.id ℝ E) := by
  have hb : ∀ (t : ℝ) (x : E), |Real.sin t / (1 + ‖x‖ ^ 2)| ≤ 1 := fun t x => by
    have h1 : (0 : ℝ) < 1 + ‖x‖ ^ 2 := by positivity
    rw [abs_div, abs_of_pos h1, div_le_one h1]
    nlinarith [Real.abs_sin_le_one t, sq_nonneg ‖x‖]
  have hb' : ∀ (t : ℝ) (x : E), |Real.cos t / (1 + ‖x‖ ^ 2)| ≤ 1 := fun t x => by
    have h1 : (0 : ℝ) < 1 + ‖x‖ ^ 2 := by positivity
    rw [abs_div, abs_of_pos h1, div_le_one h1]
    nlinarith [Real.abs_cos_le_one t, sq_nonneg ‖x‖]
  have hN : ∀ (t : ℝ) (x : E), 1 ≤ 2 + Real.sin t / (1 + ‖x‖ ^ 2) := fun t x => by linarith [(abs_le.mp (hb t x)).1]
  have hs : ∀ (t : ℝ) (x v : E), steep (fun (t : ℝ) (x : E) => 2 + Real.sin t / (1 + ‖x‖ ^ 2)) (fun _ _ => ContinuousLinearMap.id ℝ E) t x v
      = (2 + Real.sin t / (1 + ‖x‖ ^ 2)) ^ 2 * ‖v‖ ^ 2 := fun t x v => by
    rw [steep, ContinuousLinearMap.id_apply, real_inner_self_eq_norm_sq]
  refine ⟨⟨ae_of_all _ fun x t => by linarith [hN t x], ae_of_all _ fun x t v hv => ?_, ae_of_all _ fun x t => ?_,
    ae_of_all _ fun _ _ _ => rfl⟩, fun a b => ⟨2, ae_of_all _ fun x t _ v => ?_⟩⟩
  · rw [ContinuousLinearMap.id_apply]; exact real_inner_self_pos.mpr hv
  · change 0 < LinearMap.det (LinearMap.id : E →ₗ[ℝ] E)
    rw [LinearMap.det_id]; exact one_pos
  · simp only [hs]
    have h1 := ((((Real.hasDerivAt_sin t).div_const (1 + ‖x‖ ^ 2)).const_add 2).fun_pow 2).mul_const (‖v‖ ^ 2)
    refine ⟨h1.differentiableAt, ?_⟩
    rw [h1.deriv]
    have h2 := hN t x
    have h3 := hb' t x
    have h4 : 0 ≤ ‖v‖ ^ 2 := by positivity
    simp only [Nat.cast_ofNat, show 2 - 1 = 1 from rfl, pow_one]
    rw [abs_mul, abs_mul, abs_mul, abs_of_pos two_pos, abs_of_nonneg (by linarith : (0 : ℝ) ≤ 2 + Real.sin t / (1 + ‖x‖ ^ 2)),
      abs_of_nonneg h4, ← mul_assoc]
    refine mul_le_mul_of_nonneg_right ?_ h4
    nlinarith

end

end LCC24

#print axioms LCC24.stays_below_src
#print axioms LCC24.volAt_along
#print axioms LCC24.volAt_time
#print axioms LCC24.steep_nonneg
#print axioms LCC24.moment_even
#print axioms LCC24.bounded_of_far
#print axioms LCC24.even_slice_is_moment
#print axioms LCC24.one_even_slice
#print axioms LCC24.static_clock
#print axioms LCC24.changing_clock
