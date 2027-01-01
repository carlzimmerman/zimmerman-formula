import LCC24_Round
import LCC24_Volume

/-!
# LCC24, beyond the brief: the round slices of part A placed in three-dimensional space

A round slice t = f(r) of part A is the slice t = f(abs x) of part B. Here the equation of part B, tested with any smooth phi of bounded
reach, is worked out for it: it gives -4 pi C phi(0), C the pull. So the pull is exactly what the rule forbids, and without the rule part
B3 is false. How false is counted for slices of any shape: with the one singular event p there are then exactly two at every far time
but p's own, the flat one and the round one that hangs on p.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24

set_option linter.unusedSectionVars false

noncomputable section

/-- three-dimensional space -/
abbrev Space : Type := EuclideanSpace ℝ (Fin 3)

/-- the round slice t = f(abs x) -/
def around (f : ℝ → ℝ) (x : Space) : ℝ := f ‖x‖

/-- p: the event at the centre at time 0 -/
def p : Space × ℝ := (0, 0)

theorem norm_hasGrad {x : Space} (hx : x ≠ 0) : HasFDerivAt (fun y : Space => ‖y‖) (innerSL ℝ (‖x‖⁻¹ • x)) x := by
  have h0 : ‖x‖ ≠ 0 := norm_ne_zero_iff.mpr hx
  have h1 := (hasStrictFDerivAt_norm_sq x).hasFDerivAt.sqrt (pow_ne_zero 2 h0)
  have e : (fun y : Space => √(‖y‖ ^ 2)) = fun y => ‖y‖ := funext fun y => Real.sqrt_sq (norm_nonneg y)
  rw [e, Real.sqrt_sq (norm_nonneg x)] at h1
  refine h1.congr_fderiv ?_
  rw [map_smul, two_nsmul, ← two_smul ℝ (innerSL ℝ x), smul_smul]
  congr 1
  field_simp

theorem around_hasFDerivAt {f : ℝ → ℝ} {x : Space} (hx : x ≠ 0) (hf : DifferentiableAt ℝ f ‖x‖) :
    HasFDerivAt (around f) (deriv f ‖x‖ • innerSL ℝ (‖x‖⁻¹ • x)) x :=
  hf.hasDerivAt.comp_hasFDerivAt x (norm_hasGrad hx)

theorem around_grad {f : ℝ → ℝ} {x : Space} (hx : x ≠ 0) (hf : DifferentiableAt ℝ f ‖x‖) :
    ∇ (around f) x = deriv f ‖x‖ • (‖x‖⁻¹ • x) := by
  refine ext_inner_right ℝ fun v => ?_
  rw [inner_gradient_left, (around_hasFDerivAt hx hf).fderiv, real_inner_smul_left]
  rfl

theorem unit_norm {x : Space} (hx : x ≠ 0) : ‖‖x‖⁻¹ • x‖ = 1 := by
  rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ (norm_ne_zero_iff.mpr hx)]

/-- the flow of a round even slice with pull C is C x / abs(x)^3: that of a point with the charge C -/
theorem around_flux {f : ℝ → ℝ} (h : RoundEven f) {C : ℝ} (hC : ∀ r, 0 < r → pull f r = C) {x : Space} (hx : x ≠ 0) :
    flux (∇ (around f) x) = (C / ‖x‖ ^ 3) • x := by
  have hr : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have h1 : ‖deriv f ‖x‖ • (‖x‖⁻¹ • x)‖ ^ 2 = deriv f ‖x‖ ^ 2 := by
    rw [norm_smul, unit_norm hx, mul_one, Real.norm_eq_abs, sq_abs]
  rw [around_grad hx (h.diff _ hr), flux, h1, ← hC ‖x‖ hr, pull, smul_smul, smul_smul]
  congr 1
  field_simp

theorem flux_measurable : Measurable (flux : Space → Space) := by
  unfold flux
  exact ((measurable_const.sub (measurable_norm.pow_const 2)).sqrt.inv).smul measurable_id

theorem grad_measurable (f : Space → ℝ) : Measurable (fun x => ∇ f x) :=
  (InnerProductSpace.toDual ℝ Space).symm.continuous.measurable.comp (measurable_fderiv ℝ f)

theorem ae_ne_zero : ∀ᵐ x : Space, x ≠ 0 := by
  have := measure_eq_zero_iff_ae_notMem.mp (measure_singleton (μ := (volume : Measure Space)) 0)
  simpa using this

/-- that flow has a finite amount in every bounded piece -/
theorem around_finite {f : ℝ → ℝ} (h : RoundEven f) {C : ℝ} (hC : ∀ r, 0 < r → pull f r = C) :
    LocallyIntegrable (fun x => flux (∇ (around f) x)) volume := by
  rw [locallyIntegrable_iff]
  intro k hk
  obtain ⟨r, hr⟩ := hk.isBounded.subset_ball (0 : Space)
  have h1 : IntegrableOn (fun x : Space => |C| / ‖x‖ ^ 2) (ball 0 r) := by
    rw [integrableOn_fun_norm_addHaar volume (f := fun y : ℝ => |C| / y ^ 2)]
    have e : ∀ y ∈ Ioo (0 : ℝ) r, y ^ (Module.finrank ℝ Space - 1) • (|C| / y ^ 2) = |C| := fun y hy => by
      have hy0 : y ≠ 0 := hy.1.ne'
      have hd : Module.finrank ℝ Space = 3 := by simp
      rw [hd, smul_eq_mul]
      change y ^ 2 * (|C| / y ^ 2) = |C|
      field_simp
    rw [integrableOn_congr_fun e measurableSet_Ioo]
    exact integrableOn_const (by simp)
  refine IntegrableOn.mono_set ?_ hr
  refine Integrable.mono' h1 (flux_measurable.comp (grad_measurable _)).aestronglyMeasurable (ae_restrict_of_ae ?_)
  filter_upwards [ae_ne_zero] with x hx
  have hx0 : 0 < ‖x‖ := norm_pos_iff.mpr hx
  rw [around_flux h hC hx, norm_smul, Real.norm_eq_abs, abs_div, abs_of_pos (pow_pos hx0 3)]
  apply le_of_eq; field_simp

/-- **Polar coordinates** for an integral over space. -/
theorem polar {G : Space → ℝ} (hG : Integrable G) :
    ∫ x, G x = ∫ σ, (∫ r in Ioi (0 : ℝ), r ^ 2 * G (r • σ.1)) ∂(volume : Measure Space).toSphere := by
  have hd : Module.finrank ℝ Space - 1 = 2 := by simp
  have hmp := (volume : Measure Space).measurePreserving_homeomorphUnitSphereProd
  rw [hd] at hmp
  have hcomp : (fun q : sphere (0 : Space) 1 × Ioi (0 : ℝ) => G (q.2.1 • q.1.1)) ∘ homeomorphUnitSphereProd Space
      = fun x : ({0}ᶜ : Set Space) => G x.1 := by
    funext x
    have hx : ‖x.1‖ ≠ 0 := norm_ne_zero_iff.mpr x.2
    simp only [Function.comp_apply, homeomorphUnitSphereProd_apply_fst_coe, homeomorphUnitSphereProd_apply_snd_coe]
    rw [smul_smul, mul_inv_cancel₀ hx, one_smul]
  have h1 : ∫ x, G x = ∫ x : ({0}ᶜ : Set Space), G x.1 ∂((volume : Measure Space).comap (↑)) := by
    rw [integral_subtype_comap (measurableSet_singleton _).compl G, restrict_compl_singleton]
  have hint : Integrable (fun q : sphere (0 : Space) 1 × Ioi (0 : ℝ) => G (q.2.1 • q.1.1))
      ((volume : Measure Space).toSphere.prod (Measure.volumeIoiPow 2)) := by
    rw [← hmp.integrable_comp_emb (Homeomorph.measurableEmbedding _), hcomp]
    have h2 : IntegrableOn G ({0}ᶜ : Set Space) := hG.integrableOn
    rwa [integrableOn_iff_comap_subtypeVal (measurableSet_singleton _).compl] at h2
  rw [h1, ← hcomp]
  refine (hmp.integral_comp (Homeomorph.measurableEmbedding _)
    (fun q : sphere (0 : Space) 1 × Ioi (0 : ℝ) => G (q.2.1 • q.1.1))).trans ?_
  rw [integral_prod _ hint]
  refine integral_congr_ae (ae_of_all _ fun σ => ?_)
  change ∫ r : Ioi (0 : ℝ), G (r.1 • σ.1) ∂(Measure.volumeIoiPow 2) = _
  simp only [Measure.volumeIoiPow, ENNReal.ofReal]
  rw [integral_withDensity_eq_integral_smul (measurable_subtype_coe.pow_const _).real_toNNReal,
    integral_subtype_comap measurableSet_Ioi fun a : ℝ => Real.toNNReal (a ^ 2) • G (a • σ.1)]
  refine setIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
  change Real.toNNReal (r ^ 2) • G (r • σ.1) = r ^ 2 * G (r • σ.1)
  rw [NNReal.smul_def, Real.coe_toNNReal _ (sq_nonneg r), smul_eq_mul]

/-- the whole sphere of directions counts 4 pi -/
theorem sphere_area : (volume : Measure Space).toSphere.real univ = 4 * Real.pi := by
  have hd : Module.finrank ℝ Space = 3 := by simp
  rw [Measure.toSphere_real_apply_univ, hd, Measure.real, EuclideanSpace.volume_ball_fin_three, ENNReal.toReal_mul,
    ENNReal.ofReal_one, one_pow, ENNReal.toReal_one, one_mul, ENNReal.toReal_ofReal (by positivity)]
  push_cast; ring

/-- **The equation in space, tested with phi, gives -4 pi C phi(0).** -/
theorem tested_in_space {f : ℝ → ℝ} (h : RoundEven f) {C : ℝ} (hC : ∀ r, 0 < r → pull f r = C) {φ : Space → ℝ}
    (h1 : ContDiff ℝ ∞ φ) (h2 : HasCompactSupport φ) :
    ∫ x, ⟪flux (∇ (around f) x), ∇ φ x⟫_ℝ = -(4 * Real.pi) * C * φ 0 := by
  obtain ⟨K, hK⟩ := h1.lipschitzWith_of_hasCompactSupport h2 (by simp)
  have hint : Integrable fun x => ⟪flux (∇ (around f) x), ∇ φ x⟫_ℝ := by
    have h3 := test_integrable (around_finite h hC) (locallyIntegrable_const (0 : ℝ)) hK h2
    simpa only [inner_grad, zero_mul, add_zero] using h3
  rw [polar hint]
  have hin : ∀ σ : sphere (0 : Space) 1,
      ∫ r in Ioi (0 : ℝ), r ^ 2 * ⟪flux (∇ (around f) (r • σ.1)), ∇ φ (r • σ.1)⟫_ℝ = -(C * φ 0) := fun σ => by
    have hσ : ‖σ.1‖ = 1 := mem_sphere_zero_iff_norm.mp σ.2
    have hσ0 : σ.1 ≠ 0 := norm_ne_zero_iff.mp (by rw [hσ]; exact one_ne_zero)
    have hline : ∀ r : ℝ, HasDerivAt (fun r : ℝ => φ (r • σ.1)) (fderiv ℝ φ (r • σ.1) σ.1) r := fun r => by
      have h4 : HasDerivAt (fun r : ℝ => r • σ.1) σ.1 r := by simpa using (hasDerivAt_id r).smul_const σ.1
      exact ((h1.differentiable (by simp)) _).hasFDerivAt.comp_hasDerivAt r h4
    have hc1 : ContDiff ℝ 1 fun r : ℝ => φ (r • σ.1) :=
      (h1.of_le (by exact_mod_cast le_top)).comp (contDiff_id.smul contDiff_const)
    have hc2 : HasCompactSupport fun r : ℝ => φ (r • σ.1) := by
      obtain ⟨R, hR⟩ := h2.isBounded.subset_closedBall (0 : Space)
      refine HasCompactSupport.intro (isCompact_Icc (a := -R) (b := R)) fun r hr => ?_
      refine image_eq_zero_of_notMem_tsupport fun hmem => hr ?_
      have h5 := hR hmem
      rw [mem_closedBall_zero_iff, norm_smul, hσ, mul_one, Real.norm_eq_abs, abs_le] at h5
      exact ⟨h5.1, h5.2⟩
    have e : ∀ r ∈ Ioi (0 : ℝ), r ^ 2 * ⟪flux (∇ (around f) (r • σ.1)), ∇ φ (r • σ.1)⟫_ℝ
        = C * deriv (fun r : ℝ => φ (r • σ.1)) r := fun r hr => by
      have hr0 : 0 < r := hr
      have hn : ‖r • σ.1‖ = r := by rw [norm_smul, hσ, mul_one, Real.norm_of_nonneg hr0.le]
      rw [around_flux h hC (smul_ne_zero hr0.ne' hσ0), hn, inner_grad, (hline r).deriv, smul_smul, map_smul, smul_eq_mul]
      field_simp
    rw [setIntegral_congr_fun measurableSet_Ioi e, integral_const_mul, hc2.integral_Ioi_deriv_eq hc1 0, zero_smul]
    ring
  simp only [hin]
  rw [integral_const, sphere_area, smul_eq_mul]
  ring

/-! ## What the rule does in space -/

theorem RoundSlice.continuous {f : ℝ → ℝ} (h : RoundSlice f) : Continuous f := by
  rw [continuous_iff_continuousAt]
  intro r
  rcases lt_trichotomy r 0 with hr | rfl | hr
  · have h1 : ContinuousAt (fun r => f (-r)) r :=
      ContinuousAt.comp (f := fun r : ℝ => -r) (g := f) (h.diff (-r) (by linarith)).continuousAt continuous_neg.continuousAt
    exact h1.congr (Eventually.of_forall h.symm)
  · exact h.cont
  · exact (h.diff r hr).continuousAt

/-- a slice passes through p if it is at the centre at time 0, and nowhere else -/
theorem passes_p (f : Space → ℝ) (x : Space) : (x, f x) ∈ ({p} : Set (Space × ℝ)) ↔ x = 0 ∧ f 0 = 0 := by
  rw [mem_singleton_iff, p, Prod.mk.injEq]
  constructor
  · rintro ⟨rfl, h⟩; exact ⟨rfl, h⟩
  · rintro ⟨rfl, h⟩; exact ⟨rfl, h⟩

/-- a round slice of part A whose centre is p is a slice of part B with p as its one singular event -/
theorem around_slice {f : ℝ → ℝ} (h : RoundSlice f) (h0 : f 0 = 0) : Slice {p} (around f) := by
  have hx : ∀ x : Space, (x, around f x) ∉ ({p} : Set (Space × ℝ)) → x ≠ 0 := fun x hx h1 =>
    hx ((passes_p _ x).mpr ⟨h1, by rw [around, norm_zero, h0]⟩)
  refine ⟨h.continuous.comp continuous_norm, (countable_singleton (0 : Space)).mono fun x hx => ((passes_p _ x).mp hx).1,
    fun x hS => ?_, fun x hS => ?_⟩
  · exact (around_hasFDerivAt (hx x hS) (h.diff _ (norm_pos_iff.mpr (hx x hS)))).differentiableAt
  · rw [around_grad (hx x hS) (h.diff _ (norm_pos_iff.mpr (hx x hS))), norm_smul, unit_norm (hx x hS), mul_one,
      Real.norm_eq_abs]
    exact h.space _ (norm_pos_iff.mpr (hx x hS))

theorem around_far {f : ℝ → ℝ} {T : ℝ} (h : Tendsto f atTop (𝓝 T)) : Tendsto (around f) (cocompact Space) (𝓝 T) :=
  h.comp (tendsto_norm_cocompact_atTop (E := Space))

/-- **In space, too, the rule says: no pull.** -/
theorem rule_iff_no_pull {f : ℝ → ℝ} (h : RoundEven f) {C : ℝ} (hC : ∀ r, 0 < r → pull f r = C) :
    EvenWithRule (around f) ↔ C = 0 := by
  constructor
  · intro e
    let b : ContDiffBump (0 : Space) := ⟨1, 2, one_pos, one_lt_two⟩
    have h1 := e.tested b b.contDiff b.hasCompactSupport
    rw [tested_in_space h hC b.contDiff b.hasCompactSupport,
      b.one_of_mem_closedBall (mem_closedBall_self b.rIn_pos.le), mul_one] at h1
    have h2 : -(4 * Real.pi) ≠ 0 := by have := Real.pi_pos; linarith
    exact (mul_eq_zero.mp h1).resolve_left h2
  · rintro rfl
    exact ⟨around_finite h hC, fun φ h1 h2 => by rw [tested_in_space h hC h1 h2]; ring⟩

/-- a slice that hangs on p obeys every test that does not see p -/
theorem hanging_without_rule {f : ℝ → ℝ} (h : RoundSlice f) (h0 : f 0 = 0) : EvenWithoutRule {p} (around f) := by
  obtain ⟨C, hC, -⟩ := first_integral h.toRoundEven
  refine ⟨around_finite h.toRoundEven hC, fun φ h1 h2 h3 => ?_⟩
  rw [tested_in_space h.toRoundEven hC h1 h2, h3 0 ((passes_p _ 0).mpr ⟨rfl, by rw [around, norm_zero, h0]⟩), mul_zero]

/-- **All of them.** Singular event: p alone. Slices of any shape. Without the rule the even slices with the far time T are the flat one
and the round one that hangs on p, and no others. -/
theorem without_rule_in_space (T : ℝ) :
    {f : Space → ℝ | Slice {p} f ∧ EvenWithoutRule {p} f ∧ Tendsto f (cocompact Space) (𝓝 T)}
      = {(fun _ => T), around (hang T)} := by
  ext f
  simp only [mem_ofPred_eq, mem_insert_iff, mem_singleton_iff]
  constructor
  · rintro ⟨h1, h2, h3⟩
    by_cases h0 : f 0 = 0
    · right
      refine one_slice_through h1 (around_slice (hang_slice T) (hang_centre T)) h2
        (hanging_without_rule (hang_slice T) (hang_centre T)) (fun q hq => ?_) (by simpa using h3.sub (around_far (hang_far T)))
      rw [mem_singleton_iff.mp hq, p]
      simp only [h0, around, norm_zero, hang_centre]
    · left
      exact with_rule_flat h1 (h2.with fun x hx => h0 ((passes_p f x).mp hx).2) h3
  · rintro (rfl | rfl)
    · exact ⟨flat_is_slice ((countable_singleton (0 : Space)).mono fun x hx => ((passes_p (fun _ => T) x).mp hx).1),
        (flat_is_even T).without _, tendsto_const_nhds⟩
    · exact ⟨around_slice (hang_slice T) (hang_centre T), hanging_without_rule (hang_slice T) (hang_centre T),
        around_far (hang_far T)⟩

theorem flat_ne_hang_in_space {T : ℝ} (hT : T ≠ 0) : (fun _ : Space => T) ≠ around (hang T) := fun h => by
  have := congrFun h 0
  rw [around, norm_zero, hang_centre] at this
  exact hT this

/-- **A5 for slices of any shape.** Without the rule there are exactly two at every far time but that of p. -/
theorem two_in_space {T : ℝ} (hT : T ≠ 0) :
    {f : Space → ℝ | Slice {p} f ∧ EvenWithoutRule {p} f ∧ Tendsto f (cocompact Space) (𝓝 T)}.ncard = 2 := by
  rw [without_rule_in_space T]; exact ncard_pair (flat_ne_hang_in_space hT)

/-- **B3 is false without the rule,** in one line: two slices, both even without it, with the same far time, and not equal. Only the flat
one obeys the rule. -/
theorem gap_in_space {T : ℝ} (hT : 0 < T) : ∃ f g : Space → ℝ,
    (Slice {p} f ∧ EvenWithoutRule {p} f ∧ Tendsto f (cocompact Space) (𝓝 T)) ∧
    (Slice {p} g ∧ EvenWithoutRule {p} g ∧ Tendsto g (cocompact Space) (𝓝 T)) ∧ f ≠ g ∧ EvenWithRule f ∧ ¬ EvenWithRule g := by
  have h := without_rule_in_space T
  have h1 : (fun _ : Space => T) ∈ ({(fun _ => T), around (hang T)} : Set (Space → ℝ)) := by simp
  have h2 : around (hang T) ∈ ({(fun _ => T), around (hang T)} : Set (Space → ℝ)) := by simp
  rw [← h] at h1 h2
  refine ⟨_, _, h1, h2, flat_ne_hang_in_space hT.ne', flat_is_even T, fun e => ?_⟩
  have h3 := (rule_iff_no_pull (hang_slice T).toRoundEven fun r hr => hang_pull T hr).mp e
  have h4 : 0 < T / A0 := div_pos hT A0_pos
  rw [abs_of_pos h4] at h3
  exact absurd h3 (by positivity)

/-! ## The slice that hangs on p has less volume -/

theorem hang_excess (T : ℝ) {x : Space} (hx : x ≠ 0) :
    excess (fun _ : Space => T) (around (hang T)) x = ‖x‖ ^ 2 / √(‖x‖ ^ 4 + (T / A0 * |T / A0|) ^ 2) - 1 := by
  have hr : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have h1 : ∇ (fun _ : Space => T) x = 0 := by rw [← norm_eq_zero, norm_grad, fderiv_const_apply, norm_zero]
  have hd := (hang_slice T).diff _ hr
  have h2 : deriv (hang T) ‖x‖ = (T / A0 * |T / A0|) / √(‖x‖ ^ 4 + (T / A0 * |T / A0|) ^ 2) :=
    slope_of_pull (hang_slice T).toRoundEven (fun r hr => hang_pull T hr) hr
  have hq : 0 < ‖x‖ ^ 4 + (T / A0 * |T / A0|) ^ 2 := by positivity
  rw [excess, h1, around_grad hx hd, norm_smul, unit_norm hx, mul_one, Real.norm_eq_abs, sq_abs, h2, div_pow, Real.sq_sqrt hq.le]
  have h3 : 1 - (T / A0 * |T / A0|) ^ 2 / (‖x‖ ^ 4 + (T / A0 * |T / A0|) ^ 2)
      = (‖x‖ ^ 2) ^ 2 / (‖x‖ ^ 4 + (T / A0 * |T / A0|) ^ 2) := by
    field_simp; ring
  rw [h3, Real.sqrt_div (sq_nonneg _), Real.sqrt_sq (sq_nonneg _)]
  simp

/-- the difference in volume between the slice that hangs on p and the flat one is a finite number -/
theorem hang_excess_integrable (T : ℝ) : Integrable (excess (fun _ : Space => T) (around (hang T))) := by
  have hd : Module.finrank ℝ Space - 1 = 2 := by simp
  have h1 : Integrable fun x : Space => ‖x‖ ^ 2 / √(‖x‖ ^ 4 + (T / A0 * |T / A0|) ^ 2) - 1 := by
    rw [integrable_fun_norm_addHaar volume (f := fun y : ℝ => y ^ 2 / √(y ^ 4 + (T / A0 * |T / A0|) ^ 2) - 1), hd]
    set C := T / A0 * |T / A0|
    have h2 := (integrable_inv_one_add_sq.const_mul (1 + 2 * C ^ 2)).integrableOn (s := Ioi (0 : ℝ))
    refine h2.mono' ?_ ?_
    · have : Measurable fun y : ℝ => y ^ 2 • (y ^ 2 / √(y ^ 4 + C ^ 2) - 1) := by fun_prop
      exact this.aestronglyMeasurable
    · refine (ae_restrict_iff' measurableSet_Ioi).mpr (ae_of_all _ fun y hy => ?_)
      have hy0 : 0 < y := hy
      have hq0 : 0 < y ^ 4 + C ^ 2 := by positivity
      have hq := Real.sqrt_pos.mpr hq0
      have hq2 := Real.sq_sqrt hq0.le
      have hge : y ^ 2 ≤ √(y ^ 4 + C ^ 2) := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg C])
      have h3 : y ^ 2 / √(y ^ 4 + C ^ 2) - 1 ≤ 0 := by rw [sub_nonpos, div_le_one hq]; exact hge
      have h4 : (1 - y ^ 2 / √(y ^ 4 + C ^ 2)) * (√(y ^ 4 + C ^ 2)) ^ 2 ≤ C ^ 2 := by
        have e : (1 - y ^ 2 / √(y ^ 4 + C ^ 2)) * (√(y ^ 4 + C ^ 2)) ^ 2
            = (√(y ^ 4 + C ^ 2)) ^ 2 - y ^ 2 * √(y ^ 4 + C ^ 2) := by field_simp
        rw [e, hq2]; nlinarith [mul_le_mul_of_nonneg_left hge (sq_nonneg y)]
      have h5 : (1 - y ^ 2 / √(y ^ 4 + C ^ 2)) * y ^ 4 ≤ C ^ 2 := by
        refine le_trans (mul_le_mul_of_nonneg_left ?_ (by linarith)) h4
        rw [hq2]; nlinarith [sq_nonneg C]
      have h6 : 1 - y ^ 2 / √(y ^ 4 + C ^ 2) ≤ 1 := by have : 0 ≤ y ^ 2 / √(y ^ 4 + C ^ 2) := by positivity
                                                       linarith
      rw [norm_smul, Real.norm_of_nonneg (sq_nonneg y), Real.norm_of_nonpos h3, ← div_eq_mul_inv, le_div_iff₀ (by positivity)]
      have h7 : 0 ≤ 1 - y ^ 2 / √(y ^ 4 + C ^ 2) := by linarith
      nlinarith [mul_nonneg h7 (sq_nonneg (y ^ 2 - 1)), mul_nonneg h7 (sq_nonneg y)]
  refine h1.congr ?_
  filter_upwards [ae_ne_zero] with x hx using (hang_excess T hx).symm

/-- **B4 at work.** The slice that hangs on p falls short in volume of the flat one with the same far time, by a finite amount above zero. -/
theorem hanging_has_less_volume {T : ℝ} (hT : T ≠ 0) :
    Integrable (excess (fun _ : Space => T) (around (hang T))) ∧ ∫ x, excess (fun _ : Space => T) (around (hang T)) x < 0 := by
  have hI := hang_excess_integrable T
  have hflat : Slice ({p} : Set (Space × ℝ)) (fun _ : Space => T) :=
    flat_is_slice ((countable_singleton (0 : Space)).mono fun x hx => ((passes_p (fun _ => T) x).mp hx).1)
  have h := largest_volume hflat (flat_is_even T) (around_slice (hang_slice T) (hang_centre T)).lipschitz
    (by simpa using (around_far (hang_far T)).sub_const T) hI
  exact ⟨hI, lt_of_le_of_ne h.1 fun h0 => flat_ne_hang_in_space hT (h.2.mp h0).symm⟩

end

end LCC24

#print axioms LCC24.norm_hasGrad
#print axioms LCC24.around_hasFDerivAt
#print axioms LCC24.around_grad
#print axioms LCC24.unit_norm
#print axioms LCC24.around_flux
#print axioms LCC24.flux_measurable
#print axioms LCC24.grad_measurable
#print axioms LCC24.ae_ne_zero
#print axioms LCC24.around_finite
#print axioms LCC24.polar
#print axioms LCC24.sphere_area
#print axioms LCC24.tested_in_space
#print axioms LCC24.RoundSlice.continuous
#print axioms LCC24.passes_p
#print axioms LCC24.around_slice
#print axioms LCC24.around_far
#print axioms LCC24.rule_iff_no_pull
#print axioms LCC24.hanging_without_rule
#print axioms LCC24.without_rule_in_space
#print axioms LCC24.flat_ne_hang_in_space
#print axioms LCC24.two_in_space
#print axioms LCC24.gap_in_space
#print axioms LCC24.hang_excess
#print axioms LCC24.hang_excess_integrable
#print axioms LCC24.hanging_has_less_volume
