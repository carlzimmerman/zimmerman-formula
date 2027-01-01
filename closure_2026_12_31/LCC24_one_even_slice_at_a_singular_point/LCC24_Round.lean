import Mathlib

/-!
# LCC24, part A: round even slices in flat space-time, exact

A round slice is a graph t = f(r), r the distance from the centre. It is written as a function on the whole line with f(-r) = f(r): the
profile along a straight line through the centre. p is one event, at the centre at time 0.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology
open scoped ContDiff

namespace LCC24

noncomputable section

/-- the pull on the slice t = f(r), read off at distance r: r^2 f' / sqrt(1 - f'^2) -/
def pull (f : ℝ → ℝ) (r : ℝ) : ℝ := r ^ 2 * (deriv f r / √(1 - deriv f r ^ 2))

/-- outside the centre the slice has a slope, of size below one, and is even: d/dr [r^2 f' / sqrt(1 - f'^2)] = 0 -/
structure RoundEven (f : ℝ → ℝ) : Prop where
  diff : ∀ r, 0 < r → DifferentiableAt ℝ f r
  space : ∀ r, 0 < r → |deriv f r| < 1
  even : ∀ r, 0 < r → HasDerivAt (pull f) 0 r

/-- a whole round slice: even outside the centre, the same on both sides of it, and without a jump there -/
structure RoundSlice (f : ℝ → ℝ) : Prop extends RoundEven f where
  symm : ∀ r, f (-r) = f r
  cont : ContinuousAt f 0

/-- A0 = Int_0^oo ds / sqrt(1 + s^4) -/
def A0 : ℝ := ∫ s in Ioi (0 : ℝ), 1 / √(1 + s ^ 4)

/-- the slope C / sqrt(r^4 + C^2) -/
def slope (C r : ℝ) : ℝ := C / √(r ^ 4 + C ^ 2)

/-- the round slice with pull C that passes the centre at time a -/
def prof (a C r : ℝ) : ℝ := a + ∫ s in (0 : ℝ)..|r|, slope C s

/-! ## The slope -/

theorem pull_eq_iff {a r C : ℝ} (hr : 0 < r) (ha : |a| < 1) :
    r ^ 2 * (a / √(1 - a ^ 2)) = C ↔ a = slope C r := by
  have h1 : 0 < 1 - a ^ 2 := by
    have := abs_lt.mp ha
    nlinarith [this.1, this.2]
  have hr2 : 0 < r ^ 2 := by positivity
  constructor
  · intro hC
    have hw : 0 < √(1 - a ^ 2) := Real.sqrt_pos.mpr h1
    have hw2 : √(1 - a ^ 2) ^ 2 = 1 - a ^ 2 := Real.sq_sqrt h1.le
    have e : r ^ 4 + C ^ 2 = (r ^ 2 / √(1 - a ^ 2)) ^ 2 := by
      rw [← hC, mul_pow, div_pow, div_pow, hw2]
      field_simp
      ring
    unfold slope
    rw [e, Real.sqrt_sq (by positivity), ← hC]
    field_simp
  · intro haC
    have hq0 : 0 < r ^ 4 + C ^ 2 := by positivity
    have hq : 0 < √(r ^ 4 + C ^ 2) := Real.sqrt_pos.mpr hq0
    have hq2 : √(r ^ 4 + C ^ 2) ^ 2 = r ^ 4 + C ^ 2 := Real.sq_sqrt hq0.le
    have e : 1 - a ^ 2 = (r ^ 2 / √(r ^ 4 + C ^ 2)) ^ 2 := by
      rw [haC]; unfold slope
      rw [div_pow, div_pow, hq2]
      field_simp
      ring
    rw [e, Real.sqrt_sq (by positivity), haC]
    unfold slope
    field_simp

theorem slope_zero (r : ℝ) : slope 0 r = 0 := by simp [slope]

theorem slope_continuous (C : ℝ) : Continuous (slope C) := by
  rcases eq_or_ne C 0 with rfl | hC
  · have : slope 0 = fun _ => 0 := funext slope_zero
    rw [this]; exact continuous_const
  · refine continuous_const.div (by fun_prop) fun r => ?_
    have : 0 < r ^ 4 + C ^ 2 := by positivity
    exact (Real.sqrt_pos.mpr this).ne'

theorem slope_abs_lt (C : ℝ) {r : ℝ} (hr : 0 < r) : |slope C r| < 1 := by
  have hq0 : 0 < r ^ 4 + C ^ 2 := by positivity
  have hq : 0 < √(r ^ 4 + C ^ 2) := Real.sqrt_pos.mpr hq0
  unfold slope
  rw [abs_div, abs_of_pos hq, div_lt_one hq, ← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_lt_sqrt (sq_nonneg C) (by have : 0 < r ^ 4 := by positivity
                                            linarith)

theorem slope_pos {C : ℝ} (hC : 0 < C) (r : ℝ) : 0 < slope C r := by
  unfold slope; positivity

/-- all slopes are one slope, stretched by sqrt(abs C) -/
theorem slope_scale (C s : ℝ) : slope C s = Real.sign C * (1 / √(1 + ((√|C|)⁻¹ * s) ^ 4)) := by
  rcases eq_or_ne C 0 with rfl | hC
  · simp [slope]
  · have hp : 0 < |C| := abs_pos.mpr hC
    have h4 : (√|C|) ^ 4 = C ^ 2 := by
      have h2 : (√|C|) ^ 2 = |C| := Real.sq_sqrt hp.le
      calc (√|C|) ^ 4 = ((√|C|) ^ 2) ^ 2 := by ring
        _ = C ^ 2 := by rw [h2, sq_abs]
    have e : s ^ 4 + C ^ 2 = |C| ^ 2 * (1 + ((√|C|)⁻¹ * s) ^ 4) := by
      rw [mul_pow, inv_pow, h4, sq_abs]; field_simp; ring
    have hs : 0 < √(1 + ((√|C|)⁻¹ * s) ^ 4) := Real.sqrt_pos.mpr (by positivity)
    unfold slope
    rw [e, Real.sqrt_mul (by positivity), Real.sqrt_sq hp.le]
    rcases lt_or_gt_of_ne hC with h | h
    · rw [Real.sign_of_neg h, abs_of_neg h]; rw [abs_of_neg h] at hs; field_simp
    · rw [Real.sign_of_pos h, abs_of_pos h]; rw [abs_of_pos h] at hs; field_simp

/-! ## The number A0 -/

theorem unit_slope_integrable : IntegrableOn (fun s : ℝ => 1 / √(1 + s ^ 4)) (Ioi 0) := by
  have h := (integrable_inv_one_add_sq.const_mul (√2)).integrableOn (s := Ioi (0 : ℝ))
  have hpos : ∀ s : ℝ, 0 < √(1 + s ^ 4) := fun s => Real.sqrt_pos.mpr (by positivity)
  refine h.mono' ?_ (ae_of_all _ fun s => ?_)
  · exact (continuous_const.div (by fun_prop) fun s => (hpos s).ne').aestronglyMeasurable
  · rw [Real.norm_of_nonneg (by positivity), ← div_eq_mul_inv, div_le_div_iff₀ (hpos s) (by positivity), one_mul,
      ← Real.sqrt_mul (by norm_num)]
    apply Real.le_sqrt_of_sq_le
    nlinarith [sq_nonneg (s ^ 2 - 1)]

theorem A0_pos : 0 < A0 := by
  unfold A0
  rw [setIntegral_pos_iff_support_of_nonneg_ae (ae_of_all _ fun s => by positivity) unit_slope_integrable]
  have : Function.support (fun s : ℝ => 1 / √(1 + s ^ 4)) = univ := by
    ext s
    have : 0 < √(1 + s ^ 4) := Real.sqrt_pos.mpr (by positivity)
    simp [this.ne']
  rw [this, univ_inter]; simp

theorem slope_integrable (C : ℝ) : IntegrableOn (slope C) (Ioi 0) := by
  rcases eq_or_ne C 0 with rfl | hC
  · have : slope 0 = fun _ => 0 := funext slope_zero
    rw [this]; exact integrableOn_zero
  · have hp : 0 < (√|C|)⁻¹ := inv_pos.mpr (Real.sqrt_pos.mpr (abs_pos.mpr hC))
    have h := (integrableOn_Ioi_comp_mul_left_iff (fun s : ℝ => 1 / √(1 + s ^ 4)) 0 hp).mpr
      (by rw [mul_zero]; exact unit_slope_integrable)
    have e : slope C = fun s => Real.sign C * (1 / √(1 + ((√|C|)⁻¹ * s) ^ 4)) := funext (slope_scale C)
    rw [e]; exact h.const_mul _

theorem slope_integral (C : ℝ) : ∫ s in Ioi (0 : ℝ), slope C s = Real.sign C * √|C| * A0 := by
  rcases eq_or_ne C 0 with rfl | hC
  · simp [slope_zero]
  · have hp : 0 < (√|C|)⁻¹ := inv_pos.mpr (Real.sqrt_pos.mpr (abs_pos.mpr hC))
    have h := integral_comp_mul_left_Ioi (fun s : ℝ => 1 / √(1 + s ^ 4)) 0 hp
    rw [mul_zero, inv_inv, smul_eq_mul] at h
    simp_rw [slope_scale C]
    rw [integral_const_mul, h]; unfold A0; ring

/-! ## A1: the first integral -/

/-- **A1.** The pull is the same at every distance: one number C. -/
theorem first_integral {f : ℝ → ℝ} (h : RoundEven f) : ∃! C : ℝ, ∀ r, 0 < r → pull f r = C := by
  refine ⟨pull f 1, fun r hr => ?_, fun C hC => (hC 1 one_pos).symm⟩
  exact isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi
    (fun x hx => (h.even x hx).differentiableAt.differentiableWithinAt)
    (fun x hx => (h.even x hx).deriv) hr (mem_Ioi.mpr one_pos)

/-- **A1, the slope.** f' = C / sqrt(r^4 + C^2). -/
theorem slope_of_pull {f : ℝ → ℝ} (h : RoundEven f) {C : ℝ} (hC : ∀ r, 0 < r → pull f r = C) {r : ℝ} (hr : 0 < r) :
    deriv f r = C / √(r ^ 4 + C ^ 2) := (pull_eq_iff hr (h.space r hr)).mp (hC r hr)

/-- **A1, the slice from far away.** f(r) = T - Int_r^oo C / sqrt(s^4 + C^2) ds. -/
theorem from_far {f : ℝ → ℝ} (h : RoundEven f) {C T : ℝ} (hC : ∀ r, 0 < r → pull f r = C)
    (hT : Tendsto f atTop (𝓝 T)) {r : ℝ} (hr : 0 < r) : f r = T - ∫ s in Ioi r, C / √(s ^ 4 + C ^ 2) := by
  have := integral_Ioi_of_hasDerivAt_of_tendsto' (f := f) (f' := slope C) (a := r) (m := T)
    (fun x hx => by
      have hx0 : 0 < x := lt_of_lt_of_le hr hx
      have e : deriv f x = slope C x := slope_of_pull h hC hx0
      rw [← e]; exact (h.diff x hx0).hasDerivAt)
    ((slope_integrable C).mono_set (Ioi_subset_Ioi hr.le)) hT
  have e : ∫ s in Ioi r, C / √(s ^ 4 + C ^ 2) = ∫ s in Ioi r, slope C s := rfl
  rw [e]; linarith

/-! ## A2: the centre -/

theorem from_centre {f : ℝ → ℝ} (h : RoundEven f) {C T : ℝ} (hC : ∀ r, 0 < r → pull f r = C)
    (hT : Tendsto f atTop (𝓝 T)) {r : ℝ} (hr : 0 < r) :
    f r = T - Real.sign C * √|C| * A0 + ∫ s in (0 : ℝ)..r, slope C s := by
  have h1 := intervalIntegral.integral_interval_add_Ioi (slope_integrable C)
    ((slope_integrable C).mono_set (Ioi_subset_Ioi hr.le))
  rw [slope_integral] at h1
  have h2 := from_far h hC hT hr
  have e : ∫ s in Ioi r, C / √(s ^ 4 + C ^ 2) = ∫ s in Ioi r, slope C s := rfl
  rw [e] at h2; linarith

/-- **A2.** At the centre the slice comes to the time T - sign(C) sqrt(abs C) A0. -/
theorem centre_limit {f : ℝ → ℝ} (h : RoundEven f) {C T : ℝ} (hC : ∀ r, 0 < r → pull f r = C)
    (hT : Tendsto f atTop (𝓝 T)) : Tendsto f (𝓝[>] 0) (𝓝 (T - Real.sign C * √|C| * A0)) := by
  have h1 : Tendsto (fun r => T - Real.sign C * √|C| * A0 + ∫ s in (0 : ℝ)..r, slope C s) (𝓝[>] 0)
      (𝓝 (T - Real.sign C * √|C| * A0 + ∫ s in (0 : ℝ)..0, slope C s)) := by
    apply Tendsto.mono_left _ nhdsWithin_le_nhds
    exact (continuous_const.add (intervalIntegral.continuous_primitive
      (fun a b => (slope_continuous C).intervalIntegrable a b) 0)).tendsto 0
  rw [intervalIntegral.integral_same, add_zero] at h1
  exact h1.congr' (by filter_upwards [self_mem_nhdsWithin] with r hr using (from_centre h hC hT hr).symm)

/-! ## The slices written out -/

theorem prof_of_pos (a C : ℝ) {r : ℝ} (hr : 0 < r) : prof a C r = a + ∫ s in (0 : ℝ)..r, slope C s := by
  rw [prof, abs_of_pos hr]

theorem prof_centre (a C : ℝ) : prof a C 0 = a := by simp [prof]

theorem prof_hasDerivAt (a C : ℝ) {r : ℝ} (hr : 0 < r) : HasDerivAt (prof a C) (slope C r) r := by
  have h := ((slope_continuous C).integral_hasStrictDerivAt 0 r).hasDerivAt.const_add a
  refine h.congr_of_eventuallyEq ?_
  filter_upwards [lt_mem_nhds hr] with x hx using prof_of_pos a C hx

theorem prof_pull (a C : ℝ) {r : ℝ} (hr : 0 < r) : pull (prof a C) r = C := by
  rw [pull, (prof_hasDerivAt a C hr).deriv]
  exact (pull_eq_iff hr (slope_abs_lt C hr)).mpr rfl

theorem prof_slice (a C : ℝ) : RoundSlice (prof a C) where
  diff r hr := (prof_hasDerivAt a C hr).differentiableAt
  space r hr := by rw [(prof_hasDerivAt a C hr).deriv]; exact slope_abs_lt C hr
  even r hr := (hasDerivAt_const r C).congr_of_eventuallyEq
    (by filter_upwards [lt_mem_nhds hr] with x hx using prof_pull a C hx)
  symm r := by simp [prof]
  cont := (continuous_const.add ((intervalIntegral.continuous_primitive
    (fun a b => (slope_continuous C).intervalIntegrable a b) 0).comp continuous_abs)).continuousAt

theorem prof_far (a C : ℝ) : Tendsto (prof a C) atTop (𝓝 (a + Real.sign C * √|C| * A0)) := by
  have h := (intervalIntegral_tendsto_integral_Ioi 0 (slope_integrable C) tendsto_id).const_add a
  rw [slope_integral] at h
  refine h.congr' ?_
  filter_upwards [Ioi_mem_atTop 0] with r hr using (prof_of_pos a C hr).symm

/-- **A1 and A2 together.** The round even slices with far time T are these and no others: one for every pull C. -/
theorem round_slices {f : ℝ → ℝ} {T : ℝ} :
    RoundSlice f ∧ Tendsto f atTop (𝓝 T) ↔ ∃ C, f = prof (T - Real.sign C * √|C| * A0) C := by
  constructor
  · rintro ⟨h, hT⟩
    obtain ⟨C, hC, -⟩ := first_integral h.toRoundEven
    refine ⟨C, ?_⟩
    have hpos : ∀ r, 0 < r → f r = prof (T - Real.sign C * √|C| * A0) C r := fun r hr => by
      rw [prof_of_pos _ _ hr]; exact from_centre h.toRoundEven hC hT hr
    funext r
    rcases lt_trichotomy r 0 with hr | rfl | hr
    · rw [← h.symm, ← (prof_slice _ _).symm]; exact hpos (-r) (by linarith)
    · rw [prof_centre]
      exact tendsto_nhds_unique (h.cont.tendsto.mono_left nhdsWithin_le_nhds) (centre_limit h.toRoundEven hC hT)
    · exact hpos r hr
  · rintro ⟨C, rfl⟩
    refine ⟨prof_slice _ _, ?_⟩
    have := prof_far (T - Real.sign C * √|C| * A0) C
    rwa [sub_add_cancel] at this

/-! ## With and without the rule -/

/-- The equation tested with phi: Int_0^oo [r^2 f' / sqrt(1 - f'^2)] phi' dr = 0. -/
def Tested (f φ : ℝ → ℝ) : Prop := ∫ r in Ioi (0 : ℝ), pull f r * deriv φ r = 0

/-- **The rule:** the point counts as part of the slice. The equation holds tested with every smooth phi of bounded reach, also
where phi is not zero at the centre. -/
def WithRule (f : ℝ → ℝ) : Prop := ∀ φ : ℝ → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → Tested f φ

/-- **No rule:** the same everywhere but at the event p (centre, time 0). If the slice passes p, nothing is asked of a phi that is
not zero there. -/
def WithoutRule (f : ℝ → ℝ) : Prop :=
  ∀ φ : ℝ → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → (f 0 = 0 → φ 0 = 0) → Tested f φ

/-- The tested equation reads off the pull at the centre: it gives -C phi(0). -/
theorem tested_value {f : ℝ → ℝ} {C : ℝ} (hC : ∀ r, 0 < r → pull f r = C) {φ : ℝ → ℝ} (h1 : ContDiff ℝ ∞ φ)
    (h2 : HasCompactSupport φ) : ∫ r in Ioi (0 : ℝ), pull f r * deriv φ r = -C * φ 0 := by
  have e : ∫ r in Ioi (0 : ℝ), pull f r * deriv φ r = ∫ r in Ioi (0 : ℝ), C * deriv φ r :=
    setIntegral_congr_fun measurableSet_Ioi fun r hr => by rw [hC r hr]
  rw [e, integral_const_mul, h2.integral_Ioi_deriv_eq (h1.of_le (by exact_mod_cast le_top)) 0]; ring

/-- there is a smooth phi of bounded reach with phi(0) = 1 -/
theorem bump_one : ∃ φ : ℝ → ℝ, ContDiff ℝ ∞ φ ∧ HasCompactSupport φ ∧ φ 0 = 1 := by
  let b : ContDiffBump (0 : ℝ) := ⟨1, 2, one_pos, one_lt_two⟩
  exact ⟨b, b.contDiff, b.hasCompactSupport, b.one_of_mem_closedBall (Metric.mem_closedBall_self b.rIn_pos.le)⟩

theorem withRule_iff {f : ℝ → ℝ} {C : ℝ} (hC : ∀ r, 0 < r → pull f r = C) : WithRule f ↔ C = 0 := by
  constructor
  · intro h
    obtain ⟨φ, h1, h2, h3⟩ := bump_one
    have := h φ h1 h2
    rw [Tested, tested_value hC h1 h2, h3] at this; linarith
  · rintro rfl φ h1 h2
    rw [Tested, tested_value hC h1 h2]; ring

theorem withoutRule_iff {f : ℝ → ℝ} {C : ℝ} (hC : ∀ r, 0 < r → pull f r = C) : WithoutRule f ↔ C = 0 ∨ f 0 = 0 := by
  constructor
  · intro h
    by_cases h0 : f 0 = 0
    · exact Or.inr h0
    · obtain ⟨φ, h1, h2, h3⟩ := bump_one
      have := h φ h1 h2 (fun h => absurd h h0)
      rw [Tested, tested_value hC h1 h2, h3] at this
      exact Or.inl (by linarith)
  · rintro (rfl | h0) φ h1 h2 h3
    · rw [Tested, tested_value hC h1 h2]; ring
    · rw [Tested, tested_value hC h1 h2, h3 h0]; ring

/-! ## A3: with the rule there is one slice -/

theorem prof_zero_pull (a : ℝ) : prof a 0 = fun _ => a := by
  funext r; simp [prof, slope_zero]

theorem flat_pull (T r : ℝ) : pull (fun _ => T) r = 0 := by simp [pull]

/-- **A3, first half.** No pull means the flat slice t = T, and only that. -/
theorem no_pull_iff_flat {f : ℝ → ℝ} {C T : ℝ} (h : RoundSlice f) (hT : Tendsto f atTop (𝓝 T))
    (hC : ∀ r, 0 < r → pull f r = C) : C = 0 ↔ ∀ r, f r = T := by
  constructor
  · rintro rfl
    obtain ⟨C', rfl⟩ := round_slices.mp ⟨h, hT⟩
    have : C' = 0 := (prof_pull _ C' one_pos).symm.trans (hC 1 one_pos)
    subst this
    intro r; rw [prof_zero_pull]; simp
  · intro hf
    rw [← hC 1 one_pos, show f = fun _ => T from funext hf, flat_pull]

theorem flat_slice (T : ℝ) : RoundSlice (fun _ => T) := by
  rw [← prof_zero_pull T]; exact prof_slice T 0

/-- **A3.** With the rule there is, for every far time T, exactly one round even slice. -/
theorem one_with_rule (T : ℝ) : ∃! f : ℝ → ℝ, RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ WithRule f := by
  refine ⟨fun _ => T, ⟨flat_slice T, tendsto_const_nhds, (withRule_iff fun r _ => flat_pull T r).mpr rfl⟩, ?_⟩
  rintro f ⟨h, hT, hr⟩
  obtain ⟨C, hC, -⟩ := first_integral h.toRoundEven
  exact funext ((no_pull_iff_flat h hT hC).mp ((withRule_iff hC).mp hr))

/-! ## A4: the slice that hangs on p -/

/-- sign(C) sqrt(abs C) is the number whose signed square is C -/
theorem signed_square (C : ℝ) : Real.sign C * √|C| * |(Real.sign C * √|C|)| = C := by
  rcases lt_trichotomy C 0 with h | rfl | h
  · rw [Real.sign_of_neg h, neg_one_mul, abs_neg, abs_of_nonneg (Real.sqrt_nonneg _), neg_mul,
      Real.mul_self_sqrt (abs_nonneg C), abs_of_neg h, neg_neg]
  · simp
  · rw [Real.sign_of_pos h, one_mul, abs_of_nonneg (Real.sqrt_nonneg _), Real.mul_self_sqrt (abs_nonneg C), abs_of_pos h]

theorem signed_root (u : ℝ) : Real.sign (u * |u|) * √|(u * |u|)| = u := by
  have h1 : √|(u * |u|)| = |u| := by rw [abs_mul, abs_abs, Real.sqrt_mul_self (abs_nonneg u)]
  rw [h1]
  rcases lt_trichotomy u 0 with h | rfl | h
  · rw [abs_of_neg h, Real.sign_of_neg (by nlinarith)]; ring
  · simp
  · rw [abs_of_pos h, Real.sign_of_pos (by positivity)]; ring

/-- the slice that hangs on p and has the far time T. Its pull is (T/A0)^2 with the sign of T. -/
def hang (T : ℝ) : ℝ → ℝ := prof 0 (T / A0 * |T / A0|)

theorem hang_centre (T : ℝ) : hang T 0 = 0 := prof_centre _ _

theorem hang_slice (T : ℝ) : RoundSlice (hang T) := prof_slice _ _

theorem hang_pull (T : ℝ) {r : ℝ} (hr : 0 < r) : pull (hang T) r = T / A0 * |T / A0| := prof_pull _ _ hr

theorem hang_far (T : ℝ) : Tendsto (hang T) atTop (𝓝 T) := by
  have h := prof_far 0 (T / A0 * |T / A0|)
  rwa [signed_root, zero_add, div_mul_cancel₀ _ A0_pos.ne'] at h

/-- a slice through p stays outside p's light cone -/
theorem below_light {f : ℝ → ℝ} (h : RoundSlice f) (h0 : f 0 = 0) {r : ℝ} (hr : 0 < r) : |f r| < r := by
  have hc : ContinuousOn f (Icc 0 r) := fun x hx => by
    rcases hx.1.eq_or_lt with rfl | hx0
    · exact h.cont.continuousWithinAt
    · exact (h.diff x hx0).continuousAt.continuousWithinAt
  obtain ⟨c, hc1, hc2⟩ := exists_deriv_eq_slope f hr hc
    (fun x hx => (h.diff x hx.1).differentiableWithinAt)
  rw [h0, sub_zero, sub_zero] at hc2
  have h1 := h.space c hc1.1
  rw [hc2, abs_div, abs_of_pos hr, div_lt_one hr] at h1
  exact h1

/-- **A4, for every far time.** Exactly one round even slice ends on p. (For T = 0 it is the flat one.) -/
theorem one_hangs' (T : ℝ) : ∃! f : ℝ → ℝ, RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ f 0 = 0 := by
  refine ⟨hang T, ⟨hang_slice T, hang_far T, hang_centre T⟩, ?_⟩
  rintro f ⟨h, hf, h0⟩
  obtain ⟨C, rfl⟩ := round_slices.mp ⟨h, hf⟩
  rw [prof_centre] at h0
  have e : Real.sign C * √|C| = T / A0 := by rw [eq_div_iff A0_pos.ne']; linarith
  rw [h0, hang, ← e, signed_square]

/-- **A4.** For T > 0 exactly one round even slice ends on p. -/
theorem one_hangs {T : ℝ} (_ : 0 < T) : ∃! f : ℝ → ℝ, RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ f 0 = 0 := one_hangs' T

/-- **A4, its pull and its place.** The pull is (T/A0)^2 > 0, and the slice stays below the light that leaves p. -/
theorem hanging {T : ℝ} (hT : 0 < T) {f : ℝ → ℝ} (h : RoundSlice f) (hf : Tendsto f atTop (𝓝 T)) (h0 : f 0 = 0) :
    (∀ r, 0 < r → pull f r = (T / A0) ^ 2) ∧ 0 < (T / A0) ^ 2 ∧ ∀ r, 0 < r → 0 < f r ∧ f r < r := by
  have e : f = hang T := (one_hangs hT).unique ⟨h, hf, h0⟩ ⟨hang_slice T, hang_far T, hang_centre T⟩
  have hp : 0 < T / A0 := div_pos hT A0_pos
  refine ⟨fun r hr => by rw [e, hang_pull T hr, abs_of_pos hp, sq], by positivity, fun r hr => ⟨?_, ?_⟩⟩
  · rw [e, hang, prof_of_pos _ _ hr, zero_add]
    exact intervalIntegral.intervalIntegral_pos_of_pos_on ((slope_continuous _).intervalIntegrable _ _)
      (fun x _ => slope_pos (by positivity) x) hr
  · exact (abs_lt.mp (below_light h h0 hr)).2

/-! ## A5: the gap -/

theorem without_rule_eq (T : ℝ) :
    {f : ℝ → ℝ | RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ WithoutRule f} = {(fun _ => T), hang T} := by
  ext f
  simp only [mem_ofPred_eq, mem_insert_iff, mem_singleton_iff]
  constructor
  · rintro ⟨h, hf, hr⟩
    obtain ⟨C, hC, -⟩ := first_integral h.toRoundEven
    rcases (withoutRule_iff hC).mp hr with h0 | h0
    · exact Or.inl (funext ((no_pull_iff_flat h hf hC).mp h0))
    · exact Or.inr ((one_hangs' T).unique ⟨h, hf, h0⟩ ⟨hang_slice T, hang_far T, hang_centre T⟩)
  · rintro (rfl | rfl)
    · exact ⟨flat_slice T, tendsto_const_nhds, (withoutRule_iff fun r _ => flat_pull T r).mpr (Or.inl rfl)⟩
    · exact ⟨hang_slice T, hang_far T, (withoutRule_iff fun r hr => hang_pull T hr).mpr (Or.inr (hang_centre T))⟩

theorem flat_ne_hang {T : ℝ} (hT : T ≠ 0) : (fun _ => T) ≠ hang T := fun h => by
  have := congrFun h 0
  rw [hang_centre] at this
  exact hT this

/-- **A5.** Without the rule there are, for every far time T > 0 (and T < 0), exactly two round even slices: the flat one and the one that
hangs on p. That is the gap. -/
theorem two_without_rule {T : ℝ} (hT : T ≠ 0) :
    {f : ℝ → ℝ | RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ WithoutRule f}.ncard = 2 := by
  rw [without_rule_eq T]; exact ncard_pair (flat_ne_hang hT)

/-- A5 in the words of the brief: either no pull, or it ends on p. -/
theorem two_without_rule' {T : ℝ} (hT : 0 < T) :
    {f : ℝ → ℝ | RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ ((∀ r, 0 < r → pull f r = 0) ∨ f 0 = 0)}.ncard = 2 := by
  rw [← two_without_rule hT.ne']
  congr 1
  ext f
  simp only [mem_ofPred_eq]
  refine and_congr_right fun h => and_congr_right fun _ => ?_
  obtain ⟨C, hC, -⟩ := first_integral h.toRoundEven
  rw [withoutRule_iff hC]
  refine or_congr_left ⟨fun h0 => (hC 1 one_pos).symm.trans (h0 1 one_pos), fun h0 r hr => (hC r hr).trans h0⟩

/-- at the far time 0 of p itself the two are one -/
theorem one_at_p : {f : ℝ → ℝ | RoundSlice f ∧ Tendsto f atTop (𝓝 0) ∧ WithoutRule f}.ncard = 1 := by
  have e : hang 0 = fun _ => 0 := by
    rw [hang, zero_div, zero_mul]; exact prof_zero_pull 0
  rw [without_rule_eq 0, e, pair_eq_singleton]; exact ncard_singleton _

/-- **A centre that is singular at all times.** If a slice may hang at the centre at any time, not at the one event p only, then there are
infinitely many round even slices at each far time: one for every pull. -/
theorem infinitely_many_on_a_line (T : ℝ) : {f : ℝ → ℝ | RoundSlice f ∧ Tendsto f atTop (𝓝 T)}.Infinite := by
  refine infinite_of_injective_forall_mem (f := fun C : ℝ => prof (T - Real.sign C * √|C| * A0) C) (fun C D h => ?_)
    (fun C => round_slices.mpr ⟨C, rfl⟩)
  have h1 := prof_pull (T - Real.sign C * √|C| * A0) C one_pos
  have h2 := prof_pull (T - Real.sign D * √|D| * A0) D one_pos
  have h3 : prof (T - Real.sign C * √|C| * A0) C = prof (T - Real.sign D * √|D| * A0) D := h
  rw [h3] at h1
  exact h1.symm.trans h2

end

end LCC24

#print axioms LCC24.pull_eq_iff
#print axioms LCC24.slope_zero
#print axioms LCC24.slope_continuous
#print axioms LCC24.slope_abs_lt
#print axioms LCC24.slope_pos
#print axioms LCC24.slope_scale
#print axioms LCC24.unit_slope_integrable
#print axioms LCC24.A0_pos
#print axioms LCC24.slope_integrable
#print axioms LCC24.slope_integral
#print axioms LCC24.first_integral
#print axioms LCC24.slope_of_pull
#print axioms LCC24.from_far
#print axioms LCC24.from_centre
#print axioms LCC24.centre_limit
#print axioms LCC24.prof_of_pos
#print axioms LCC24.prof_centre
#print axioms LCC24.prof_hasDerivAt
#print axioms LCC24.prof_pull
#print axioms LCC24.prof_slice
#print axioms LCC24.prof_far
#print axioms LCC24.round_slices
#print axioms LCC24.tested_value
#print axioms LCC24.bump_one
#print axioms LCC24.withRule_iff
#print axioms LCC24.withoutRule_iff
#print axioms LCC24.prof_zero_pull
#print axioms LCC24.flat_pull
#print axioms LCC24.no_pull_iff_flat
#print axioms LCC24.flat_slice
#print axioms LCC24.one_with_rule
#print axioms LCC24.signed_square
#print axioms LCC24.signed_root
#print axioms LCC24.hang_centre
#print axioms LCC24.hang_slice
#print axioms LCC24.hang_pull
#print axioms LCC24.hang_far
#print axioms LCC24.below_light
#print axioms LCC24.one_hangs'
#print axioms LCC24.one_hangs
#print axioms LCC24.hanging
#print axioms LCC24.without_rule_eq
#print axioms LCC24.flat_ne_hang
#print axioms LCC24.two_without_rule
#print axioms LCC24.two_without_rule'
#print axioms LCC24.one_at_p
#print axioms LCC24.infinitely_many_on_a_line
