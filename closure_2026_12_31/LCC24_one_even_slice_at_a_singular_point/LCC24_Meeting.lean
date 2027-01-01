import LCC24_Static

/-!
# LCC24, beyond the brief: the meeting comes after a finite time of the far clock

Outside a round body of mass M (G = c = 1) space-time at rest is ds^2 = -(1 - 2M/r) dt^2 + dr^2/(1 - 2M/r) + r^2 (round part). Outside the
largest radius b of the body every even slice with the time T far away is t = T - Int_r^oo C s / ((s - 2M) sqrt(s^3 (s - 2M) + C^2)) ds, with
one number C(T), its lag. This holds whatever goes on inside.

1. The rate N of the clock falls off as N = 1 - (M + C'(T))/r.
2. So if N = 1 - a/r with a <= 4M (a NAMED HYPOTHESIS here; it is what the positive mass theorem should give, and it is not proved), the lag
   grows by at most 3M for each unit of T.
3. A slice that passes the radius R no later than the time t0 (when the first light ray from the singular point passes there) needs a lag of at
   least alpha(R)^5 (T - t0)^2 / A0^2.
4. So the slices cannot stay under that light ray for ever: T - t0 <= 3M A0^2 / alpha(R)^5 + a term fixed by the lag at the start.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology
open scoped ContDiff

namespace LCC24

noncomputable section

/-- the clock factor outside a round body of mass M -/
def outα (M r : ℝ) : ℝ := √(1 - 2 * M / r)

/-- the length factor there -/
def outβ (M r : ℝ) : ℝ := 1 / √(1 - 2 * M / r)

/-- an even slice t = f(r) outside the radius b of a round body of mass M, with the time T far away -/
structure Outside (M b T : ℝ) (f : ℝ → ℝ) : Prop where
  diff : ∀ r, b < r → DifferentiableAt ℝ f r
  space : ∀ r, b < r → outα M r * |deriv f r| < outβ M r
  even : ∀ r, b < r → HasDerivAt (pullS (outα M) (outβ M) f) 0 r
  far : Tendsto f atTop (𝓝 T)

/-- the even slice outside the body with the time T far away and the lag C -/
def outer (M T C r : ℝ) : ℝ := T - ∫ s in Ioi r, slopeS (outα M) (outβ M) C s

/-- the rate of a clock whose slice at the far time T is t = f T r: proper time from slice to slice for each unit of T -/
def rateS (α β : ℝ → ℝ) (f : ℝ → ℝ → ℝ) (T r : ℝ) : ℝ := deriv (fun t => f t r) T / √(1 / α r ^ 2 - deriv (f T) r ^ 2 / β r ^ 2)

/-- s^3 (s - 2M) + C^2 -/
def quart (M C s : ℝ) : ℝ := s ^ 3 * (s - 2 * M) + C ^ 2

/-- the change of the slope with the lag -/
def lagK (M C s : ℝ) : ℝ := s ^ 4 / √(quart M C s) ^ 3

theorem lagK_nonneg (M C r : ℝ) : 0 ≤ lagK M C r := by rw [lagK]; positivity

theorem quart_cont (M C : ℝ) : Continuous (quart M C) := by unfold quart; fun_prop

section

variable {M b : ℝ} (hM : 0 ≤ M) (hb : 2 * M < b)
include hM hb

theorem out_pos {r : ℝ} (hr : b ≤ r) : 0 < 1 - 2 * M / r := by
  have hr0 : 0 < r := by linarith
  rw [sub_pos, div_lt_one hr0]; linarith

theorem outα_pos {r : ℝ} (hr : b ≤ r) : 0 < outα M r := Real.sqrt_pos.mpr (out_pos hM hb hr)

theorem outβ_pos {r : ℝ} (hr : b ≤ r) : 0 < outβ M r := one_div_pos.mpr (outα_pos hM hb hr)

theorem outα_sq {r : ℝ} (hr : b ≤ r) : outα M r ^ 2 = 1 - 2 * M / r := Real.sq_sqrt (out_pos hM hb hr).le

theorem outα_mono {r s : ℝ} (hr : b ≤ r) (hrs : r ≤ s) : outα M r ≤ outα M s := by
  have hr0 : 0 < r := by linarith
  refine Real.sqrt_le_sqrt ?_
  have : 2 * M / s ≤ 2 * M / r := div_le_div_of_nonneg_left (by linarith) hr0 hrs
  linarith

theorem quart_eq {r : ℝ} (hr : b ≤ r) (C : ℝ) : outα M r ^ 2 * r ^ 4 + C ^ 2 = quart M C r := by
  have hr0 : 0 < r := by linarith
  rw [outα_sq hM hb hr, quart]; field_simp

theorem quart_pos {r : ℝ} (hr : b ≤ r) (C : ℝ) : 0 < quart M C r := by
  have hr0 : 0 < r := by linarith
  have h1 : 0 < r - 2 * M := by linarith
  rw [quart]; positivity

theorem root_ge {r s : ℝ} (hr : b ≤ r) (hrs : r ≤ s) (C : ℝ) : outα M r * s ^ 2 ≤ √(quart M C s) := by
  have hs : b ≤ s := hr.trans hrs
  refine Real.le_sqrt_of_sq_le ?_
  rw [← quart_eq hM hb hs, mul_pow]
  have h1 := pow_le_pow_left₀ (outα_pos hM hb hr).le (outα_mono hM hb hr hrs) 2
  nlinarith [sq_nonneg C, mul_le_mul_of_nonneg_right h1 (by positivity : (0 : ℝ) ≤ s ^ 4)]

theorem slope_out {r : ℝ} (hr : b ≤ r) (C : ℝ) :
    slopeS (outα M) (outβ M) C r = C * r / ((r - 2 * M) * √(quart M C r)) := by
  have hr0 : 0 < r := by linarith
  have ha := outα_pos hM hb hr
  have h1 : 0 < r - 2 * M := by linarith
  have hq := Real.sqrt_pos.mpr (quart_pos hM hb hr C)
  rw [slopeS_eq C hr0 ha, quart_eq hM hb hr, show outβ M r = 1 / outα M r from rfl]
  have e : C * (1 / outα M r) / (outα M r * √(quart M C r)) = C / (outα M r ^ 2 * √(quart M C r)) := by field_simp
  rw [e, outα_sq hM hb hr, show 1 - 2 * M / r = (r - 2 * M) / r by field_simp]
  field_simp

theorem slope_lag {r : ℝ} (hr : b ≤ r) (C : ℝ) : HasDerivAt (fun C => slopeS (outα M) (outβ M) C r) (lagK M C r) C := by
  have hr0 : 0 < r := by linarith
  have h1 : 0 < r - 2 * M := by linarith
  have hq0 := quart_pos hM hb hr C
  have hq := Real.sqrt_pos.mpr hq0
  have h2 : HasDerivAt (fun C => quart M C r) (2 * C) C := by
    have := ((hasDerivAt_id C).fun_pow 2).const_add (r ^ 3 * (r - 2 * M))
    simpa [quart] using this
  have h3 := (((hasDerivAt_id C).mul_const r).fun_div ((h2.sqrt hq0.ne').const_mul (r - 2 * M)) (mul_pos h1 hq).ne')
  have e : (fun C => slopeS (outα M) (outβ M) C r) = fun C => id C * r / ((r - 2 * M) * √(quart M C r)) :=
    funext fun C => slope_out hM hb hr C
  rw [e]
  refine h3.congr_deriv ?_
  have h4 : √(quart M C r) ^ 2 = r ^ 3 * (r - 2 * M) + C ^ 2 := Real.sq_sqrt hq0.le
  rw [lagK, id]
  field_simp
  rw [h4]; ring

theorem lagK_le {r s : ℝ} (hr : b ≤ r) (hrs : r ≤ s) (C : ℝ) : lagK M C s ≤ 1 / outα M r ^ 3 * (1 / s ^ 2) := by
  have hs0 : 0 < s := by linarith
  have ha := outα_pos hM hb hr
  have h1 := pow_le_pow_left₀ (by positivity) (root_ge hM hb hr hrs C) 3
  rw [lagK]
  calc s ^ 4 / √(quart M C s) ^ 3 ≤ s ^ 4 / (outα M r * s ^ 2) ^ 3 := div_le_div_of_nonneg_left (by positivity) (by positivity) h1
    _ = _ := by field_simp

theorem slope_out_le {r s : ℝ} (hr : b ≤ r) (hrs : r ≤ s) (C : ℝ) :
    |slopeS (outα M) (outβ M) C s| ≤ |C| / outα M r ^ 3 * (1 / s ^ 2) := by
  have hs0 : 0 < s := by linarith
  have ha := outα_pos hM hb hr
  have has := outα_pos hM hb (hr.trans hrs)
  have hm := outα_mono hM hb hr hrs
  have h1 := root_ge hM hb hr hrs C
  rw [slopeS_eq C hs0 has, quart_eq hM hb (hr.trans hrs), show outβ M s = 1 / outα M s from rfl, abs_div, abs_mul,
    abs_of_pos (one_div_pos.mpr has), abs_of_pos (mul_pos has (lt_of_lt_of_le (by positivity) h1))]
  have h2 : outα M r ^ 3 * s ^ 2 ≤ outα M s * (outα M s * √(quart M C s)) := by
    calc outα M r ^ 3 * s ^ 2 = outα M r * (outα M r * (outα M r * s ^ 2)) := by ring
      _ ≤ _ := mul_le_mul hm (mul_le_mul hm h1 (by positivity) has.le) (by positivity) has.le
  calc |C| * (1 / outα M s) / (outα M s * √(quart M C s)) = |C| / (outα M s * (outα M s * √(quart M C s))) := by field_simp
    _ ≤ |C| / (outα M r ^ 3 * s ^ 2) := div_le_div_of_nonneg_left (abs_nonneg _) (by positivity) h2
    _ = _ := by field_simp

theorem lagK_cont (C : ℝ) : ContinuousOn (lagK M C) (Ici b) :=
  (continuousOn_pow 4).div (((quart_cont M C).continuousOn.sqrt).pow 3) fun _ hr =>
    (pow_pos (Real.sqrt_pos.mpr (quart_pos hM hb hr C)) 3).ne'

theorem slope_out_cont (C : ℝ) : ContinuousOn (slopeS (outα M) (outβ M) C) (Ici b) := by
  refine ContinuousOn.congr (f := fun r => C * r / ((r - 2 * M) * √(quart M C r))) ?_ fun _ hr => slope_out hM hb hr C
  refine (continuousOn_const.mul continuousOn_id).div (((continuousOn_id.sub continuousOn_const)).mul
    (quart_cont M C).continuousOn.sqrt) fun r hr => ?_
  have hr' : b ≤ r := hr
  have h1 : 0 < r - 2 * M := by linarith
  exact (mul_pos h1 (Real.sqrt_pos.mpr (quart_pos hM hb hr C))).ne'

end

/-! ## Tails of integrals -/

theorem inv_sq_tail {r : ℝ} (hr : 0 < r) : IntegrableOn (fun s : ℝ => 1 / s ^ 2) (Ioi r) ∧ ∫ s in Ioi r, 1 / s ^ 2 = 1 / r := by
  have h1 : ∀ x ∈ Ici r, HasDerivAt (fun s : ℝ => -(1 / s)) (1 / x ^ 2) x := fun x hx => by
    have hx0 : x ≠ 0 := (lt_of_lt_of_le hr hx).ne'
    have := (hasDerivAt_inv hx0).fun_neg
    simpa [one_div] using this
  have h2 : Tendsto (fun s : ℝ => -(1 / s)) atTop (𝓝 0) := by
    have := tendsto_inv_atTop_zero (𝕜 := ℝ).neg
    simpa [one_div] using this
  have h3 := integrableOn_Ioi_deriv_of_nonneg' h1 (fun x _ => by positivity) h2
  refine ⟨h3, ?_⟩
  rw [integral_Ioi_of_hasDerivAt_of_tendsto' h1 h3 h2]; ring

theorem tail_deriv {h : ℝ → ℝ} {b r : ℝ} (hbr : b < r) (hi : IntegrableOn h (Ioi b)) (hc : ContinuousOn h (Ioi b)) :
    HasDerivAt (fun x => ∫ s in Ioi x, h s) (-h r) r := by
  have h1 : ∀ᶠ x in 𝓝 r, (∫ s in Ioi x, h s) = (∫ s in Ioi b, h s) - ∫ s in b..x, h s := by
    filter_upwards [lt_mem_nhds hbr] with x hx
    rw [← intervalIntegral.integral_Ioi_sub_Ioi hi hx.le]; ring
  have h2 : IntervalIntegrable h volume b r :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le hbr.le).mpr (hi.mono_set Ioc_subset_Ioi_self)
  have h3 := intervalIntegral.integral_hasDerivAt_right h2
    (hc.stronglyMeasurableAtFilter isOpen_Ioi r hbr) (hc.continuousAt (Ioi_mem_nhds hbr))
  exact ((h3.const_sub _).congr_of_eventuallyEq h1)

section

variable {M b : ℝ} (hM : 0 ≤ M) (hb : 2 * M < b)
include hM hb

theorem slope_out_integrable {r : ℝ} (hr : b ≤ r) (C : ℝ) : IntegrableOn (slopeS (outα M) (outβ M) C) (Ioi r) := by
  have hr0 : 0 < r := by linarith
  refine ((inv_sq_tail hr0).1.const_mul (|C| / outα M r ^ 3)).mono' ?_ ?_
  · exact ((slope_out_cont hM hb C).mono fun s hs => hr.trans (le_of_lt hs)).aestronglyMeasurable measurableSet_Ioi
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with s hs
    exact slope_out_le hM hb hr (le_of_lt hs) C

theorem lagK_integrable {r : ℝ} (hr : b ≤ r) (C : ℝ) : IntegrableOn (lagK M C) (Ioi r) := by
  have hr0 : 0 < r := by linarith
  refine ((inv_sq_tail hr0).1.const_mul (1 / outα M r ^ 3)).mono' ?_ ?_
  · exact ((lagK_cont hM hb C).mono fun s hs => hr.trans (le_of_lt hs)).aestronglyMeasurable measurableSet_Ioi
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with s hs
    rw [Real.norm_of_nonneg (lagK_nonneg M C s)]
    exact lagK_le hM hb hr (le_of_lt hs) C

/-- the time at r falls behind as the lag grows -/
theorem tail_lag {r : ℝ} (hr : b ≤ r) (C : ℝ) :
    HasDerivAt (fun C => ∫ s in Ioi r, slopeS (outα M) (outβ M) C s) (∫ s in Ioi r, lagK M C s) C := by
  have hr0 : 0 < r := by linarith
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict (Ioi r)) (𝕜 := ℝ) (x₀ := C)
    (F := fun C s => slopeS (outα M) (outβ M) C s) (F' := fun C s => lagK M C s) (s := univ)
    (bound := fun s => 1 / outα M r ^ 3 * (1 / s ^ 2)) univ_mem (Eventually.of_forall fun D => ?_) (slope_out_integrable hM hb hr C) ?_ ?_
    ((inv_sq_tail hr0).1.const_mul _) ?_).2
  · exact (slope_out_integrable hM hb hr D).aestronglyMeasurable
  · exact (lagK_integrable hM hb hr C).aestronglyMeasurable
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with s hs D _
    rw [Real.norm_of_nonneg (lagK_nonneg M D s)]
    exact lagK_le hM hb hr (le_of_lt hs) D
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with s hs D _
    exact slope_lag hM hb (hr.trans (le_of_lt hs)) D

/-! ## The slices outside -/

/-- every even slice outside has one lag C, and is the one of the formula -/
theorem outside_form {T : ℝ} {f : ℝ → ℝ} (h : Outside M b T f) :
    ∃ C : ℝ, (∀ r, b < r → pullS (outα M) (outβ M) f r = C) ∧ ∀ r, b < r → f r = outer M T C r := by
  have h1 : ∀ r, b < r → pullS (outα M) (outβ M) f r = pullS (outα M) (outβ M) f (b + 1) := fun r hr =>
    isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi
      (fun x hx => (h.even x hx).differentiableAt.differentiableWithinAt)
      (fun x hx => (h.even x hx).deriv) hr (mem_Ioi.mpr (by linarith : b < b + 1))
  refine ⟨_, h1, fun r hr => ?_⟩
  have h2 := integral_Ioi_of_hasDerivAt_of_tendsto' (f := f) (a := r) (m := T)
    (f' := slopeS (outα M) (outβ M) (pullS (outα M) (outβ M) f (b + 1)))
    (fun x hx => by
      have hx1 : b < x := lt_of_lt_of_le hr hx
      have := (pull_at_place (by linarith) (outα_pos hM hb hx1.le) (outβ_pos hM hb hx1.le) (h.space x hx1)).mp (h1 x hx1)
      rw [← this]; exact (h.diff x hx1).hasDerivAt)
    (slope_out_integrable hM hb hr.le _) h.far
  rw [outer, h2]; ring

theorem outer_deriv (T C : ℝ) {r : ℝ} (hr : b < r) : HasDerivAt (outer M T C) (slopeS (outα M) (outβ M) C r) r := by
  have h1 := (tail_deriv hr (slope_out_integrable hM hb le_rfl C)
    ((slope_out_cont hM hb C).mono Ioi_subset_Ici_self)).const_sub T
  rwa [neg_neg] at h1

/-- and for every T and every C there is one -/
theorem outer_outside (T C : ℝ) : Outside M b T (outer M T C) ∧ ∀ r, b < r → pullS (outα M) (outβ M) (outer M T C) r = C := by
  have hs : ∀ r, b < r → outα M r * |deriv (outer M T C) r| < outβ M r := fun r hr => by
    have hr0 : 0 < r := by linarith
    have ha := outα_pos hM hb hr.le
    have hbt := outβ_pos hM hb hr.le
    have h1 := slope_abs_lt (C / outα M r) hr0
    rw [(outer_deriv hM hb T C hr).deriv]
    have e : outα M r * |slopeS (outα M) (outβ M) C r| = outβ M r * |slope (C / outα M r) r| := by
      rw [slopeS, abs_mul, abs_of_pos (div_pos hbt ha)]; field_simp
    rw [e]; nlinarith
  have hp : ∀ r, b < r → pullS (outα M) (outβ M) (outer M T C) r = C := fun r hr =>
    (pull_at_place (by linarith) (outα_pos hM hb hr.le) (outβ_pos hM hb hr.le) (hs r hr)).mpr (outer_deriv hM hb T C hr).deriv
  refine ⟨⟨fun r hr => (outer_deriv hM hb T C hr).differentiableAt, hs, fun r hr => ?_, ?_⟩, hp⟩
  · refine (hasDerivAt_const r C).congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds hr] with x hx using hp x hx
  · have h1 := intervalIntegral_tendsto_integral_Ioi b (slope_out_integrable hM hb le_rfl C) tendsto_id
    have h2 : Tendsto (fun r => ∫ s in Ioi r, slopeS (outα M) (outβ M) C s) atTop (𝓝 0) := by
      have h3 := h1.const_sub (∫ s in Ioi b, slopeS (outα M) (outβ M) C s)
      rw [sub_self] at h3
      refine h3.congr' ?_
      filter_upwards [eventually_ge_atTop b] with r hr
      rw [id, ← intervalIntegral.integral_Ioi_sub_Ioi (slope_out_integrable hM hb le_rfl C) hr]; ring
    have h3 := h2.const_sub T
    rw [sub_zero] at h3
    exact h3

/-! ## How the rate falls off -/

/-- sqrt(1 - 2M/r + C^2/r^4) -/
theorem root_far (C : ℝ) : Tendsto (fun r => √(quart M C r) / r ^ 2) atTop (𝓝 1) := by
  have h1 : Tendsto (fun r : ℝ => 1 - 2 * M * r⁻¹ + C ^ 2 * (r⁻¹) ^ 4) atTop (𝓝 (1 - 2 * M * 0 + C ^ 2 * 0 ^ 4)) :=
    (tendsto_const_nhds.sub (tendsto_inv_atTop_zero.const_mul _)).add ((tendsto_inv_atTop_zero.pow 4).const_mul _)
  have h2 := h1.sqrt
  rw [show 1 - 2 * M * 0 + C ^ 2 * 0 ^ 4 = (1 : ℝ) by ring, Real.sqrt_one] at h2
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop b] with r hr
  have hr0 : 0 < r := by linarith
  rw [show 1 - 2 * M * r⁻¹ + C ^ 2 * (r⁻¹) ^ 4 = quart M C r / (r ^ 2) ^ 2 by rw [quart]; field_simp,
    Real.sqrt_div (quart_pos hM hb hr.le C).le, Real.sqrt_sq (by positivity)]

theorem root_far_rate (C : ℝ) : Tendsto (fun r => r * (1 - √(quart M C r) / r ^ 2)) atTop (𝓝 M) := by
  have h1 : Tendsto (fun r : ℝ => 2 * M - C ^ 2 * (r⁻¹) ^ 3) atTop (𝓝 (2 * M - C ^ 2 * 0 ^ 3)) :=
    tendsto_const_nhds.sub ((tendsto_inv_atTop_zero.pow 3).const_mul _)
  have h2 := h1.div ((root_far hM hb C).const_add 1) (by norm_num)
  rw [show (2 * M - C ^ 2 * 0 ^ 3) / (1 + 1) = M by ring] at h2
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop b] with r hr
  have hr0 : 0 < r := by linarith
  have hq := Real.sqrt_pos.mpr (quart_pos hM hb hr.le C)
  have h3 : √(quart M C r) ^ 2 = r ^ 3 * (r - 2 * M) + C ^ 2 := Real.sq_sqrt (quart_pos hM hb hr.le C).le
  have h4 : 0 < 1 + √(quart M C r) / r ^ 2 := by positivity
  rw [Pi.div_apply, div_eq_iff h4.ne']
  have e : r * (1 - √(quart M C r) / r ^ 2) * (1 + √(quart M C r) / r ^ 2) = r * (1 - √(quart M C r) ^ 2 / r ^ 4) := by field_simp; ring
  rw [e, h3]; field_simp; ring

theorem lag_far (C : ℝ) : Tendsto (fun r => r * ∫ s in Ioi r, lagK M C s) atTop (𝓝 1) := by
  have h1 : Tendsto (fun r => 1 / (√(quart M C r) / r ^ 2) ^ 3) atTop (𝓝 1) := by
    have := ((root_far hM hb C).pow 3).inv₀ (by norm_num)
    simpa [one_div] using this
  rw [Metric.tendsto_atTop]
  intro ε hε
  obtain ⟨S, hS⟩ := Metric.tendsto_atTop.mp h1 (ε / 2) (by positivity)
  refine ⟨max S (b + 1), fun r hr => ?_⟩
  have hrS : S ≤ r := (le_max_left _ _).trans hr
  have hrb : b < r := by linarith [(le_max_right S (b + 1)).trans hr]
  have hr0 : 0 < r := by linarith
  have h2 : ‖∫ s in Ioi r, (lagK M C s - 1 / s ^ 2)‖ ≤ ∫ s in Ioi r, ε / 2 * (1 / s ^ 2) := by
    refine norm_integral_le_of_norm_le ((inv_sq_tail hr0).1.const_mul _) ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with s hs
    have hs' : r < s := hs
    have hs0 : 0 < s := by linarith
    have h3 := hS s (hrS.trans hs'.le)
    rw [Real.dist_eq] at h3
    have hq := Real.sqrt_pos.mpr (quart_pos hM hb (hrb.trans hs').le C)
    have e : lagK M C s - 1 / s ^ 2 = (1 / (√(quart M C s) / s ^ 2) ^ 3 - 1) * (1 / s ^ 2) := by rw [lagK]; field_simp
    rw [e, norm_mul, Real.norm_eq_abs, Real.norm_of_nonneg (by positivity : (0 : ℝ) ≤ 1 / s ^ 2)]
    exact mul_le_mul_of_nonneg_right h3.le (by positivity)
  rw [integral_sub (lagK_integrable hM hb hrb.le C) (inv_sq_tail hr0).1, integral_const_mul, (inv_sq_tail hr0).2, Real.norm_eq_abs] at h2
  have e : r * (∫ s in Ioi r, lagK M C s) - 1 = r * ((∫ s in Ioi r, lagK M C s) - 1 / r) := by field_simp
  rw [Real.dist_eq, e, abs_mul, abs_of_pos hr0]
  calc r * |(∫ s in Ioi r, lagK M C s) - 1 / r| ≤ r * (ε / 2 * (1 / r)) := mul_le_mul_of_nonneg_left h2 hr0.le
    _ = ε / 2 := by field_simp
    _ < ε := by linarith

/-- **The fall-off of the rate is the mass plus the growth of the lag.** f T: even slices outside the body, one for each far time T near T0,
with lags C(T). Then the rate of their clock is 1 - (M + C'(T0))/r to first order in 1/r. -/
theorem rate_falls_off {f : ℝ → ℝ → ℝ} {C : ℝ → ℝ} {T₀ C' : ℝ}
    (hf : ∀ᶠ T in 𝓝 T₀, Outside M b T (f T) ∧ ∀ r, b < r → pullS (outα M) (outβ M) (f T) r = C T) (hC : HasDerivAt C C' T₀) :
    Tendsto (fun r => r * (1 - rateS (outα M) (outβ M) f T₀ r)) atTop (𝓝 (M + C')) := by
  have h0 := hf.self_of_nhds
  have hform : ∀ᶠ T in 𝓝 T₀, ∀ r, b < r → f T r = T - ∫ s in Ioi r, slopeS (outα M) (outβ M) (C T) s := by
    filter_upwards [hf] with T hT r hr
    obtain ⟨D, h1, h2⟩ := outside_form hM hb hT.1
    have h3 : D = C T := (h1 r hr).symm.trans (hT.2 r hr)
    rw [h2 r hr, h3, outer]
  have hrate : ∀ r, b < r → rateS (outα M) (outβ M) f T₀ r
      = (1 - (∫ s in Ioi r, lagK M (C T₀) s) * C') * (√(quart M (C T₀) r) / r ^ 2) := fun r hr => by
    have hr0 : 0 < r := by linarith
    have ha := outα_pos hM hb hr.le
    have hq0 := quart_pos hM hb hr.le (C T₀)
    have hq := Real.sqrt_pos.mpr hq0
    have h1 : HasDerivAt (fun T => f T r) (1 - (∫ s in Ioi r, lagK M (C T₀) s) * C') T₀ := by
      have h2 := (hasDerivAt_id T₀).fun_sub (HasDerivAt.comp T₀ (tail_lag hM hb hr.le (C T₀)) hC)
      refine h2.congr_of_eventuallyEq ?_
      filter_upwards [hform] with T hT using hT r hr
    have h3 : deriv (f T₀) r = slopeS (outα M) (outβ M) (C T₀) r :=
      (pull_at_place hr0 ha (outβ_pos hM hb hr.le) (h0.1.space r hr)).mp (h0.2 r hr)
    have h4 : 1 / outα M r ^ 2 - deriv (f T₀) r ^ 2 / outβ M r ^ 2 = (r ^ 2) ^ 2 / quart M (C T₀) r := by
      have h5 := quart_eq hM hb hr.le (C T₀)
      have h6 : √(quart M (C T₀) r) ^ 2 = quart M (C T₀) r := Real.sq_sqrt hq0.le
      rw [h3, slopeS_eq (C T₀) hr0 ha, h5, show outβ M r = 1 / outα M r from rfl]
      have h7 : 1 / outα M r ^ 2 - (C T₀ * (1 / outα M r) / (outα M r * √(quart M (C T₀) r))) ^ 2 / (1 / outα M r) ^ 2
          = (√(quart M (C T₀) r) ^ 2 - C T₀ ^ 2) / (outα M r ^ 2 * √(quart M (C T₀) r) ^ 2) := by field_simp
      rw [h7, h6, ← h5]
      have h8 : 0 < outα M r ^ 2 * r ^ 4 + C T₀ ^ 2 := by rw [h5]; exact hq0
      field_simp; ring
    rw [rateS, h1.deriv, h4, Real.sqrt_div (by positivity), Real.sqrt_sq (by positivity)]
    field_simp
  have h1 := (root_far_rate hM hb (C T₀)).add (((lag_far hM hb (C T₀)).mul_const C').mul (root_far hM hb (C T₀)))
  rw [show M + 1 * C' * 1 = M + C' by ring] at h1
  refine h1.congr' ?_
  filter_upwards [eventually_gt_atTop b] with r hr
  rw [hrate r hr]; ring

/-! ## Under the first light ray -/

/-- **Under the light ray the lag must be large.** A slice outside the body with the far time T that passes the radius R no later than t0 < T has a
lag of at least alpha(R)^5 (T - t0)^2 / A0^2. -/
theorem lag_under_light {T t₀ R C : ℝ} (hR : b < R) (ht : t₀ < T) {f : ℝ → ℝ} (h : Outside M b T f)
    (hC : ∀ r, b < r → pullS (outα M) (outβ M) f r = C) (under : f R ≤ t₀) : outα M R ^ 5 * (T - t₀) ^ 2 ≤ A0 ^ 2 * C := by
  have hR0 : 0 < R := by linarith
  have hk := outα_pos hM hb hR.le
  obtain ⟨D, h1, h2⟩ := outside_form hM hb h
  have h3 : D = C := (h1 R hR).symm.trans (hC R hR)
  subst h3
  have h4 : T - t₀ ≤ ∫ s in Ioi R, slopeS (outα M) (outβ M) D s := by
    have := h2 R hR; rw [outer] at this; linarith
  have hpos : 0 < D := by
    by_contra hn
    push Not at hn
    have h5 : ∫ s in Ioi R, slopeS (outα M) (outβ M) D s ≤ 0 := by
      refine setIntegral_nonpos measurableSet_Ioi fun s hs => ?_
      have hs' : R < s := hs
      rw [slope_out hM hb (hR.trans hs').le]
      have h6 : 0 < s - 2 * M := by linarith
      have h7 := Real.sqrt_pos.mpr (quart_pos hM hb (hR.trans hs').le D)
      exact div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg hn (by linarith)) (mul_pos h6 h7).le
    linarith
  have h5 : ∫ s in Ioi R, slopeS (outα M) (outβ M) D s ≤ 1 / outα M R ^ 2 * (√(D / outα M R) * A0) := by
    have h6 : ∫ s in Ioi (0 : ℝ), slope (D / outα M R) s = √(D / outα M R) * A0 := by
      have hdk : 0 < D / outα M R := div_pos hpos hk
      rw [slope_integral, Real.sign_of_pos hdk, one_mul, abs_of_pos hdk]
    rw [← h6, ← integral_const_mul]
    calc ∫ s in Ioi R, slopeS (outα M) (outβ M) D s ≤ ∫ s in Ioi R, 1 / outα M R ^ 2 * slope (D / outα M R) s := by
          refine setIntegral_mono_on (slope_out_integrable hM hb hR.le D)
            (((slope_integrable _).mono_set (Ioi_subset_Ioi hR0.le)).const_mul _) measurableSet_Ioi fun s hs => ?_
          have hs' : R < s := hs
          have hs0 : 0 < s := by linarith
          have has := outα_pos hM hb (hR.trans hs').le
          have hm := outα_mono hM hb hR.le hs'.le
          have h7 : slope (D / outα M s) s ≤ slope (D / outα M R) s := by
            have h8 : D / outα M s ≤ D / outα M R := div_le_div_of_nonneg_left hpos.le hk hm
            rcases h8.eq_or_lt with h9 | h9
            · rw [h9]
            · exact (slope_lt hs0 h9).le
          have h10 : outβ M s / outα M s ≤ 1 / outα M R ^ 2 := by
            rw [show outβ M s / outα M s = 1 / outα M s ^ 2 by rw [show outβ M s = 1 / outα M s from rfl]; field_simp]
            exact one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hk.le hm 2)
          exact mul_le_mul h10 h7 (slope_pos (div_pos hpos has) s).le (by positivity)
      _ ≤ _ := setIntegral_mono_set ((slope_integrable _).const_mul _)
          ((ae_restrict_mem measurableSet_Ioi).mono fun s hs => mul_nonneg (by positivity) (slope_pos (div_pos hpos hk) s).le)
          (LE.le.eventuallyLE (Ioi_subset_Ioi hR0.le))
  have h6 : outα M R ^ 2 * (T - t₀) ≤ √(D / outα M R) * A0 := by
    have h7 := h4.trans h5
    rw [one_div_mul_eq_div, le_div_iff₀ (by positivity)] at h7
    linarith
  have h7 := pow_le_pow_left₀ (mul_nonneg (by positivity) (by linarith)) h6 2
  rw [mul_pow, mul_pow, Real.sq_sqrt (by positivity)] at h7
  calc outα M R ^ 5 * (T - t₀) ^ 2 = outα M R * ((outα M R ^ 2) ^ 2 * (T - t₀) ^ 2) := by ring
    _ ≤ outα M R * (D / outα M R * A0 ^ 2) := mul_le_mul_of_nonneg_left h7 hk.le
    _ = A0 ^ 2 * D := by field_simp

/-- **The meeting comes after a finite time of the far clock.** Outside the radius b of a round body of mass M: even slices f T, one for each far
time T from T0 to T1, with lags C(T). Named hypothesis (mass): the rate of their clock falls off as 1 - a/r with a <= 4M. If the last slice
still passes the radius R no later than t0, when the first light ray from the singular point passes there, then T1 cannot be large. -/
theorem finite_clock_time {R t₀ T₀ T₁ : ℝ} (hR : b < R) (h01 : T₀ ≤ T₁) (ht : t₀ < T₁) {f : ℝ → ℝ → ℝ} {C : ℝ → ℝ}
    (slices : ∀ T ∈ Icc T₀ T₁, Outside M b T (f T) ∧ ∀ r, b < r → pullS (outα M) (outβ M) (f T) r = C T)
    (cont : ContinuousOn C (Icc T₀ T₁)) (diff : ∀ T ∈ Ioo T₀ T₁, DifferentiableAt ℝ C T)
    (mass : ∀ T ∈ Ioo T₀ T₁, ∃ a : ℝ, a ≤ 4 * M ∧ Tendsto (fun r => r * (1 - rateS (outα M) (outβ M) f T r)) atTop (𝓝 a))
    (under : f T₁ R ≤ t₀) :
    outα M R ^ 5 * (T₁ - t₀) ^ 2 ≤ A0 ^ 2 * (C T₀ + 3 * M * (T₁ - T₀)) ∧
      T₁ ≤ t₀ + 3 * M * A0 ^ 2 / outα M R ^ 5 + √(A0 ^ 2 * |C T₀ + 3 * M * (t₀ - T₀)| / outα M R ^ 5) := by
  have hk := outα_pos hM hb hR.le
  have h1 := lag_under_light hM hb hR ht (slices T₁ (right_mem_Icc.mpr h01)).1 (slices T₁ (right_mem_Icc.mpr h01)).2 under
  have h2 : C T₁ - C T₀ ≤ 3 * M * (T₁ - T₀) := by
    refine (convex_Icc T₀ T₁).image_sub_le_mul_sub_of_deriv_le cont ?_ ?_ T₀ (left_mem_Icc.mpr h01) T₁ (right_mem_Icc.mpr h01) h01
    · rw [interior_Icc]; exact fun T hT => (diff T hT).differentiableWithinAt
    · rw [interior_Icc]
      intro T hT
      obtain ⟨a, ha, hlim⟩ := mass T hT
      have h3 : ∀ᶠ t in 𝓝 T, Outside M b t (f t) ∧ ∀ r, b < r → pullS (outα M) (outβ M) (f t) r = C t := by
        filter_upwards [Icc_mem_nhds hT.1 hT.2] with t ht using slices t ht
      have h4 := tendsto_nhds_unique hlim (rate_falls_off hM hb h3 (diff T hT).hasDerivAt)
      linarith
  have h3 : outα M R ^ 5 * (T₁ - t₀) ^ 2 ≤ A0 ^ 2 * (C T₀ + 3 * M * (T₁ - T₀)) :=
    h1.trans (mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _))
  refine ⟨h3, ?_⟩
  have hK : 0 < outα M R ^ 5 := by positivity
  set u := T₁ - t₀ with hu
  set q := 3 * M * A0 ^ 2 / outα M R ^ 5 with hq
  set d := A0 ^ 2 * |C T₀ + 3 * M * (t₀ - T₀)| / outα M R ^ 5 with hd
  have hq0 : 0 ≤ q := by positivity
  have hd0 : 0 ≤ d := by positivity
  have h4 : u ^ 2 ≤ d + q * u := by
    have h5 : A0 ^ 2 * (C T₀ + 3 * M * (T₁ - T₀)) ≤ outα M R ^ 5 * (d + q * u) := by
      have h6 : outα M R ^ 5 * (d + q * u) = A0 ^ 2 * |C T₀ + 3 * M * (t₀ - T₀)| + 3 * M * A0 ^ 2 * u := by
        rw [hd, hq]; field_simp
      rw [h6, hu]
      have h7 := mul_le_mul_of_nonneg_left (le_abs_self (C T₀ + 3 * M * (t₀ - T₀))) (sq_nonneg A0)
      nlinarith
    exact le_of_mul_le_mul_left (h3.trans h5) hK
  have h5 : u ≤ q + √d := by
    by_contra h6
    push Not at h6
    have h7 := Real.sqrt_nonneg d
    have h8 := Real.sq_sqrt hd0
    nlinarith
  linarith

/-- the hypotheses can be met: slices of one and the same lag C0, for all far times; the rate of their clock falls off as 1 - M/r -/
theorem same_lag (C₀ : ℝ) :
    (∀ T : ℝ, Outside M b T (outer M T C₀) ∧ ∀ r, b < r → pullS (outα M) (outβ M) (outer M T C₀) r = C₀) ∧
      (∀ T : ℝ, M ≤ 4 * M ∧ Tendsto (fun r => r * (1 - rateS (outα M) (outβ M) (fun T => outer M T C₀) T r)) atTop (𝓝 M)) ∧
      ∀ T R : ℝ, ∃ t₀ : ℝ, outer M T C₀ R ≤ t₀ := by
  refine ⟨fun T => outer_outside hM hb T C₀, fun T => ⟨by linarith, ?_⟩, fun T R => ⟨_, le_rfl⟩⟩
  have := rate_falls_off hM hb (f := fun T => outer M T C₀) (C := fun _ => C₀) (T₀ := T) (C' := 0)
    (Eventually.of_forall fun T => outer_outside hM hb T C₀) (hasDerivAt_const _ _)
  rwa [add_zero] at this

end

/-- flat space: an even slice with the time T >= 0 far away that stays under the first light ray t = r from p has a pull of at least
(T/A0)^2 -/
theorem flat_under_light {f : ℝ → ℝ} (h : RoundEven f) {C T : ℝ} (hC : ∀ r, 0 < r → pull f r = C) (hT : Tendsto f atTop (𝓝 T)) (hT0 : 0 ≤ T)
    (under : ∀ r, 0 < r → f r ≤ r) : (T / A0) ^ 2 ≤ C := by
  have h1 := centre_limit h hC hT
  have h2 : T - Real.sign C * √|C| * A0 ≤ 0 := by
    refine le_of_tendsto_of_tendsto h1 (tendsto_id.mono_left nhdsWithin_le_nhds : Tendsto (fun r : ℝ => r) (𝓝[>] 0) (𝓝 0)) ?_
    filter_upwards [self_mem_nhdsWithin] with r hr using under r hr
  have hA := A0_pos
  rcases lt_trichotomy C 0 with h3 | h3 | h3
  · exfalso
    rw [Real.sign_of_neg h3] at h2
    have := mul_pos (Real.sqrt_pos.mpr (abs_pos.mpr h3.ne)) hA
    linarith
  · subst h3
    simp only [Real.sign_zero, zero_mul, sub_zero] at h2
    have : T = 0 := le_antisymm h2 hT0
    simp [this]
  · rw [Real.sign_of_pos h3, one_mul, abs_of_pos h3] at h2
    have h4 : T / A0 ≤ √C := by rw [div_le_iff₀ hA]; linarith
    calc (T / A0) ^ 2 ≤ √C ^ 2 := pow_le_pow_left₀ (by positivity) h4 2
      _ = C := Real.sq_sqrt h3.le

end

end LCC24

#print axioms LCC24.lagK_nonneg
#print axioms LCC24.quart_cont
#print axioms LCC24.out_pos
#print axioms LCC24.outα_pos
#print axioms LCC24.outβ_pos
#print axioms LCC24.outα_sq
#print axioms LCC24.outα_mono
#print axioms LCC24.quart_eq
#print axioms LCC24.quart_pos
#print axioms LCC24.root_ge
#print axioms LCC24.slope_out
#print axioms LCC24.slope_lag
#print axioms LCC24.lagK_le
#print axioms LCC24.slope_out_le
#print axioms LCC24.lagK_cont
#print axioms LCC24.slope_out_cont
#print axioms LCC24.inv_sq_tail
#print axioms LCC24.tail_deriv
#print axioms LCC24.slope_out_integrable
#print axioms LCC24.lagK_integrable
#print axioms LCC24.tail_lag
#print axioms LCC24.outside_form
#print axioms LCC24.outer_deriv
#print axioms LCC24.outer_outside
#print axioms LCC24.root_far
#print axioms LCC24.root_far_rate
#print axioms LCC24.lag_far
#print axioms LCC24.rate_falls_off
#print axioms LCC24.lag_under_light
#print axioms LCC24.finite_clock_time
#print axioms LCC24.same_lag
#print axioms LCC24.flat_under_light
