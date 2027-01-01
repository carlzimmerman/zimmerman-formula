import LCC24_Static

/-!
# LCC24, beyond the brief: what a pull does to the volume, in every static round space-time

The volume of the round slice t = f(r) is 4 pi Int r^2 sqrt(beta^2 - alpha^2 f'^2) dr. If the centre pulls on an even slice with the number C,
then lifting the slice by eta around the centre changes its volume by 4 pi C eta at first order. So an even slice on which the centre pulls
is never the largest with its far end given; the slice without pull is.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff

namespace LCC24

noncomputable section

/-- the volume of the round slice t = f(r) for each dr, divided by 4 pi -/
def volS (α β f : ℝ → ℝ) (r : ℝ) : ℝ := r ^ 2 * √(β r ^ 2 - α r ^ 2 * deriv f r ^ 2)

/-- what the volume gains, for each unit of lift, where the slope changes by w -/
def gainS (α β : ℝ → ℝ) (r v w : ℝ) : ℝ := -(r ^ 2 * (α r ^ 2 * v / √(β r ^ 2 - α r ^ 2 * v ^ 2)) * w)

theorem under_root {a b v : ℝ} (ha : 0 < a) (h : a * |v| < b) : 0 < b ^ 2 - a ^ 2 * v ^ 2 := by
  have h1 := abs_nonneg v
  have h2 := sq_abs v
  nlinarith [mul_nonneg ha.le h1]

theorem volS_along {α β : ℝ → ℝ} {r v w η : ℝ} (ha : 0 < α r) (h : α r * |v + η * w| < β r) :
    HasDerivAt (fun η => r ^ 2 * √(β r ^ 2 - α r ^ 2 * (v + η * w) ^ 2)) (gainS α β r (v + η * w) w) η := by
  have h0 := under_root ha h
  have h1 : HasDerivAt (fun η => v + η * w) w η := by simpa using ((hasDerivAt_id η).mul_const w).const_add v
  refine ((((h1.fun_pow 2).const_mul (α r ^ 2)).const_sub (β r ^ 2)).sqrt h0.ne' |>.const_mul (r ^ 2)).congr_deriv ?_
  have := Real.sqrt_pos.mpr h0
  rw [gainS]; field_simp; push_cast; ring

/-- the pull, seen from the volume -/
theorem pullS_gain {α β f : ℝ → ℝ} {r : ℝ} (ha : 0 < α r) (hb : 0 < β r) (hs : α r * |deriv f r| < β r) (w : ℝ) :
    gainS α β r (deriv f r) w = -(pullS α β f r * w) := by
  have h0 := under_root ha hs
  have h1 := Real.sqrt_pos.mpr h0
  have e : √(1 / α r ^ 2 - deriv f r ^ 2 / β r ^ 2) = √(β r ^ 2 - α r ^ 2 * deriv f r ^ 2) / (α r * β r) := by
    rw [show 1 / α r ^ 2 - deriv f r ^ 2 / β r ^ 2 = (β r ^ 2 - α r ^ 2 * deriv f r ^ 2) / (α r * β r) ^ 2 by field_simp,
      Real.sqrt_div h0.le, Real.sqrt_sq (by positivity)]
  rw [gainS, pullS, normalS, e]; field_simp

section

variable {α β : ℝ → ℝ} (h : Static α β)
include h

theorem volS_meas (g : ℝ → ℝ) : AEStronglyMeasurable (volS α β g) (volume.restrict (Ioi 0)) := by
  have ha : AEMeasurable α (volume.restrict (Ioi 0)) := h.clock_cont.aemeasurable measurableSet_Ioi
  have hb : AEMeasurable β (volume.restrict (Ioi 0)) := h.length_cont.aemeasurable measurableSet_Ioi
  have hd : AEMeasurable (deriv g) (volume.restrict (Ioi 0)) := (measurable_deriv g).aemeasurable
  exact ((measurable_id.pow_const 2).aemeasurable.mul
    (((hb.pow_const 2).sub ((ha.pow_const 2).mul (hd.pow_const 2))).sqrt)).aestronglyMeasurable

/-- **First order, static round space-times.** f: an even slice on which the centre pulls with the number C. phi: smooth, of bounded reach,
constant around the centre. For small eta the lifted slice f + eta phi still runs slower than light, and its volume over 4 pi has grown by
C phi(0) eta at first order. -/
theorem static_lift_rate {f : ℝ → ℝ} (e : StaticEven α β f) {C : ℝ} (hC : ∀ r, 0 < r → pullS α β f r = C) {φ : ℝ → ℝ}
    (h1 : ContDiff ℝ ∞ φ) (h2 : HasCompactSupport φ) (h3 : φ =ᶠ[𝓝 0] fun _ => φ 0) :
    (∃ δ : ℝ, 0 < δ ∧ ∀ η : ℝ, |η| < δ → ∀ r, 0 < r → DifferentiableAt ℝ (fun r => f r + η * φ r) r ∧
        α r * |deriv (fun r => f r + η * φ r) r| < β r) ∧
      HasDerivAt (fun η : ℝ => ∫ r in Ioi (0 : ℝ), (volS α β (fun r => f r + η * φ r) r - volS α β f r)) (C * φ 0) 0 := by
  have hφd : Differentiable ℝ φ := h1.differentiable (by simp)
  have hφ' : Continuous (deriv φ) := h1.continuous_deriv (by simp)
  have hform : ∀ r, 0 < r → deriv f r = slopeS α β C r := fun r hr => (pullS_eq_iff h hr (e.space r hr)).mp (hC r hr)
  have h0 : (0 : ℝ) ∉ tsupport (deriv φ) := by
    refine notMem_tsupport_iff_eventuallyEq.mpr ?_
    filter_upwards [h3.eventuallyEq_nhds] with y hy
    rw [hy.deriv_eq, deriv_const]; rfl
  set K := tsupport (deriv φ) ∩ Ici 0 with hK
  have hKc : IsCompact K := h2.deriv.inter_right isClosed_Ici
  have hK0 : K ⊆ Ioi 0 := fun r hr => by
    rcases (mem_Ici.mp hr.2).eq_or_lt with h4 | h4
    · exact absurd (by rw [h4]; exact hr.1) h0
    · exact h4
  have hout : ∀ r, 0 < r → r ∉ K → deriv φ r = 0 := fun r hr hn =>
    image_eq_zero_of_notMem_tsupport fun h4 => hn ⟨h4, hr.le⟩
  have hb0 : ∀ r ∈ K, β r ≠ 0 := fun r hr => (h.length r (hK0 hr)).ne'
  obtain ⟨m, hm0, hm1, hm⟩ : ∃ m : ℝ, 0 ≤ m ∧ m < 1 ∧ ∀ r ∈ K, α r * |deriv f r| ≤ m * β r := by
    rcases K.eq_empty_or_nonempty with h4 | h4
    · exact ⟨0, le_rfl, one_pos, fun r hr => absurd hr (by rw [h4]; exact notMem_empty r)⟩
    · have hcont : ContinuousOn (fun r => α r * |slopeS α β C r| / β r) K :=
        (((h.clock_cont.mul (slopeS_cont h C).abs).mono hK0).div (h.length_cont.mono hK0) hb0)
      obtain ⟨r, hr, hmax⟩ := hKc.exists_isMaxOn h4 hcont
      have hr0 := hK0 hr
      refine ⟨α r * |slopeS α β C r| / β r, ?_, ?_, fun s hs => ?_⟩
      · have := h.clock r hr0; have := h.length r hr0; positivity
      · rw [div_lt_one (h.length r hr0)]; exact slopeS_space h C hr0
      · have h5 : α s * |slopeS α β C s| / β s ≤ α r * |slopeS α β C r| / β r := hmax hs
        rw [hform s (hK0 hs)]
        exact (div_le_iff₀ (h.length s (hK0 hs))).mp h5
  obtain ⟨L, hL⟩ := hKc.exists_bound_of_continuousOn (f := fun r => α r * deriv φ r / β r)
    (((h.clock_cont.mono hK0).mul hφ'.continuousOn).div (h.length_cont.mono hK0) hb0)
  obtain ⟨B, hB⟩ := hKc.exists_bound_of_continuousOn (f := fun r => r ^ 2 * α r * deriv φ r)
    (((continuousOn_pow 2).mul (h.clock_cont.mono hK0)).mul hφ'.continuousOn)
  set L' := max L 0 with hL'
  have hL0 : 0 ≤ L' := le_max_right _ _
  have hLb : ∀ r ∈ K, α r * |deriv φ r| ≤ L' * β r := fun r hr => by
    have ha := h.clock r (hK0 hr)
    have hb := h.length r (hK0 hr)
    have h5 := hL r hr
    rw [Real.norm_eq_abs, abs_div, abs_mul, abs_of_pos ha, abs_of_pos hb, div_le_iff₀ hb] at h5
    exact h5.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) hb.le)
  have hm2 : 0 < 1 - m := by linarith
  set δ := (1 - m) / (2 * (L' + 1)) with hδ
  have hδ0 : 0 < δ := by positivity
  have hm'1 : (1 + m) / 2 < 1 := by linarith
  have hm'0 : 0 ≤ (1 + m) / 2 := by linarith
  have hsmall : ∀ η : ℝ, |η| < δ → ∀ r ∈ K, α r * |deriv f r + η * deriv φ r| ≤ (1 + m) / 2 * β r := fun η hη r hr => by
    have ha := h.clock r (hK0 hr)
    have hb := h.length r (hK0 hr)
    have h5 : |η| * L' ≤ (1 - m) / 2 := by
      have h6 : |η| * L' ≤ δ * (L' + 1) := mul_le_mul hη.le (by linarith) hL0 hδ0.le
      have h7 : δ * (L' + 1) = (1 - m) / 2 := by rw [hδ]; field_simp
      linarith
    have h6 : α r * |deriv f r + η * deriv φ r| ≤ α r * |deriv f r| + |η| * (α r * |deriv φ r|) := by
      have := abs_add_le (deriv f r) (η * deriv φ r)
      rw [abs_mul] at this
      nlinarith
    have h7 := mul_le_mul_of_nonneg_left (hLb r hr) (abs_nonneg η)
    have h8 := mul_le_mul_of_nonneg_right h5 hb.le
    have h9 := hm r hr
    nlinarith
  have hder : ∀ (η r : ℝ), 0 < r → HasDerivAt (fun r => f r + η * φ r) (deriv f r + η * deriv φ r) r := fun η r hr =>
    (e.diff r hr).hasDerivAt.fun_add ((hφd r).hasDerivAt.const_mul η)
  have hspace : ∀ η : ℝ, |η| < δ → ∀ r, 0 < r → α r * |deriv f r + η * deriv φ r| < β r := fun η hη r hr => by
    by_cases hrK : r ∈ K
    · refine (hsmall η hη r hrK).trans_lt ?_
      have hb := h.length r hr
      nlinarith
    · rw [hout r hr hrK, mul_zero, add_zero]; exact e.space r hr
  refine ⟨⟨δ, hδ0, fun η hη r hr => ⟨(hder η r hr).differentiableAt, by rw [(hder η r hr).deriv]; exact hspace η hη r hr⟩⟩, ?_⟩
  have h4 := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict (Ioi (0 : ℝ))) (𝕜 := ℝ) (x₀ := (0 : ℝ))
    (F := fun η r => volS α β (fun r => f r + η * φ r) r - volS α β f r)
    (F' := fun η r => gainS α β r (deriv f r + η * deriv φ r) (deriv φ r)) (s := ball 0 δ)
    (bound := K.indicator fun _ => (√(1 - ((1 + m) / 2) ^ 2))⁻¹ * B) (ball_mem_nhds _ hδ0)
    (Eventually.of_forall fun η => (volS_meas h _).sub (volS_meas h _)) ?_ ?_ ?_ ?_ ?_
  · refine h4.2.congr_deriv ?_
    have h5 : ∫ r in Ioi (0 : ℝ), gainS α β r (deriv f r + 0 * deriv φ r) (deriv φ r) = -∫ r in Ioi (0 : ℝ), pullS α β f r * deriv φ r := by
      rw [← integral_neg]
      refine setIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
      have hr0 : (0 : ℝ) < r := hr
      simp only [zero_mul, add_zero]
      exact pullS_gain (h.clock r hr0) (h.length r hr0) (e.space r hr0) _
    rw [h5, static_tested hC h1 h2]; ring
  · refine (integrable_zero ℝ ℝ _).congr (ae_of_all _ fun r => ?_)
    change (0 : ℝ) = volS α β (fun r => f r + 0 * φ r) r - volS α β f r
    simp only [zero_mul, add_zero, sub_self]
  · have h5 : Continuous fun r => -(C * deriv φ r) := by fun_prop
    refine h5.aestronglyMeasurable.congr ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
    have hr0 : (0 : ℝ) < r := hr
    rw [zero_mul, add_zero, pullS_gain (h.clock r hr0) (h.length r hr0) (e.space r hr0), hC r hr0]
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr η hη
    have hr0 : (0 : ℝ) < r := hr
    rw [mem_ball_zero_iff, Real.norm_eq_abs] at hη
    by_cases hrK : r ∈ K
    · rw [indicator_of_mem hrK]
      have ha := h.clock r hr0
      have hb := h.length r hr0
      set v := deriv f r + η * deriv φ r with hv
      have h6 := hsmall η hη r hrK
      have h7 : 0 < 1 - ((1 + m) / 2) ^ 2 := by nlinarith
      have h8 : β r * √(1 - ((1 + m) / 2) ^ 2) ≤ √(β r ^ 2 - α r ^ 2 * v ^ 2) := by
        refine Real.le_sqrt_of_sq_le ?_
        rw [mul_pow, Real.sq_sqrt h7.le]
        have h9 := pow_le_pow_left₀ (mul_nonneg ha.le (abs_nonneg v)) h6 2
        rw [mul_pow, mul_pow, sq_abs] at h9
        nlinarith
      have h9 := Real.sqrt_pos.mpr h7
      have h10 : 0 < √(β r ^ 2 - α r ^ 2 * v ^ 2) := lt_of_lt_of_le (by positivity) h8
      have h11 := hB r hrK
      rw [Real.norm_eq_abs, abs_mul, abs_of_pos (by positivity : 0 < r ^ 2 * α r)] at h11
      rw [gainS, norm_neg, Real.norm_eq_abs, abs_mul, abs_mul, abs_of_pos (by positivity : (0 : ℝ) < r ^ 2), abs_div, abs_mul,
        abs_of_pos (by positivity : 0 < α r ^ 2), abs_of_pos h10]
      have h12 : α r * |v| / √(β r ^ 2 - α r ^ 2 * v ^ 2) ≤ (√(1 - ((1 + m) / 2) ^ 2))⁻¹ := by
        rw [div_le_iff₀ h10, inv_mul_eq_div, le_div_iff₀ h9]
        have h13 := (hspace η hη r hr0).le
        calc α r * |v| * √(1 - ((1 + m) / 2) ^ 2) ≤ β r * √(1 - ((1 + m) / 2) ^ 2) := mul_le_mul_of_nonneg_right h13 h9.le
          _ ≤ _ := h8
      calc r ^ 2 * (α r ^ 2 * |v| / √(β r ^ 2 - α r ^ 2 * v ^ 2)) * |deriv φ r|
          = α r * |v| / √(β r ^ 2 - α r ^ 2 * v ^ 2) * (r ^ 2 * α r * |deriv φ r|) := by ring
        _ ≤ _ := mul_le_mul h12 h11 (by positivity) (by positivity)
    · rw [indicator_of_notMem hrK, hout r hr0 hrK, gainS, mul_zero, neg_zero, norm_zero]
  · exact ((integrable_indicator_iff hKc.measurableSet).mpr (integrableOn_const hKc.measure_lt_top.ne)).restrict
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr η hη
    have hr0 : (0 : ℝ) < r := hr
    rw [mem_ball_zero_iff, Real.norm_eq_abs] at hη
    have h5 : ∀ η, volS α β (fun r => f r + η * φ r) r = r ^ 2 * √(β r ^ 2 - α r ^ 2 * (deriv f r + η * deriv φ r) ^ 2) := fun η => by
      rw [volS, (hder η r hr0).deriv]
    simp only [h5]
    exact (volS_along (h.clock r hr0) (hspace η hη r hr0)).sub_const _

/-- **An even slice on which the centre pulls is never the largest**, in every static round space-time: a small lift around the centre (a small
lowering if the pull is negative) gives a slice, the same far away, with more volume. -/
theorem static_pulled_not_largest {f : ℝ → ℝ} (e : StaticEven α β f) {C : ℝ} (hC : ∀ r, 0 < r → pullS α β f r = C) (hne : C ≠ 0) :
    ∃ (η : ℝ) (φ : ℝ → ℝ), 0 < η * C ∧ ContDiff ℝ ∞ φ ∧ HasCompactSupport φ ∧ φ =ᶠ[𝓝 0] (fun _ => 1) ∧
      (∀ r, 0 < r → DifferentiableAt ℝ (fun r => f r + η * φ r) r ∧ α r * |deriv (fun r => f r + η * φ r) r| < β r) ∧
      0 < ∫ r in Ioi (0 : ℝ), (volS α β (fun r => f r + η * φ r) r - volS α β f r) := by
  let b : ContDiffBump (0 : ℝ) := ⟨1, 2, one_pos, one_lt_two⟩
  have h6 : b 0 = 1 := b.eventuallyEq_one.eq_of_nhds
  obtain ⟨⟨δ, hδ, hl⟩, hd⟩ := static_lift_rate h e hC (φ := b) b.contDiff b.hasCompactSupport (by rw [h6]; exact b.eventuallyEq_one)
  rw [h6, mul_one] at hd
  have h9 := hasDerivAt_iff_tendsto_slope_zero.mp hd
  simp only [zero_add, zero_mul, add_zero, sub_self, integral_zero, sub_zero, smul_eq_mul] at h9
  have h11 := (h9.mul_const C).eventually (lt_mem_nhds (mul_self_pos.mpr hne))
  have h12 : Tendsto (fun s : ℝ => s * C) (𝓝[>] 0) (𝓝[≠] 0) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
    · have : Tendsto (fun s : ℝ => s * C) (𝓝 0) (𝓝 (0 * C)) := tendsto_id.mul_const _
      rw [zero_mul] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with s hs using mul_ne_zero (ne_of_gt hs) hne
  have h13 : ∀ᶠ t in 𝓝[≠] (0 : ℝ), |t| < δ := by
    filter_upwards [nhdsWithin_le_nhds (ball_mem_nhds (0 : ℝ) hδ)] with t ht
    rwa [mem_ball_zero_iff, Real.norm_eq_abs] at ht
  obtain ⟨s, ⟨hs1, hs2⟩, hs0⟩ := ((h12.eventually (h11.and h13)).and self_mem_nhdsWithin).exists
  have hs : (0 : ℝ) < s := hs0
  refine ⟨s * C, b, ?_, b.contDiff, b.hasCompactSupport, b.eventuallyEq_one, hl _ hs2, ?_⟩
  · rw [mul_assoc]; exact mul_pos hs (mul_self_pos.mpr hne)
  · have h14 : (s * C)⁻¹ * (∫ r in Ioi (0 : ℝ), (volS α β (fun r => f r + s * C * b r) r - volS α β f r)) * C
        = (∫ r in Ioi (0 : ℝ), (volS α β (fun r => f r + s * C * b r) r - volS α β f r)) / s := by field_simp
    rw [h14] at hs1
    exact (div_pos_iff_of_pos_right hs).mp hs1

/-- and the slice without pull is the largest: at each r no slice has more volume, and as much only where it does not slope -/
theorem static_rest_largest (T : ℝ) {g : ℝ → ℝ} {r : ℝ} (hr : 0 < r) (hg : α r * |deriv g r| ≤ β r) :
    volS α β g r ≤ volS α β (fun _ => T) r ∧ (volS α β g r = volS α β (fun _ => T) r ↔ deriv g r = 0) := by
  have ha := h.clock r hr
  have hb := h.length r hr
  have h1 : 0 ≤ β r ^ 2 - α r ^ 2 * deriv g r ^ 2 := by
    have h2 := pow_le_pow_left₀ (mul_nonneg ha.le (abs_nonneg _)) hg 2
    rw [mul_pow, sq_abs] at h2
    linarith
  have h2 : volS α β (fun _ => T) r = r ^ 2 * β r := by rw [volS, deriv_const]; simp [Real.sqrt_sq hb.le]
  have h3 : √(β r ^ 2 - α r ^ 2 * deriv g r ^ 2) ≤ β r := by
    rw [Real.sqrt_le_left hb.le]; nlinarith [mul_nonneg (sq_nonneg (α r)) (sq_nonneg (deriv g r))]
  rw [h2, volS]
  refine ⟨mul_le_mul_of_nonneg_left h3 (by positivity), fun h4 => ?_, fun h4 => ?_⟩
  · have h5 : √(β r ^ 2 - α r ^ 2 * deriv g r ^ 2) = β r := mul_left_cancel₀ (by positivity) h4
    have h6 := Real.sq_sqrt h1
    rw [h5] at h6
    have h7 : α r ^ 2 * deriv g r ^ 2 = 0 := by linarith
    rcases mul_eq_zero.mp h7 with h8 | h8
    · exact absurd h8 (by positivity)
    · exact pow_eq_zero_iff two_ne_zero |>.mp h8
  · rw [h4]; simp [Real.sqrt_sq hb.le]

end

end

end LCC24

#print axioms LCC24.under_root
#print axioms LCC24.volS_along
#print axioms LCC24.pullS_gain
#print axioms LCC24.volS_meas
#print axioms LCC24.static_lift_rate
#print axioms LCC24.static_pulled_not_largest
#print axioms LCC24.static_rest_largest
