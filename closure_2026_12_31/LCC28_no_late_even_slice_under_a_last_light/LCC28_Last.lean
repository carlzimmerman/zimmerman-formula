import LCC28_Slope

/-!
# LCC28, part 8: beyond its last lean a ray sees a steady frame

A shorter way than part 6, with fewer hypotheses, and with a bound that is the same for all slices. Go out along a ray from r to the last
place `a` where `ga ≥ 2` (to r itself if there is none). There `q` is nil, so it is no higher than at r, and that is all T1 needs. Beyond `a`
the slice leans little all the way, so `u` falls at a rate of at least 1/10 for ever. It passes nil once at most, and at each place it is at
least a tenth of the distance from there. So the unsteadiness beyond `a` adds up to at most `28 C / r^(1/6)`.
Not used here: that `u` is near `f - r` (second line of H5), and that `u` does not rise near the last light (H7).
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ENNReal

namespace LCC28

noncomputable section

variable {Z : Zone} {S : Slice}

/-- **the last lean:** beyond `a` the slice leans little, and at `a` the number `q` is no higher than at `r` -/
theorem last_lean (h2 : H2 Z S) (h3 : H3 Z S) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : Z.R1 < r) :
    ∃ a, r ≤ a ∧ q S (a • w) ≤ q S (r • w) ∧ ∀ s, a < s → S.ga (s • w) < 2 := by
  set D : Set ℝ := {s ∈ Ici r | ray S.ga w s ∈ Ici 2} with hD
  have hc : ContinuousOn (ray S.ga w) (Ici r) := fun s hs =>
    (h3.ga_slope w hw s (hr.trans_le hs)).continuousAt.continuousWithinAt
  have hcl : IsClosed D := hc.preimage_isClosed_of_isClosed isClosed_Ici isClosed_Ici
  obtain ⟨b, hb⟩ := eventually_atTop.mp ((ray_tendsto h3.ga_far hw).eventually (gt_mem_nhds one_lt_two))
  have hbb : BddAbove D := ⟨b, fun s hs => by
    by_contra h
    exact absurd (hb s (not_le.mp h).le) (not_lt.mpr hs.2)⟩
  rcases D.eq_empty_or_nonempty with he | hn
  · refine ⟨r, le_rfl, le_rfl, fun s hs => ?_⟩
    by_contra h
    have h9 : s ∈ D := ⟨le_of_lt hs, not_lt.mp h⟩
    rw [he] at h9; exact h9
  · have hm := hcl.csSup_mem hn hbb
    refine ⟨sSup D, hm.1, ?_, fun s hs => ?_⟩
    · have h10 : 2 ≤ S.ga (sSup D • w) := hm.2
      have h9 : q S (sSup D • w) = 0 := by rw [q, phi_above h10, zero_mul]
      rw [h9]; exact (q_range h2 h3 (ray_mem Z.R1_pos.le hw hr)).1
    · by_contra h
      exact absurd (le_csSup hbb (show s ∈ D from ⟨le_trans hm.1 hs.le, not_lt.mp h⟩)) (not_le.mpr hs)

/-- **a number that falls at a rate of at least 1/10 for ever passes nil once at most:** it is at least a tenth of the distance from there -/
theorem passes_once {U : ℝ → ℝ} {a : ℝ} (hd : ∀ s, a ≤ s → DifferentiableAt ℝ U s) (hf : ∀ s, a < s → deriv U s ≤ -(1 / 10)) :
    ∃ z, a ≤ z ∧ ∀ s, a < s → |s - z| / 10 ≤ |U s| := by
  have fall : ∀ s t, a ≤ s → s ≤ t → U t ≤ U s - (t - s) / 10 := fun s t hs hst => by
    have h1 := (convex_Icc s t).image_sub_le_mul_sub_of_deriv_le (f := U) (C := -(1 / 10))
      (fun x hx => (hd x (hs.trans hx.1)).continuousAt.continuousWithinAt)
      (fun x hx => (hd x (hs.trans (interior_subset hx).1)).differentiableWithinAt)
      (fun x hx => by rw [interior_Icc] at hx; exact hf x (hs.trans_lt hx.1)) s (left_mem_Icc.mpr hst) t (right_mem_Icc.mpr hst) hst
    linarith
  rcases le_or_gt (U a) 0 with h | h
  · refine ⟨a, le_rfl, fun s hs => ?_⟩
    have h1 := fall a s le_rfl hs.le
    rw [abs_of_pos (by linarith)]
    have h2 := neg_abs_le (U s)
    linarith
  · have hab : a ≤ a + 10 * U a := by linarith
    have h1 := fall a (a + 10 * U a) le_rfl hab
    obtain ⟨z, hz, hz0⟩ := intermediate_value_Icc' hab (fun s hs => (hd s hs.1).continuousAt.continuousWithinAt)
      (show (0 : ℝ) ∈ Icc (U (a + 10 * U a)) (U a) from ⟨by linarith, h.le⟩)
    refine ⟨z, hz.1, fun s hs => ?_⟩
    rcases le_total s z with hsz | hsz
    · have h2 := fall s z hs.le hsz
      have h3 := le_abs_self (U s)
      rw [abs_of_nonpos (by linarith)]; linarith
    · have h2 := fall z s hz.1 hsz
      have h3 := neg_abs_le (U s)
      rw [abs_of_nonneg (by linarith)]; linarith

/-- the slope of `1/√X` -/
theorem root_slope {X : ℝ → ℝ} {x' s c : ℝ} (hX : HasDerivAt X x' s) (h : 0 < X s) :
    HasDerivAt (fun s => c / √(X s)) (-(c * x') / (2 * (X s * √(X s)))) s := by
  have hq := Real.sqrt_pos.mpr h
  refine ((hX.sqrt h.ne').fun_inv hq.ne' |>.const_mul c).congr_deriv ?_ |>.congr_of_eventuallyEq (Eventually.of_forall fun y => ?_)
  · rw [Real.sq_sqrt h.le]; field_simp
  · simp only [div_eq_mul_inv]

/-- **the sum of `c (1 + |s - z|/10)^(-3/2)`** beyond a place before `z` is at most `40 c` -/
theorem weight_sum {a z c : ℝ} (haz : a ≤ z) (hc : 0 ≤ c) :
    ∫⁻ s in Ioi a, ENNReal.ofReal (c / ((1 + |s - z| / 10) * √(1 + |s - z| / 10))) ≤ ENNReal.ofReal (40 * c) := by
  rw [← Ioc_union_Ioi_eq_Ioi haz, show 40 * c = 20 * c + 20 * c by ring, ENNReal.ofReal_add (by positivity) (by positivity)]
  refine (lintegral_union_le _ _ _).trans (add_le_add ?_ ?_)
  · have h1 := sum_slope_between (F := fun s => 20 * c / √(1 + (z - s) / 10))
      (g := fun s => c / ((1 + (z - s) / 10) * √(1 + (z - s) / 10))) haz (fun s hs => ?_) (fun s hs => ?_) (fun s hs => ?_)
    · rw [setLIntegral_congr Ioo_ae_eq_Ioc.symm]
      have h2 : ∫⁻ s in Ioo a z, ENNReal.ofReal (c / ((1 + |s - z| / 10) * √(1 + |s - z| / 10)))
          = ∫⁻ s in Ioo a z, ENNReal.ofReal (c / ((1 + (z - s) / 10) * √(1 + (z - s) / 10))) :=
        setLIntegral_congr_fun measurableSet_Ioo fun s hs => by
          have : |s - z| = z - s := by rw [abs_of_neg (by linarith [hs.2])]; ring
          simp only [this]
      rw [h2, h1]
      refine ENNReal.ofReal_le_ofReal ?_
      have h3 : 0 ≤ 20 * c / √(1 + (z - a) / 10) := by positivity
      simp only [sub_self, zero_div, add_zero, Real.sqrt_one, div_one]; linarith
    · have hX : HasDerivAt (fun s => 1 + (z - s) / 10) (-1 / 10) s := by
        simpa using (((hasDerivAt_id s).const_sub z).div_const 10).const_add 1
      have hp : 0 < 1 + (z - s) / 10 := by linarith [hs.2]
      exact (root_slope (c := 20 * c) hX hp).continuousAt.continuousWithinAt
    · have hX : HasDerivAt (fun s => 1 + (z - s) / 10) (-1 / 10) s := by
        simpa using (((hasDerivAt_id s).const_sub z).div_const 10).const_add 1
      have hp : 0 < 1 + (z - s) / 10 := by linarith [hs.2]
      refine (root_slope (c := 20 * c) hX hp).congr_deriv ?_
      generalize (1 + (z - s) / 10) * √(1 + (z - s) / 10) = P
      ring
    · have hp : 0 < 1 + (z - s) / 10 := by linarith [hs.2]
      positivity
  · have h1 := sum_slope (F := fun s => -(20 * c / √(1 + (s - z) / 10)))
      (g := fun s => c / ((1 + (s - z) / 10) * √(1 + (s - z) / 10))) (a := z) (M := 0) (fun s hs => ?_) (fun s hs => ?_) ?_
    · have h2 : ∫⁻ s in Ioi z, ENNReal.ofReal (c / ((1 + |s - z| / 10) * √(1 + |s - z| / 10)))
          = ∫⁻ s in Ioi z, ENNReal.ofReal (c / ((1 + (s - z) / 10) * √(1 + (s - z) / 10))) :=
        setLIntegral_congr_fun measurableSet_Ioi fun s hs => by
          have : |s - z| = s - z := abs_of_pos (sub_pos.mpr hs)
          simp only [this]
      rw [h2, h1]
      refine ENNReal.ofReal_le_ofReal (le_of_eq ?_)
      simp only [sub_self, zero_div, add_zero, Real.sqrt_one, div_one]; ring
    · have hX : HasDerivAt (fun s => 1 + (s - z) / 10) (1 / 10) s := by
        simpa using (((hasDerivAt_id s).sub_const z).div_const 10).const_add 1
      have hp : 0 < 1 + (s - z) / 10 := by have : z ≤ s := hs; linarith
      refine (root_slope (c := 20 * c) hX hp).neg.congr_deriv ?_
      generalize (1 + (s - z) / 10) * √(1 + (s - z) / 10) = P
      ring
    · have hp : 0 < 1 + (s - z) / 10 := by have : z < s := hs; linarith
      positivity
    · have h3 : Tendsto (fun s : ℝ => √(1 + (s - z) / 10)) atTop atTop :=
        Real.tendsto_sqrt_atTop.comp (tendsto_atTop_add_const_left _ _ ((tendsto_atTop_add_const_right _ (-z) tendsto_id).atTop_div_const (by norm_num)))
      have h4 := (h3.const_div_atTop (20 * c)).neg
      rwa [neg_zero] at h4

/-- three powers: `p q² ≤ (b² p³ + 2 q³/b)/3` -/
theorem three_powers {p q b : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q) (hb : 0 < b) : p * q ^ 2 ≤ b ^ 2 / 3 * p ^ 3 + 2 / (3 * b) * q ^ 3 := by
  have h : b ^ 2 / 3 * p ^ 3 + 2 / (3 * b) * q ^ 3 - p * q ^ 2 = (b * p - q) ^ 2 * (b * p + 2 * q) / (3 * b) := by field_simp; ring
  have h1 : 0 ≤ (b * p - q) ^ 2 * (b * p + 2 * q) / (3 * b) := by positivity
  linarith

/-- **beyond the last lean the unsteadiness adds up to little,** for every slice, whatever its far time -/
theorem settles_last (h2 : H2 Z S) (h3 : H3 Z S) (h4 : H4' Z S) (h5 : H5' Z S) {r0 : ℝ} (hr0 : Z.R1 < r0)
    (ho : ∀ s, r0 ≤ s → Z.om s ≤ 1 / 100) : Settles S r0 (28 * Z.C / r0 ^ (1 / 6 : ℝ)) := by
  intro w r hr
  have hw := dir_norm w
  have hC := Z.C_pos
  have hr00 : 0 < r0 := Z.R1_pos.trans hr0
  obtain ⟨a, hra, hqa, hga⟩ := last_lean h2 h3 hw (hr0.trans_le hr)
  have har : r0 ≤ a := hr.trans hra
  have ha1 : Z.R1 < a := hr0.trans_le har
  have ha0 : 0 < a := hr00.trans_le har
  obtain ⟨z, hz, hU⟩ := passes_once (U := ray S.u w) (a := a) (fun s hs => h5.u_slope w hw s (ha1.trans_le hs))
    (fun s hs => u_falls h3 h4 h5 hw (ha1.trans hs) (ho s (har.trans (le_of_lt hs))) (hga s hs))
  set b := r0 ^ (1 / 6 : ℝ) with hbdef
  have hb : 0 < b := Real.rpow_pos_of_pos hr00 _
  have hb6 : b ^ 6 = r0 := by
    rw [hbdef, ← Real.rpow_natCast, ← Real.rpow_mul hr00.le]; norm_num
  have hb3 : √r0 = b ^ 3 := by rw [← hb6, show b ^ 6 = (b ^ 3) ^ 2 by ring, Real.sqrt_sq (by positivity)]
  refine ⟨a, hra, hqa, fun s => ENNReal.ofReal (Z.C * b ^ 2 / 3 / (s * √s))
    + ENNReal.ofReal (2 * Z.C / (3 * b) / ((1 + |s - z| / 10) * √(1 + |s - z| / 10))), ?_, fun s hs => ?_, ?_⟩
  · exact Measurable.aemeasurable (by fun_prop)
  · have hs1 : Z.R1 < s := ha1.trans hs
    have hs0 : 0 < s := ha0.trans hs
    have hqs := Real.sqrt_pos.mpr hs0
    have hN := h5.steady _ (ray_mem Z.R1_pos.le hw hs1) (hga s hs)
    rw [ray_norm hw hs0.le, pow_half hs0] at hN
    beta_reduce
    rw [leanN, ite_eq_left (hga s hs), ← ENNReal.ofReal_add (by positivity) (by positivity)]
    refine ENNReal.ofReal_le_ofReal (hN.trans ?_)
    have hX : 0 < 1 + |s - z| / 10 := by positivity
    have hY := Real.sqrt_pos.mpr hX
    have hY2 := Real.sq_sqrt hX.le
    have hs2 := Real.sq_sqrt hs0.le
    have h6 : 1 + |s - z| / 10 ≤ 1 + |S.u (s • (w : Space))| := by have := hU s hs; rw [ray] at this; linarith
    have h7 := three_powers (p := (√s)⁻¹) (q := (√(1 + |s - z| / 10))⁻¹) (by positivity) (by positivity) hb
    have e1 : ((√(1 + |s - z| / 10))⁻¹) ^ 2 = (1 + |s - z| / 10)⁻¹ := by rw [inv_pow, hY2]
    have e2 : ((√(1 + |s - z| / 10))⁻¹) ^ 3 = ((1 + |s - z| / 10) * √(1 + |s - z| / 10))⁻¹ := by
      rw [pow_succ, e1, mul_inv]
    have e3 : ((√s)⁻¹) ^ 3 = (s * √s)⁻¹ := by rw [pow_succ, inv_pow, hs2, mul_inv]
    rw [e1, e2, e3] at h7
    calc Z.C * (√s)⁻¹ / (1 + |S.u (s • (w : Space))|) ≤ Z.C * (√s)⁻¹ / (1 + |s - z| / 10) := by gcongr
      _ = Z.C * ((√s)⁻¹ * (1 + |s - z| / 10)⁻¹) := by rw [div_eq_mul_inv]; ring
      _ ≤ Z.C * (b ^ 2 / 3 * (s * √s)⁻¹ + 2 / (3 * b) * ((1 + |s - z| / 10) * √(1 + |s - z| / 10))⁻¹) := by gcongr
      _ = _ := by rw [div_eq_mul_inv _ (s * √s), div_eq_mul_inv _ ((1 + |s - z| / 10) * _)]; ring
  · rw [lintegral_add_left (by fun_prop), sum_three_half ha0 (by positivity)]
    have h8 : √r0 ≤ √a := Real.sqrt_le_sqrt har
    rw [hb3] at h8
    calc _ ≤ ENNReal.ofReal (2 * (Z.C * b ^ 2 / 3) / b ^ 3) + ENNReal.ofReal (40 * (2 * Z.C / (3 * b))) := by
          refine add_le_add (ENNReal.ofReal_le_ofReal ?_) (weight_sum hz (by positivity))
          gcongr
      _ = ENNReal.ofReal (82 / 3 * (Z.C / b)) := by
          rw [← ENNReal.ofReal_add (by positivity) (by positivity)]; congr 1; field_simp; norm_num
      _ ≤ _ := by
          refine ENNReal.ofReal_le_ofReal ?_
          have h9 : 0 ≤ Z.C / b := by positivity
          calc 82 / 3 * (Z.C / b) ≤ 28 * (Z.C / b) := by gcongr; norm_num
            _ = _ := by ring

end

end LCC28
