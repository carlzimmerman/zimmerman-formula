import LCC28_Tools

/-!
# LCC28, part 4: one number for "level", and what it costs to change it (first half of T1)

`q = phi(ga) v`, where `phi` takes the lean and is cut off at `ga = 2`. `q` is 1 far away. Where the slice leans with `ga ≥ 2` it is nil
and has no slope. Elsewhere its slope along a ray is paid for by the bending, by the slope of `v` and by the unsteadiness of the frame.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ENNReal

namespace LCC28

noncomputable section

/-- the cut-off of the lean: (2 - g)² below 2, nil from 2 on -/
def phi (g : ℝ) : ℝ := if g < 2 then (2 - g) ^ 2 else 0

/-- **one number for "level":** 1 far away, nil where the slice leans with `ga ≥ 2` -/
def q (S : Slice) (x : Space) : ℝ := phi (S.ga x) * S.v x

/-- the unsteadiness of the frame along a ray, counted only where `ga < 2` -/
def leanN (S : Slice) (w : Space) (r : ℝ) : ℝ := if S.ga (r • w) < 2 then S.N (r • w) else 0

/-- what H2 adds up over the far zone -/
def cost (S : Slice) (x : Space) : ℝ := (8 * S.nu x ^ 2 + S.ka x ^ 2 * S.v x ^ 2) * S.m x

/-- below 2 the cut-off is a square -/
theorem phi_below {g : ℝ} (h : g < 2) : phi g = (2 - g) ^ 2 := ite_eq_left h
/-- from 2 on the cut-off is nil -/
theorem phi_above {g : ℝ} (h : 2 ≤ g) : phi g = 0 := ite_eq_right h.not_gt

/-- the cut-off has a slope everywhere, also at 2; that is why it is a square -/
theorem phi_slope (g : ℝ) : HasDerivAt phi (-(2 * max (2 - g) 0)) g := by
  rcases lt_trichotomy g 2 with h | h | h
  · have h1 : HasDerivAt (fun y : ℝ => (2 - y) ^ 2) (-(2 * max (2 - g) 0)) g := by
      have := ((hasDerivAt_id g).const_sub 2).pow 2
      refine this.congr_deriv ?_
      rw [max_eq_left (by linarith)]; simp
    refine h1.congr_of_eventuallyEq ?_
    filter_upwards [gt_mem_nhds h] with y hy using phi_below hy
  · subst h
    rw [sub_self, max_self, mul_zero, neg_zero, hasDerivAt_iff_isLittleO]
    refine Asymptotics.IsBigO.trans_isLittleO ?_ (Asymptotics.isLittleO_pow_sub_sub (2 : ℝ) (m := 2) one_lt_two)
    refine Asymptotics.isBigO_of_le _ fun y => ?_
    rw [phi_above le_rfl, smul_zero, sub_zero, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs]
    rcases lt_or_ge y 2 with hy | hy
    · rw [phi_below hy, Real.norm_eq_abs, sq_abs, show (2 - y) ^ 2 = (y - 2) ^ 2 by ring]
    · rw [phi_above hy, abs_zero]; positivity
  · rw [max_eq_right (by linarith), mul_zero, neg_zero]
    refine (hasDerivAt_const g (0 : ℝ)).congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds h] with y hy using phi_above hy.le

/-- for a lean of at least 1 the cut-off lies between 0 and 1 -/
theorem phi_range {g : ℝ} (h : 1 ≤ g) : 0 ≤ phi g ∧ phi g ≤ 1 := by
  rcases lt_or_ge g 2 with hg | hg
  · rw [phi_below hg]; exact ⟨by positivity, by nlinarith⟩
  · rw [phi_above hg]; exact ⟨le_rfl, zero_le_one⟩

variable {Z : Zone} {S : Slice}

/-- **`q` lies between 0 and 1** -/
theorem q_range (h2 : H2 Z S) (h3 : H3 Z S) {x : Space} (hx : x ∈ far Z.R1) : 0 ≤ q S x ∧ q S x ≤ 1 := by
  have h := phi_range (h3.ga_ge x hx)
  have hv := h2.v_pos x hx
  exact ⟨mul_nonneg h.1 hv.le, mul_le_one₀ h.2 hv.le (h2.v_le x hx)⟩

/-- **if `q` is near 1 the slice hardly leans:** 1 - q is at least the smaller of ga - 1 and 1 -/
theorem lean_le (h2 : H2 Z S) (h3 : H3 Z S) {x : Space} (hx : x ∈ far Z.R1) : min (S.ga x - 1) 1 ≤ 1 - q S x := by
  have h1 := h3.ga_ge x hx
  have hv := h2.v_pos x hx
  have hv1 := h2.v_le x hx
  have h := phi_range h1
  have h4 : q S x ≤ phi (S.ga x) := mul_le_of_le_one_right h.1 hv1
  rcases lt_or_ge (S.ga x) 2 with hg | hg
  · refine (min_le_left _ _).trans ?_
    rw [phi_below hg] at h4
    nlinarith
  · refine (min_le_right _ _).trans ?_
    rw [phi_above hg] at h4; linarith

/-- **`q` goes to 1 far away** -/
theorem q_far (h2 : H2 Z S) (h3 : H3 Z S) : Tendsto (q S) (cocompact Space) (𝓝 1) := by
  have h1 : Tendsto (fun x => phi (S.ga x)) (cocompact Space) (𝓝 (phi 1)) :=
    (phi_slope 1).continuousAt.tendsto.comp h3.ga_far
  have h4 := h1.mul h2.v_far
  rwa [phi_below one_lt_two, show ((2 : ℝ) - 1) ^ 2 * 1 = 1 by norm_num] at h4

/-- the slope of `q` along a ray, by the product rule -/
theorem q_slope (h3 : H3 Z S) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : Z.R1 < r) :
    HasDerivAt (ray (q S) w) (-(2 * max (2 - S.ga (r • w)) 0) * deriv (ray S.ga w) r * S.v (r • w)
      + phi (S.ga (r • w)) * deriv (ray S.v w) r) r := by
  have h1 := (phi_slope (S.ga (r • w))).comp r (h3.ga_slope w hw r hr).hasDerivAt
  exact h1.mul (h3.v_slope w hw r hr).hasDerivAt

/-- **T1, the slope of `q`.** Where `ga < 2` it is at most `(1 + om) (A + 14 N)` with `A = 2 √3 ka v + nu`; where `ga ≥ 2` it is nil. -/
theorem q_rate (h2 : H2 Z S) (h3 : H3 Z S) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : Z.R1 < r) :
    (S.ga (r • w) < 2 → |deriv (ray (q S) w) r|
      ≤ (1 + Z.om r) * (2 * √3 * S.ka (r • w) * S.v (r • w) + S.nu (r • w) + 14 * S.N (r • w))) ∧
    (2 ≤ S.ga (r • w) → deriv (ray (q S) w) r = 0) := by
  have hx := ray_mem Z.R1_pos.le hw hr
  rw [(q_slope h3 hw hr).deriv]
  constructor
  · intro hg
    have h1 := h3.ga_ge _ hx
    have hv := h2.v_pos _ hx
    have hv1 := h2.v_le _ hx
    have hk := h2.ka_nonneg _ hx
    have hn := h2.nu_nonneg _ hx
    have hN := h3.N_nonneg _ hx
    have ho := Z.om_nonneg r
    have hp := phi_range h1
    have ha := h3.ga_rate w hw r hr hg
    have hb := h3.v_rate w hw r hr
    have hs : 0 ≤ √3 := Real.sqrt_nonneg 3
    rw [max_eq_left (by linarith)]
    have e1 : |-(2 * (2 - S.ga (r • w))) * deriv (ray S.ga w) r * S.v (r • w)|
        ≤ 2 * ((1 + Z.om r) * (√3 * S.ka (r • w) + 7 * S.N (r • w))) * S.v (r • w) := by
      rw [abs_mul, abs_mul, abs_neg, abs_of_pos hv, abs_of_nonneg (by linarith : 0 ≤ 2 * (2 - S.ga (r • w)))]
      refine mul_le_mul_of_nonneg_right ?_ hv.le
      exact mul_le_mul (by linarith) ha (abs_nonneg _) (by norm_num)
    have e2 : |phi (S.ga (r • w)) * deriv (ray S.v w) r| ≤ (1 + Z.om r) * S.nu (r • w) := by
      rw [abs_mul, abs_of_nonneg hp.1]
      calc phi (S.ga (r • w)) * |deriv (ray S.v w) r| ≤ 1 * |deriv (ray S.v w) r| :=
            mul_le_mul_of_nonneg_right hp.2 (abs_nonneg _)
        _ ≤ _ := by rw [one_mul]; exact hb
    have e3 : (1 + Z.om r) * (14 * S.N (r • w)) * S.v (r • w) ≤ (1 + Z.om r) * (14 * S.N (r • w)) :=
      mul_le_of_le_one_right (by positivity) hv1
    calc _ ≤ _ := abs_add_le _ _
      _ ≤ _ := add_le_add e1 e2
      _ ≤ _ := by nlinarith
  · intro hg
    rw [max_eq_right (by linarith), phi_above hg]; ring

/-- **T1, the square of `A`** is at most 24 times what H2 adds up, but for the volume factor -/
theorem A_sq (k v n : ℝ) : (2 * √3 * k * v + n) ^ 2 ≤ 24 * (8 * n ^ 2 + k ^ 2 * v ^ 2) := by
  have h := Real.sq_sqrt (show (0 : ℝ) ≤ 3 by norm_num)
  nlinarith [sq_nonneg (2 * √3 * k * v - n), sq_nonneg n, sq_nonneg (k * v)]

/-- where om ≤ 1/2 and ga < 2, `A` squared is at most 96 times the cost -/
theorem A_cost (h2 : H2 Z S) (h3 : H3 Z S) {x : Space} (hx : x ∈ far Z.R1) (ho : Z.om ‖x‖ ≤ 1 / 2) (hg : S.ga x < 2) :
    (2 * √3 * S.ka x * S.v x + S.nu x) ^ 2 ≤ 96 * cost S x := by
  have h1 := h3.ga_ge x hx
  have hm : 1 / 4 ≤ S.m x := by
    refine le_trans ?_ (h2.volume x hx)
    rw [div_le_div_iff₀ (by norm_num) (by linarith)]; linarith
  have h4 := A_sq (S.ka x) (S.v x) (S.nu x)
  have h5 : 0 ≤ 8 * S.nu x ^ 2 + S.ka x ^ 2 * S.v x ^ 2 := by positivity
  unfold cost
  nlinarith

end

end LCC28
