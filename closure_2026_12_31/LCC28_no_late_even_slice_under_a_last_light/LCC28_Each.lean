import LCC28_Needed

/-!
# LCC28, part 17, extra: none of the other six hypotheses can be dropped

Part 12 does without H7. Here: without H3, without H4, without H5 and without H8 there is a slice for every T > 0, in every far zone, as it is
without H2 and without H6 (parts 13 and 15). For H3, H4, H5 it is the hanging slice once more, with its bending not written down, with its lean
not written down, or with its bending blamed on an unsteady frame. For H8 it is a wide flat hollow,
`f = T r²/(r² + L²)`, which is not even; the wider it is the less it costs.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped Gradient InnerProductSpace

namespace LCC28

noncomputable section

/-! ## The hanging slice with false entries

These three are bundles of functions that no true slice has: the bending is there but not written down. They show that the rule is needed which ties
bending, lean and frame to each other. They do not show that such slices exist. -/

/-- H1 speaks of `f` alone -/
theorem H1.same {Z : Zone} {T : ℝ} {S S' : Slice} (h : H1 Z T S) (e : S'.f = S.f) : H1 Z T S' where
  slopes := by rw [e]; exact h.slopes
  second_slopes := by rw [e]; exact h.second_slopes
  after_start := by rw [e]; exact h.after_start
  far_time := by rw [e]; exact h.far_time
  spacelike := by rw [e]; exact h.spacelike

/-- a slice whose bending is written as nil costs nothing -/
theorem free_h2 (Z : Zone) {S : Slice} (hv : S.v = fun _ => 1) (hk : S.ka = fun _ => 0) (hn : S.nu = fun _ => 0)
    (hg : ∀ x ∈ far Z.R1, 1 ≤ S.ga x) (hm : S.m = fun x => (S.ga x)⁻¹) : H2 Z S where
  v_pos := fun _ _ => by rw [hv]; exact one_pos
  v_le := fun _ _ => by rw [hv]
  v_far := by rw [hv]; exact tendsto_const_nhds
  ka_nonneg := fun _ _ => by rw [hk]
  nu_nonneg := fun _ _ => by rw [hn]
  m_nonneg := fun x hx => by rw [hm]; have := hg x hx; positivity
  volume := fun x hx => by
    simp only [hm]; have h1 := Z.om_nonneg ‖x‖; have h2 := hg x hx
    rw [inv_eq_one_div]; gcongr; linarith
  finite := by rw [hk, hn]; simp
  mass := by
    have h1 := Z.E_pos; have h2 := Real.pi_pos
    have : ∫ x in far Z.R1, (8 * S.nu x ^ 2 + S.ka x ^ 2 * S.v x ^ 2) * S.m x = 0 := by rw [hk, hn]; simp
    rw [this]; positivity

/-- the hanging slice with its bending not written down -/
def hangFree (a : ℝ) : Slice := { hang a with ka := fun _ => 0 }
/-- the hanging slice with its bending blamed on the far frame -/
def hangShaky (a : ℝ) : Slice := { hang a with ka := fun _ => 0, N := fun x => a ^ 2 / ‖x‖ ^ 3 }
/-- the hanging slice with neither its lean nor its bending written down -/
def hangLevel (a : ℝ) : Slice := { hang a with ka := fun _ => 0, ga := fun _ => 1, m := fun _ => 1 }

variable (Z : Zone) {a T : ℝ}

/-- the lean of the hanging slice is at least 1, as it must be -/
theorem hang_ga_ge (a : ℝ) (x : Space) : 1 ≤ (hang a).ga x := Real.one_le_sqrt.mpr (by
  have : 0 ≤ (a / ‖x‖) ^ 4 := by positivity
  linarith)

/-- **without H3** -/
theorem lean_rule_is_needed : ∀ T, 0 < T → ∃ S, H1 Z T S ∧ H2 Z S ∧ H4 Z S ∧ H5 Z S ∧ H6 Z S ∧ H7 Z S ∧ H8 Z S := fun _ hT => by
  obtain ⟨ha, hTa⟩ := size_ok hT
  refine ⟨hangFree _, (hang_h1 Z ha hTa).same rfl, free_h2 Z rfl rfl rfl (fun x _ => hang_ga_ge _ x) rfl, ?_, ?_, hang_h6 Z ha, hang_h7 Z ha, ?_⟩
  · exact ⟨(hang_h4 Z ha).slope_le, (hang_h4 Z ha).slope_lean⟩
  · exact ⟨(hang_h5 Z ha).u_slope, (hang_h5 Z ha).u_rate, (hang_h5 Z ha).u_near, (hang_h5 Z ha).steady⟩
  · exact ⟨(hang_h8 Z ha).positive, (hang_h8 Z ha).near_flat, (hang_h8 Z ha).low, (hang_h8 Z ha).even⟩

/-- **without H4** -/
theorem slope_rule_is_needed : ∀ T, 0 < T → ∃ S, H1 Z T S ∧ H2 Z S ∧ H3 Z S ∧ H5 Z S ∧ H6 Z S ∧ H7 Z S ∧ H8 Z S := fun T hT => by
  obtain ⟨ha, hTa⟩ := size_ok hT
  refine ⟨hangLevel _, (hang_h1 Z ha hTa).same rfl, free_h2 Z rfl rfl rfl (fun _ _ => le_rfl) (by funext; exact inv_one.symm), ?_, ?_, hang_h6 Z ha,
    hang_h7 Z ha, ?_⟩
  · have h := level_h3 (T := T) Z
    exact ⟨h.ga_ge, h.ga_far, h.N_nonneg, h.v_slope, h.v_rate, h.ga_slope, h.ga_rate⟩
  · exact ⟨(hang_h5 Z ha).u_slope, (hang_h5 Z ha).u_rate, (hang_h5 Z ha).u_near, (hang_h5 Z ha).steady⟩
  · exact ⟨(hang_h8 Z ha).positive, (hang_h8 Z ha).near_flat, (hang_h8 Z ha).low, (hang_h8 Z ha).even⟩

/-- **without H5;** in truth only its last line fails -/
theorem steady_frame_is_needed : ∀ T, 0 < T → ∃ S, H1 Z T S ∧ H2 Z S ∧ H3 Z S ∧ H4 Z S ∧ H6 Z S ∧ H7 Z S ∧ H8 Z S := fun T hT => by
  obtain ⟨ha, hTa⟩ := size_ok hT
  refine ⟨hangShaky _, (hang_h1 Z ha hTa).same rfl, free_h2 Z rfl rfl rfl (fun x _ => hang_ga_ge _ x) rfl, ?_, ?_, hang_h6 Z ha, hang_h7 Z ha, ?_⟩
  · have h := hang_h3 (a := T / reach) Z
    refine ⟨h.ga_ge, h.ga_far, fun x _ => by change 0 ≤ (T / reach) ^ 2 / ‖x‖ ^ 3; positivity, h.v_slope, h.v_rate, h.ga_slope, fun w hw r hr hg => ?_⟩
    refine (h.ga_rate w hw r hr hg).trans ?_
    have ho := Z.om_nonneg r
    refine mul_le_mul_of_nonneg_left ?_ (by linarith)
    change √3 * (√6 * (T / reach) ^ 2 / ‖r • w‖ ^ 3) + 7 * 0 ≤ √3 * 0 + 7 * ((T / reach) ^ 2 / ‖r • w‖ ^ 3)
    have h9 : √3 * √6 ≤ 7 := by
      rw [← Real.sqrt_mul (by norm_num)]; exact Real.sqrt_le_iff.mpr ⟨by norm_num, by norm_num⟩
    rw [mul_zero, mul_zero, add_zero, zero_add, mul_div_assoc, ← mul_assoc]
    gcongr
  · exact ⟨(hang_h4 Z ha).slope_le, (hang_h4 Z ha).slope_lean⟩
  · exact ⟨(hang_h8 Z ha).positive, (hang_h8 Z ha).near_flat, (hang_h8 Z ha).low, (hang_h8 Z ha).even⟩

/-! ## A wide flat hollow: a slice that is not even -/

/-- the hollow as a function of r², with its first and second slope -/
def hollowH (T L y : ℝ) : ℝ := T * y / (y + L ^ 2)
/-- its first slope in r² -/
def hollowH1 (T L y : ℝ) : ℝ := T * L ^ 2 / (y + L ^ 2) ^ 2
/-- its second slope in r² -/
def hollowH2 (T L y : ℝ) : ℝ := -(2 * (T * L ^ 2) / (y + L ^ 2) ^ 3)

variable {l : ℝ}

/-- `hollowH1` is the slope of `hollowH` -/
theorem hollowH_slope (hl : 0 < l) {y : ℝ} (hy : 0 ≤ y) : HasDerivAt (hollowH T l) (hollowH1 T l y) y := by
  have hp : 0 < y + l ^ 2 := by positivity
  refine (((hasDerivAt_id y).const_mul T).div ((hasDerivAt_id y).add_const (l ^ 2)) hp.ne').congr_deriv ?_
  simp only [hollowH1, id]; congr 1; ring

/-- `hollowH2` is the slope of `hollowH1` -/
theorem hollowH1_slope (hl : 0 < l) {y : ℝ} (hy : 0 ≤ y) : HasDerivAt (hollowH1 T l) (hollowH2 T l y) y := by
  have hp : 0 < y + l ^ 2 := by positivity
  refine ((hasDerivAt_const y (T * l ^ 2)).div (((hasDerivAt_id y).add_const (l ^ 2)).pow 2) (pow_pos hp 2).ne').congr_deriv ?_
  simp only [hollowH2, id, Pi.pow_apply, Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]; field_simp; ring

/-- what one unit of its bending is measured by -/
def dent (T L r : ℝ) : ℝ := T * L ^ 2 / (r ^ 2 + L ^ 2) ^ 2
/-- its slope along a ray -/
def hollow1 (T L r : ℝ) : ℝ := 2 * r * dent T L r
/-- its second slope along a ray -/
def hollow2 (T L r : ℝ) : ℝ := 2 * dent T L r - 8 * (r ^ 2 / (r ^ 2 + L ^ 2)) * dent T L r

/-- a dent is positive -/
theorem dent_pos (hT : 0 < T) (hl : 0 < l) (r : ℝ) : 0 < dent T l r := by unfold dent; positivity

/-- `hollow1` is the slope along a ray -/
theorem hollow_ray (hl : 0 < l) (r : ℝ) : HasDerivAt (fun s => hollowH T l (s ^ 2)) (hollow1 T l r) r := by
  have h1 : HasDerivAt (hollowH T l) (hollowH1 T l (r ^ 2)) ((fun s : ℝ => s ^ 2) r) := hollowH_slope hl (sq_nonneg r)
  refine (HasDerivAt.comp (h := fun s : ℝ => s ^ 2) r h1 (hasDerivAt_pow 2 r)).congr_deriv ?_
  rw [hollow1, dent, hollowH1]; simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]; ring

/-- `hollow2` is the second slope along a ray -/
theorem hollow1_slope (hl : 0 < l) (r : ℝ) : HasDerivAt (hollow1 T l) (hollow2 T l r) r := by
  have hp : 0 < r ^ 2 + l ^ 2 := by positivity
  have h1 : HasDerivAt (fun s => hollowH1 T l (s ^ 2)) (hollowH2 T l (r ^ 2) * (2 * r)) r := by
    have h2 : HasDerivAt (hollowH1 T l) (hollowH2 T l (r ^ 2)) ((fun s : ℝ => s ^ 2) r) := hollowH1_slope hl (sq_nonneg r)
    refine (HasDerivAt.comp (h := fun s : ℝ => s ^ 2) r h2 (hasDerivAt_pow 2 r)).congr_deriv ?_
    simp
  refine (((hasDerivAt_id r).const_mul 2).mul h1).congr_deriv ?_
  simp only [hollow2, dent, hollowH1, hollowH2, id]; field_simp; ring

/-- its slope is at most T/L -/
theorem hollow1_le (hT : 0 < T) (hl : 0 < l) (r : ℝ) : |hollow1 T l r| ≤ T / l := by
  have hp : 0 < r ^ 2 + l ^ 2 := by positivity
  rw [hollow1, dent, abs_mul, abs_of_pos (by positivity : 0 < T * l ^ 2 / (r ^ 2 + l ^ 2) ^ 2), abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2),
    ← mul_div_assoc, div_le_div_iff₀ (by positivity) hl]
  have h1 : 2 * |r| * l ≤ r ^ 2 + l ^ 2 := by nlinarith [sq_nonneg (|r| - l), sq_abs r]
  have h2 : l ^ 2 ≤ r ^ 2 + l ^ 2 := by nlinarith [sq_nonneg r]
  have h3 : 2 * |r| * l * l ^ 2 ≤ (r ^ 2 + l ^ 2) * (r ^ 2 + l ^ 2) := mul_le_mul h1 h2 (by positivity) hp.le
  nlinarith

/-- its second slope is at most ten dents -/
theorem hollow2_le (hT : 0 < T) (hl : 0 < l) (r : ℝ) : |hollow2 T l r| ≤ 10 * dent T l r := by
  have hp : 0 < r ^ 2 + l ^ 2 := by positivity
  have hd := dent_pos hT hl r
  have h1 : r ^ 2 / (r ^ 2 + l ^ 2) ≤ 1 := by rw [div_le_one hp]; nlinarith [sq_nonneg l]
  have h2 : 0 ≤ r ^ 2 / (r ^ 2 + l ^ 2) := by positivity
  rw [hollow2, abs_le]
  constructor <;> nlinarith [mul_nonneg h2 hd.le, mul_nonneg (sub_nonneg.mpr h1) hd.le]

/-- **the hollow as a slice** of flat space-time. Its bending is written a little too large, as 16 dents. -/
def hollow (T L : ℝ) : Slice where
  f := fun x => hollowH T L (‖x‖ ^ 2)
  v := fun _ => 1
  ka := fun x => 16 * dent T L ‖x‖
  nu := fun _ => 0
  ga := fun x => 1 / √(1 - hollow1 T L ‖x‖ ^ 2)
  m := fun x => √(1 - hollow1 T L ‖x‖ ^ 2)
  N := fun _ => 0
  u := fun x => hollowH T L (‖x‖ ^ 2) - ‖x‖
  A := fun _ _ p => A0 p
  B := fun _ _ _ => 0

/-- a hollow at least 2T wide has the slope 1/2 at most -/
theorem hollow_small (hT : 0 < T) (hl : 2 * T ≤ l) (r : ℝ) : |hollow1 T l r| ≤ 1 / 2 := by
  have hl0 : 0 < l := by linarith
  refine (hollow1_le hT hl0 r).trans ?_
  rw [div_le_div_iff₀ hl0 (by norm_num)]; linarith

/-- and then `1 - f'²` is at least 3/4 -/
theorem hollow_root (hT : 0 < T) (hl : 2 * T ≤ l) (r : ℝ) : 3 / 4 ≤ 1 - hollow1 T l r ^ 2 := by
  have h := hollow_small hT hl r
  rw [← sq_abs]; nlinarith [abs_nonneg (hollow1 T l r)]

/-- the written bending is no less than the true one, `γ⁶ f''² + 2 γ² (f'/r)²` with `γ² = 1/(1 - f'²)` -/
theorem hollow_bending (hT : 0 < T) (hl : 2 * T ≤ l) {r : ℝ} (hr : 0 < r) :
    hollow2 T l r ^ 2 / (1 - hollow1 T l r ^ 2) ^ 3 + 2 * (hollow1 T l r / r) ^ 2 / (1 - hollow1 T l r ^ 2) ≤ (16 * dent T l r) ^ 2 := by
  have hl0 : 0 < l := by linarith
  have hd := dent_pos hT hl0 r
  have h1 := hollow_root hT hl r
  have h2 : hollow2 T l r ^ 2 ≤ 100 * dent T l r ^ 2 := by
    rw [← sq_abs, show 100 * dent T l r ^ 2 = (10 * dent T l r) ^ 2 by ring]
    gcongr; exact hollow2_le hT hl0 r
  have h3 : hollow1 T l r / r = 2 * dent T l r := by rw [hollow1]; field_simp
  have h4 : (3 / 4 : ℝ) ^ 3 ≤ (1 - hollow1 T l r ^ 2) ^ 3 := by gcongr
  rw [h3]
  calc _ ≤ 100 * dent T l r ^ 2 / (3 / 4) ^ 3 + 2 * (2 * dent T l r) ^ 2 / (3 / 4) := by gcongr
    _ = (100 * 64 / 27 + 32 / 3) * dent T l r ^ 2 := by ring
    _ ≤ _ := by rw [mul_pow]; gcongr; norm_num

/-- the hollow meets H1 -/
theorem hollow_h1 (hT : 0 < T) (hl : 2 * T ≤ l) : H1 Z T (hollow T l) := by
  have hl0 : 0 < l := by linarith
  refine ⟨fun x _ => ?_, fun x hx => ?_, fun x _ => ?_, ?_, fun x y _ => ?_⟩
  · exact (round_slope (hollowH_slope hl0 (sq_nonneg ‖x‖))).differentiableAt
  · have hx0 := far_norm Z hx
    have hn : ∀ᶠ y in 𝓝 (‖x‖ ^ 2), HasDerivAt (hollowH T l) (hollowH1 T l y) y :=
      (lt_mem_nhds (show 0 < ‖x‖ ^ 2 by positivity)).mono fun _ hy => hollowH_slope hl0 (le_of_lt hy)
    exact (round_second hn (hollowH1_slope hl0 (sq_nonneg ‖x‖))).differentiableAt
  · change 0 ≤ T * ‖x‖ ^ 2 / (‖x‖ ^ 2 + l ^ 2); positivity
  · have h1 : Tendsto (fun x : Space => T - T * l ^ 2 / (‖x‖ ^ 2 + l ^ 2)) (cocompact Space) (𝓝 (T - 0)) := by
      refine tendsto_const_nhds.sub (Tendsto.const_div_atTop ?_ _)
      exact tendsto_atTop_add_const_right _ _ ((tendsto_pow_atTop (by norm_num)).comp (tendsto_norm_cocompact_atTop (E := Space)))
    rw [sub_zero] at h1
    refine h1.congr fun x => ?_
    change _ = T * ‖x‖ ^ 2 / (‖x‖ ^ 2 + l ^ 2)
    have : 0 < ‖x‖ ^ 2 + l ^ 2 := by positivity
    field_simp; ring
  · have h1 := (convex_univ (𝕜 := ℝ) (E := ℝ)).norm_image_sub_le_of_norm_deriv_le (f := fun s => hollowH T l (s ^ 2)) (C := 1 / 2)
      (fun s _ => (hollow_ray hl0 s).differentiableAt) (fun s _ => by rw [(hollow_ray hl0 s).deriv]; exact hollow_small hT hl s)
      (mem_univ ‖y‖) (mem_univ ‖x‖)
    have h2 := abs_norm_sub_norm_le x y
    have h3 := norm_nonneg (x - y)
    rw [Real.norm_eq_abs, Real.norm_eq_abs] at h1
    change |hollowH T l (‖x‖ ^ 2) - hollowH T l (‖y‖ ^ 2)| ≤ _
    linarith

/-- the slope of the slice along a ray -/
theorem hollow_along (hl : 0 < l) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : 0 < r) : HasDerivAt (ray (hollow T l).f w) (hollow1 T l r) r := by
  refine (hollow_ray hl r).congr_of_eventuallyEq ?_
  filter_upwards [lt_mem_nhds hr] with s hs
  change hollowH T l (‖s • w‖ ^ 2) = _
  rw [ray_norm hw hs.le]

/-- the slope of its `u = t - r` along a ray -/
theorem hollow_u (hl : 0 < l) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : 0 < r) : HasDerivAt (ray (hollow T l).u w) (hollow1 T l r - 1) r :=
  (hollow_along hl hw hr).sub (ray_dist hw hr)

/-- the hollow meets H3 -/
theorem hollow_h3 (hT : 0 < T) (hl : 2 * T ≤ l) : H3 Z (hollow T l) := by
  have hl0 : 0 < l := by linarith
  have hlean : ∀ w : Space, ‖w‖ = 1 → ∀ r, 0 < r → HasDerivAt (ray (hollow T l).ga w)
      (hollow1 T l r * hollow2 T l r / ((1 - hollow1 T l r ^ 2) * √(1 - hollow1 T l r ^ 2))) r := fun w hw r hr => by
    have h1 := hollow_root hT hl r
    have h2 : HasDerivAt (fun s => 1 - hollow1 T l s ^ 2) (-(2 * hollow1 T l r * hollow2 T l r)) r := by
      refine (((hollow1_slope hl0 r).pow 2).const_sub 1).congr_deriv ?_
      simp
    refine ((root_slope (c := 1) h2 (by linarith)).congr_deriv ?_).congr_of_eventuallyEq ?_
    · generalize (1 - hollow1 T l r ^ 2) * √(1 - hollow1 T l r ^ 2) = P; ring
    · filter_upwards [lt_mem_nhds hr] with s hs
      change 1 / √(1 - hollow1 T l ‖s • w‖ ^ 2) = _
      rw [ray_norm hw hs.le]
  refine ⟨fun x _ => ?_, ?_, fun _ _ => le_rfl, fun _ _ _ _ => differentiableAt_const _, fun w _ r _ => ?_,
    fun w hw r hr => (hlean w hw r (Z.R1_pos.trans hr)).differentiableAt, fun w hw r hr _ => ?_⟩
  · have h1 := hollow_root hT hl ‖x‖
    have h2 : √(1 - hollow1 T l ‖x‖ ^ 2) ≤ 1 := by rw [Real.sqrt_le_one]; nlinarith [sq_nonneg (hollow1 T l ‖x‖)]
    exact (one_le_div (Real.sqrt_pos.mpr (by linarith))).mpr h2
  · have h1 : Tendsto (fun x : Space => hollow1 T l ‖x‖) (cocompact Space) (𝓝 0) := by
      have h2 : Tendsto (fun x : Space => T / 2 / ‖x‖) (cocompact Space) (𝓝 0) := (tendsto_norm_cocompact_atTop (E := Space)).const_div_atTop _
      refine squeeze_zero' (.of_forall fun x => by have := dent_pos hT hl0 ‖x‖; unfold hollow1; positivity) ?_ h2
      filter_upwards [(tendsto_norm_cocompact_atTop (E := Space)).eventually_gt_atTop 0] with x hx
      have hp : 0 < ‖x‖ ^ 2 + l ^ 2 := by positivity
      rw [hollow1, dent, ← mul_div_assoc, div_le_div_iff₀ (by positivity) hx]
      have h3 : 0 ≤ T * (‖x‖ ^ 2 - l ^ 2) ^ 2 := by positivity
      nlinarith
    have h2 := (tendsto_const_nhds (x := (1 : ℝ))).div ((Real.continuous_sqrt.tendsto _).comp ((h1.pow 2).const_sub 1)) (by simp)
    have h3 : (1 : ℝ) / √(1 - 0 ^ 2) = 1 := by simp
    rw [h3] at h2
    exact h2
  · have : deriv (ray (hollow T l).v w) r = 0 := deriv_const _ _
    rw [this, abs_zero]; change 0 ≤ _ * 0; rw [mul_zero]
  · have hr0 := Z.R1_pos.trans hr
    have ho := Z.om_nonneg r
    have hd := dent_pos hT hl0 r
    have h1 := hollow_root hT hl r
    have h2 : 2 / 3 ≤ √(1 - hollow1 T l r ^ 2) := Real.le_sqrt_of_sq_le (by linarith)
    rw [(hlean w hw r hr0).deriv, abs_div, abs_mul, abs_of_pos (by positivity : 0 < (1 - hollow1 T l r ^ 2) * √(1 - hollow1 T l r ^ 2))]
    change _ ≤ (1 + Z.om r) * (√3 * (16 * dent T l ‖r • w‖) + 7 * 0)
    rw [ray_norm hw hr0.le, mul_zero, add_zero, div_le_iff₀ (by positivity)]
    have h3 : |hollow1 T l r| * |hollow2 T l r| ≤ 1 / 2 * (10 * dent T l r) :=
      mul_le_mul (hollow_small hT hl r) (hollow2_le hT hl0 r) (abs_nonneg _) (by norm_num)
    have h4 : (1 : ℝ) ≤ √3 := Real.one_le_sqrt.mpr (by norm_num)
    have h5 : 1 / 2 ≤ (1 - hollow1 T l r ^ 2) * √(1 - hollow1 T l r ^ 2) := by nlinarith
    have h6 : 16 * dent T l r ≤ (1 + Z.om r) * (√3 * (16 * dent T l r)) := by
      have h7 : 16 * dent T l r ≤ √3 * (16 * dent T l r) := by nlinarith
      nlinarith
    calc _ ≤ 1 / 2 * (10 * dent T l r) := h3
      _ ≤ 16 * dent T l r * (1 / 2) := by linarith
      _ ≤ _ := mul_le_mul h6 h5 (by norm_num) (by positivity)

/-- the hollow meets H4 -/
theorem hollow_h4 (hT : 0 < T) (hl : 2 * T ≤ l) : H4 Z (hollow T l) := by
  have hl0 : 0 < l := by linarith
  refine ⟨fun w hw r hr => ?_, fun w hw r hr _ => ?_⟩
  · rw [(hollow_along hl0 hw (Z.R1_pos.trans hr)).deriv]
    have := hollow_small hT hl r; have := Z.om_nonneg r; linarith
  · have hr0 := Z.R1_pos.trans hr
    have h1 := hollow_root hT hl r
    rw [(hollow_along hl0 hw hr0).deriv]
    have h2 : |hollow1 T l r| = √(1 - 1 / (hollow T l).ga (r • w) ^ 2) := by
      change _ = √(1 - 1 / (1 / √(1 - hollow1 T l ‖r • w‖ ^ 2)) ^ 2)
      rw [ray_norm hw hr0.le, div_pow, one_pow, one_div_one_div, Real.sq_sqrt (by linarith), sub_sub_cancel, Real.sqrt_sq_eq_abs]
    rw [h2]; linarith [Z.om_nonneg r]

/-- the hollow meets H5 -/
theorem hollow_h5 (hl : 0 < l) : H5 Z (hollow T l) where
  u_slope := fun _ hw _ hr => (hollow_u hl hw (Z.R1_pos.trans hr)).differentiableAt
  u_rate := fun w hw r hr => by
    rw [(hollow_u hl hw (Z.R1_pos.trans hr)).deriv, (hollow_along hl hw (Z.R1_pos.trans hr)).deriv, sub_self, abs_zero]
    exact Z.om_nonneg r
  u_near := fun x _ => by
    change |hollowH T l (‖x‖ ^ 2) - ‖x‖ - (hollowH T l (‖x‖ ^ 2) - ‖x‖)| ≤ _
    have := Z.δ_pos
    rw [sub_self, abs_zero]; positivity
  steady := fun x _ => by
    have := Z.C_pos
    change 0 ≤ _; positivity

/-- the hollow lies under the light r = t -/
theorem hollow_h6 (hT : 0 < T) (hl : 2 * T ≤ l) : H6 Z (hollow T l) := fun x _ => by
  have hl0 : 0 < l := by linarith
  have hp : 0 < ‖x‖ ^ 2 + l ^ 2 := by positivity
  have h1 := Z.om_nonneg ‖x‖
  have hx := norm_nonneg x
  have h2 : T * ‖x‖ ^ 2 / (‖x‖ ^ 2 + l ^ 2) ≤ ‖x‖ := by
    rw [div_le_iff₀ hp]
    have h3 : T * ‖x‖ ≤ ‖x‖ ^ 2 + l ^ 2 := by nlinarith [sq_nonneg (‖x‖ - l), mul_nonneg hx hl0.le]
    nlinarith
  change T * ‖x‖ ^ 2 / (‖x‖ ^ 2 + l ^ 2) ≤ _
  nlinarith

/-- the hollow meets H7 -/
theorem hollow_h7 (hT : 0 < T) (hl : 2 * T ≤ l) : H7 Z (hollow T l) := fun w hw r hr _ => by
  rw [(hollow_u (by linarith) hw (Z.R1_pos.trans hr)).deriv]
  linarith [(abs_le.mp (hollow_small hT hl r)).2]

/-- the sum that bounds the cost of every hollow -/
def hollowSum : ℝ := ∫ z : Space, ((1 + ‖z‖ ^ 2) ^ 4)⁻¹

/-- that sum is finite -/
theorem hollowSum_ok : Integrable fun z : Space => ((1 + ‖z‖ ^ 2) ^ 4)⁻¹ := by
  have h := integrable_rpow_neg_one_add_norm_sq (E := Space) (μ := volume) (r := 8) (by rw [finrank_euclideanSpace, Fintype.card_fin]; norm_num)
  refine h.congr (.of_forall fun z => ?_)
  simp only
  rw [show (-8 / 2 : ℝ) = -((4 : ℕ) : ℝ) by norm_num, Real.rpow_neg (by positivity), Real.rpow_natCast]

/-- **the wider the hollow the less it costs:** at most `256 T²/L` times one fixed sum -/
theorem hollow_h2 (hT : 0 < T) (hl : 2 * T ≤ l) (hE : 256 * T ^ 2 * hollowSum / l ≤ 16 * Real.pi * Z.E) : H2 Z (hollow T l) := by
  have hl0 : 0 < l := by linarith
  have hs : ∀ x : Space, 256 * dent T l ‖x‖ ^ 2 = 256 * T ^ 2 / l ^ 4 * ((1 + ‖l⁻¹ • x‖ ^ 2) ^ 4)⁻¹ := fun x => by
    have hp : 0 < ‖x‖ ^ 2 + l ^ 2 := by positivity
    have h1 : 1 + ‖l⁻¹ • x‖ ^ 2 = (‖x‖ ^ 2 + l ^ 2) / l ^ 2 := by
      rw [norm_smul, norm_inv, Real.norm_of_nonneg hl0.le]; field_simp; ring
    rw [h1, dent]; field_simp
  have hi : Integrable fun x : Space => 256 * dent T l ‖x‖ ^ 2 := by
    simp only [hs]
    exact (hollowSum_ok.comp_smul (inv_ne_zero hl0.ne')).const_mul _
  have hle : ∀ x : Space, 0 ≤ (8 * (hollow T l).nu x ^ 2 + (hollow T l).ka x ^ 2 * (hollow T l).v x ^ 2) * (hollow T l).m x ∧
      (8 * (hollow T l).nu x ^ 2 + (hollow T l).ka x ^ 2 * (hollow T l).v x ^ 2) * (hollow T l).m x ≤ 256 * dent T l ‖x‖ ^ 2 := fun x => by
    change 0 ≤ (8 * (0 : ℝ) ^ 2 + (16 * dent T l ‖x‖) ^ 2 * 1 ^ 2) * √(1 - hollow1 T l ‖x‖ ^ 2) ∧
      (8 * (0 : ℝ) ^ 2 + (16 * dent T l ‖x‖) ^ 2 * 1 ^ 2) * √(1 - hollow1 T l ‖x‖ ^ 2) ≤ _
    have h2 : √(1 - hollow1 T l ‖x‖ ^ 2) ≤ 1 := by rw [Real.sqrt_le_one]; nlinarith [sq_nonneg (hollow1 T l ‖x‖)]
    refine ⟨by positivity, (mul_le_of_le_one_right (by positivity) h2).trans (le_of_eq (by ring))⟩
  have hfin : Integrable fun x => (8 * (hollow T l).nu x ^ 2 + (hollow T l).ka x ^ 2 * (hollow T l).v x ^ 2) * (hollow T l).m x := by
    refine hi.mono' (Measurable.aestronglyMeasurable ?_) (.of_forall fun x => ?_)
    · change Measurable fun x : Space => (8 * (0 : ℝ) ^ 2 + (16 * dent T l ‖x‖) ^ 2 * 1 ^ 2) * √(1 - hollow1 T l ‖x‖ ^ 2)
      unfold hollow1 dent; fun_prop
    · rw [Real.norm_of_nonneg (hle x).1]; exact (hle x).2
  exact
  { v_pos := fun _ _ => one_pos
    v_le := fun _ _ => le_rfl
    v_far := tendsto_const_nhds
    ka_nonneg := fun x _ => by have := dent_pos hT hl0 ‖x‖; change 0 ≤ 16 * dent T l ‖x‖; positivity
    nu_nonneg := fun _ _ => le_rfl
    m_nonneg := fun _ _ => Real.sqrt_nonneg _
    volume := fun x _ => by
      change (1 - Z.om ‖x‖) / (1 / √(1 - hollow1 T l ‖x‖ ^ 2)) ≤ √(1 - hollow1 T l ‖x‖ ^ 2)
      have h1 := Z.om_nonneg ‖x‖
      rw [div_div_eq_mul_div, div_one]
      exact mul_le_of_le_one_left (Real.sqrt_nonneg _) (by linarith)
    finite := hfin.integrableOn
    mass := by
      calc _ ≤ ∫ x : Space, (8 * (hollow T l).nu x ^ 2 + (hollow T l).ka x ^ 2 * (hollow T l).v x ^ 2) * (hollow T l).m x :=
            setIntegral_le_integral hfin (.of_forall fun x => (hle x).1)
        _ ≤ ∫ x : Space, 256 * dent T l ‖x‖ ^ 2 := integral_mono hfin hi fun x => (hle x).2
        _ = 256 * T ^ 2 / l ^ 4 * (l ^ 3 * hollowSum) := by
            simp only [hs]
            rw [integral_const_mul, Measure.integral_comp_inv_smul volume (fun z : Space => ((1 + ‖z‖ ^ 2) ^ 4)⁻¹) l,
              finrank_euclideanSpace, Fintype.card_fin, abs_of_pos (by positivity), smul_eq_mul]; rfl
        _ = 256 * T ^ 2 * hollowSum / l := by field_simp
        _ ≤ _ := hE }

/-- **without H8:** in every far zone and for every T > 0 a wide enough hollow meets all the rest. So it is evenness that the theorem is about: a
slice that only has to be spacelike can be as late as one likes, at no cost to speak of. -/
theorem evenness_is_needed : ∀ T, 0 < T → ∃ S, H1 Z T S ∧ H2 Z S ∧ H3 Z S ∧ H4 Z S ∧ H5 Z S ∧ H6 Z S ∧ H7 Z S := fun T hT => by
  have hE := Z.E_pos; have hpi := Real.pi_pos
  have hS : 0 ≤ hollowSum := integral_nonneg fun z => by positivity
  set l := 2 * T + 256 * T ^ 2 * hollowSum / (16 * Real.pi * Z.E) with hl
  have h0 : 0 ≤ 256 * T ^ 2 * hollowSum / (16 * Real.pi * Z.E) := by positivity
  have hl1 : 2 * T ≤ l := by linarith
  have hl0 : 0 < l := by linarith
  have hE' : 256 * T ^ 2 * hollowSum / l ≤ 16 * Real.pi * Z.E := by
    have h1 : 256 * T ^ 2 * hollowSum / (16 * Real.pi * Z.E) ≤ l := by linarith
    rw [div_le_iff₀ (by positivity)] at h1 ⊢
    linarith
  exact ⟨hollow T l, hollow_h1 Z hT hl1, hollow_h2 Z hT hl1 hE', hollow_h3 Z hT hl1, hollow_h4 Z hT hl1, hollow_h5 Z hl0, hollow_h6 Z hT hl1,
    hollow_h7 Z hT hl1⟩

/-- **None of the six can be dropped.** In every far zone and for every T > 0: for each of H2, H3, H4, H5, H6, H8 there is a slice that meets
all the others, H7 too. -/
theorem each_is_needed : ∀ T, 0 < T →
    (∃ S, H1 Z T S ∧ H3 Z S ∧ H4 Z S ∧ H5 Z S ∧ H6 Z S ∧ H7 Z S ∧ H8 Z S) ∧
    (∃ S, H1 Z T S ∧ H2 Z S ∧ H4 Z S ∧ H5 Z S ∧ H6 Z S ∧ H7 Z S ∧ H8 Z S) ∧
    (∃ S, H1 Z T S ∧ H2 Z S ∧ H3 Z S ∧ H5 Z S ∧ H6 Z S ∧ H7 Z S ∧ H8 Z S) ∧
    (∃ S, H1 Z T S ∧ H2 Z S ∧ H3 Z S ∧ H4 Z S ∧ H6 Z S ∧ H7 Z S ∧ H8 Z S) ∧
    (∃ S, H1 Z T S ∧ H2 Z S ∧ H3 Z S ∧ H4 Z S ∧ H5 Z S ∧ H7 Z S ∧ H8 Z S) ∧
    (∃ S, H1 Z T S ∧ H2 Z S ∧ H3 Z S ∧ H4 Z S ∧ H5 Z S ∧ H6 Z S ∧ H7 Z S) := fun T hT =>
  ⟨mass_is_needed Z T hT, lean_rule_is_needed Z T hT, slope_rule_is_needed Z T hT, steady_frame_is_needed Z T hT,
    last_light_is_needed Z T hT.le, evenness_is_needed Z T hT⟩

end

end LCC28
