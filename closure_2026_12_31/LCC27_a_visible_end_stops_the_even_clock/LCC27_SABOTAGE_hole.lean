import LCC27_Curve
import LCC27_Momentum

/-!
# LCC27, T6, last part: without R0 > 2M the far time has no bound

Nothing in this file is a target. It shows that T4 needs its floor R0 > 2M: a singular end that is hidden in a hole does not stop the even clock.
Inside 2M the time t of the far clocks is of no use, so the slice is written with the ingoing time v of Eddington and Finkelstein,
v = t + r* with r* = r + 2M log(r - 2M) outside. Outside 2M this is the same notion of a slice as before (`Through.leaves`).
The slices: a thin shell of light with M = 1 crosses them at the ingoing time v = 0 and at the radius b, b^2 = 27/16 + d^2, inside the hole; flat space
inside the shell; the pull is C = -b. Then R'^2 = ((R - 3/2)^2 (R^2 + R + 3/4) + d^2) / R^4, so for small d the slice stays near R = 3/2 for a long
length, about log(1/d), before it goes out. That makes its far time as late as one likes.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Real
open LCC24 (outα outβ pullS slopeS Outside outer)

namespace LCC27

noncomputable section

/-- **A slice outside the body that may be inside the hole's edge.** It crosses the sphere of radius R_b > 0 around the body at the ingoing time v_b. The
space-time outside is Schwarzschild's, -(1 - 2M/r) dv^2 + 2 dv dr + r^2 (round part), which is regular at every r > 0. `unit`: s is the length of the
slice. `even`: R^2 ((1 - 2M/R) v' - R') = C all along. `far`: far out its time t = v - r* goes to T. -/
structure Through (M R_b v_b T C : ℝ) (R R' ρ v v' : ℝ → ℝ) (s_b : ℝ) : Prop where
  place : 0 < s_b
  radius : R s_b = R_b
  time : Tendsto v (𝓝[>] s_b) (𝓝 v_b)
  outward : ∀ s, s_b < s → R_b < R s
  Rslope : ∀ s, s_b < s → HasDerivAt R (R' s) s
  vslope : ∀ s, s_b < s → HasDerivAt v (v' s) s
  unit : ∀ s, s_b < s → -(1 - 2 * M / R s) * v' s ^ 2 + 2 * v' s * R' s = 1
  even : ∀ s, s_b < s → R s ^ 2 * ((1 - 2 * M / R s) * v' s - R' s) = C
  empty : ∀ s, s_b < s → ρ s = 0
  wide : Tendsto R atTop atTop
  far : Tendsto (fun s => v s - star M (R s)) atTop (𝓝 T)

/-- There is an even slice with a smooth centre, its momentum held by its energy, that crosses the sphere R_b > 0 around a round body of mass M at the
ingoing time v_b and has the far time T. -/
def CrossesIn (M R_b v_b T : ℝ) : Prop :=
  ∃ (R R' k j ρ τ σ v v' : ℝ → ℝ) (J : Set ℝ) (C s_b : ℝ),
    EvenSlice R R' k ρ σ J ∧ Held R R' k j ρ τ σ J ∧ Through M R_b v_b T C R R' ρ v v' s_b

/-- **Outside 2M it is the same notion of a slice as in the main theorems**, with the time t = v - r*. -/
theorem Through.leaves {M R_b v_b T C s_b : ℝ} {R R' ρ v v' : ℝ → ℝ} (c : Through M R_b v_b T C R R' ρ v v' s_b) (hM : 0 ≤ M)
    (hb : 2 * M < R_b) (hR : ContinuousAt R s_b) : Leaves M R_b (v_b - star M R_b) T R R' ρ (outer M T C) s_b := by
  have h0 : 0 < R_b := by linarith
  have h1 : Tendsto R (𝓝[>] s_b) (𝓝 R_b) := by
    have := hR.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi s_b))
    rwa [c.radius] at this
  have hw : ∀ s, s_b < s → 0 < 1 - 2 * M / R s := fun s hs => well_pos (h0.trans (c.outward s hs)) (hb.trans (c.outward s hs))
  have c' : Curve M R_b (v_b - star M R_b) T C (fun s => v s - star M (R s)) (fun s => v' s - R' s / (1 - 2 * M / R s)) R R' s_b := by
    refine ⟨fun s hs => ?_, c.Rslope, c.time.sub ((star_slope h0 hb).continuousAt.tendsto.comp h1), h1, ?_, fun s hs => ?_, fun s hs => ?_, c.far⟩
    · refine ((c.vslope s hs).fun_sub ((star_slope (h0.trans (c.outward s hs)) (hb.trans (c.outward s hs))).comp s (c.Rslope s hs))).congr_deriv ?_
      ring
    · filter_upwards [self_mem_nhdsWithin] with s hs using c.outward s hs
    · refine Eq.trans ?_ (c.unit s hs)
      have h2 := (hw s hs).ne'
      generalize 1 - 2 * M / R s = F at h2 ⊢
      field_simp; ring
    · refine Eq.trans ?_ (c.even s hs)
      have h2 := (hw s hs).ne'
      generalize 1 - 2 * M / R s = F at h2 ⊢
      field_simp
  exact c'.leaves hM hb c.place c.radius c.empty

theorem CrossesIn.crosses {M R_b v_b T : ℝ} (c : CrossesIn M R_b v_b T) (hM : 0 ≤ M) (hb : 2 * M < R_b) :
    Crosses M R_b (v_b - star M R_b) T := by
  obtain ⟨R, R', k, j, ρ, τ, σ, v, v', J, C, s_b, h, -, o⟩ := c
  exact ⟨R, R', k, ρ, σ, J, _, s_b, h, o.leaves hM hb (h.cont _ o.place)⟩

/-! ## The late slices -/

/-- 1 - 2/r + b^2/r^4 for b^2 = 27/16 + d^2 -/
theorem steep_hole {b d r : ℝ} (hb : b ^ 2 = 27 / 16 + d ^ 2) (hr : 0 < r) :
    steep 1 (-b) r = ((r - 3 / 2) ^ 2 * (r ^ 2 + r + 3 / 4) + d ^ 2) / r ^ 4 := by
  rw [steep, neg_sq, hb]; field_simp; ring

/-- **A late slice.** For every y >= 1 there is a slice with b^2 = 27/16 + exp(-2y) that crosses the shell at the ingoing time 0 and has a far time of at
least y/2 - 3 - X, with one number X for all of them. -/
theorem late {y : ℝ} (hy : 1 ≤ y) :
    ∃ b T : ℝ, 1 < b ∧ b < 3 / 2 ∧ CrossesIn 1 b 0 T ∧ y / 2 - 3 - 3 / 2 / (outα 1 3 ^ 3 * 3) ≤ T := by
  set d := exp (-y) with hd
  have hd0 : 0 < d := exp_pos _
  have hd1 : d ≤ 1 / 2 := by
    have h1 := Real.add_one_le_exp y
    rw [hd, Real.exp_neg, ← one_div]
    exact one_div_le_one_div_of_le two_pos (by linarith)
  set b := √(27 / 16 + d ^ 2) with hb
  have hb2 : b ^ 2 = 27 / 16 + d ^ 2 := Real.sq_sqrt (by positivity)
  have hb1 : 1 < b := by rw [hb, Real.lt_sqrt one_pos.le]; linarith [sq_nonneg d]
  have hb3 : b < 3 / 2 := by rw [hb, Real.sqrt_lt' (by norm_num)]; linarith [pow_le_pow_left₀ hd0.le hd1 2]
  have hb0 : 0 < b := by linarith
  have hst : ∀ r, 0 < r → 0 < steep 1 (-b) r := fun r hr => by rw [steep_hole hb2 hr]; positivity
  obtain ⟨R, R', k, ρ, h, m, F⟩ := light_shell (M := 1) (R_b := b) (C := -b) one_pos hb1.le (by rw [abs_neg, abs_of_pos hb0, one_mul])
    fun r hr => hst r (hb0.trans_le hr)
  -- the slice beyond the shell
  have hpos : ∀ s, b ≤ s → 0 < R s := fun s hs => h.pos s (hb0.trans_le hs)
  have hq : ∀ s, b ≤ s → 0 < R' s := fun s hs => by rw [F.slope s hs]; exact Real.sqrt_pos.mpr (hst _ (hpos s hs))
  have hq2 : ∀ s, b ≤ s → R' s ^ 2 = steep 1 (-b) (R s) := fun s hs => by rw [F.slope s hs]; exact Real.sq_sqrt (hst _ (hpos s hs)).le
  have hq1 : ∀ s, b ≤ s → R' s ≤ 1 := fun s hs => slope_le_one h s (hb0.trans_le hs)
  have hRd : ∀ s, b < s → HasDerivAt R (R' s) s := fun s hs => h.slope s (hb0.trans hs) (ne_of_gt hs)
  have hRc : ContinuousOn R (Ici b) := fun s hs => (h.cont s (hb0.trans_le hs)).continuousWithinAt
  have hRm : StrictMonoOn R (Ici b) := strictMonoOn_of_deriv_pos (convex_Ici b) hRc fun s hs => by
    rw [interior_Ici] at hs; rw [(hRd s hs).deriv]; exact hq s (le_of_lt hs)
  have hRb : ∀ s, b ≤ s → b ≤ R s := fun s hs => by
    have := hRm.monotoneOn (mem_Ici.mpr le_rfl) (mem_Ici.mpr hs) hs; rwa [F.surface] at this
  -- the ingoing time along it: v' = 1/(R' + b/R^2)
  set g : ℝ → ℝ := fun s => 1 / (√(steep 1 (-b) (R (max s b))) + b / R (max s b) ^ 2) with hg
  have hgc : Continuous g := by
    have h1 : Continuous fun s => R (max s b) :=
      continuous_iff_continuousAt.mpr fun s =>
        ContinuousAt.comp (f := fun s => max s b) (h.cont _ (hb0.trans_le (le_max_right s b))) (continuous_id.max continuous_const).continuousAt
    have h2 : ∀ s, 0 < R (max s b) := fun s => hpos _ (le_max_right _ _)
    have h3 : Continuous fun s => steep 1 (-b) (R (max s b)) := by
      unfold steep
      exact (continuous_const.sub (continuous_const.div h1 fun s => (h2 s).ne')).add
        (continuous_const.div (h1.pow 4) fun s => (pow_pos (h2 s) 4).ne')
    refine continuous_const.div (h3.sqrt.add (continuous_const.div (h1.pow 2) fun s => (pow_pos (h2 s) 2).ne')) fun s => ?_
    have h4 := Real.sqrt_pos.mpr (hst _ (h2 s))
    have h5 := h2 s
    positivity
  have hgs : ∀ s, b ≤ s → g s = 1 / (R' s + b / R s ^ 2) := fun s hs => by rw [hg]; simp only [max_eq_left hs]; rw [F.slope s hs]
  have hg1 : ∀ s, b ≤ s → (1 - 2 * 1 / R s) * g s = R' s - b / R s ^ 2 := fun s hs => by
    have h1 := hpos s hs
    have h2 := hq s hs
    have h3 : 1 - 2 * 1 / R s = (R' s - b / R s ^ 2) * (R' s + b / R s ^ 2) := by
      have h4 := hq2 s hs
      rw [steep, neg_sq] at h4
      calc 1 - 2 * 1 / R s = (1 - 2 * 1 / R s + b ^ 2 / R s ^ 4) - b ^ 2 / R s ^ 4 := by ring
        _ = R' s ^ 2 - b ^ 2 / R s ^ 4 := by rw [h4]
        _ = _ := by field_simp; ring
    have h4 : R' s + b / R s ^ 2 ≠ 0 := by positivity
    rw [hgs s hs, h3, mul_assoc, mul_one_div_cancel h4, mul_one]
  set v : ℝ → ℝ := fun s => ∫ x in b..s, g x with hv
  have hvd : ∀ s, HasDerivAt v (g s) s := fun s => (hgc.integral_hasStrictDerivAt b s).hasDerivAt
  have hvb : v b = 0 := by simp [hv]
  -- the places where R = 3 and R = 3/2
  obtain ⟨s₃, hs3, hs3R⟩ : ∃ s₃, b < s₃ ∧ R s₃ = 3 := by
    obtain ⟨N, hN1, hN0⟩ := ((F.far.eventually_ge_atTop 3).and (eventually_ge_atTop b)).exists
    obtain ⟨s, hs, hs1⟩ := intermediate_value_Icc hN0 (hRc.mono fun x hx => hx.1) ⟨by rw [F.surface]; linarith, hN1⟩
    refine ⟨s, lt_of_le_of_ne hs.1 fun e => ?_, hs1⟩
    rw [← e, F.surface] at hs1; linarith
  obtain ⟨s₂, hs2, hs23, hs2R⟩ : ∃ s₂, b < s₂ ∧ s₂ ≤ s₃ ∧ R s₂ = 3 / 2 := by
    obtain ⟨s, hs, hs1⟩ := intermediate_value_Icc hs3.le (hRc.mono fun x hx => hx.1)
      (show (3 / 2 : ℝ) ∈ Icc (R b) (R s₃) from ⟨by rw [F.surface]; exact hb3.le, by rw [hs3R]; norm_num⟩)
    refine ⟨s, lt_of_le_of_ne hs.1 fun e => ?_, hs.2, hs1⟩
    rw [← e, F.surface] at hs1; linarith
  -- the slice stays near 3/2 for the length y at least
  have hlong : y ≤ s₃ - s₂ := by
    have h1 : ∀ s, s₂ ≤ s → R' s ≤ R s - 3 / 2 + d := fun s hs => by
      have hsb : b ≤ s := hs2.le.trans hs
      have h2 : 3 / 2 ≤ R s := by rw [← hs2R]; exact hRm.monotoneOn (mem_Ici.mpr hs2.le) (mem_Ici.mpr hsb) hs
      have h3 := hpos s hsb
      refine le_of_sq_le_sq ?_ (by linarith)
      rw [hq2 s hsb, steep_hole hb2 h3, div_le_iff₀ (by positivity)]
      have h4 : R s ^ 2 + R s + 3 / 4 ≤ R s ^ 4 := by
        have h5 : 3 / 2 * R s ≤ R s ^ 2 := by rw [sq]; exact mul_le_mul_of_nonneg_right h2 h3.le
        have h6 := mul_le_mul_of_nonneg_right (show 9 / 4 ≤ R s ^ 2 by linarith) (sq_nonneg (R s))
        linarith
      have h5 : 1 ≤ R s ^ 4 := one_le_pow₀ (by linarith)
      have h6 := mul_le_mul_of_nonneg_left h4 (sq_nonneg (R s - 3 / 2))
      have h7 := mul_le_mul_of_nonneg_left h5 (sq_nonneg d)
      have h8 : 0 ≤ 2 * (R s - 3 / 2) * d * R s ^ 4 := by
        have := sub_nonneg.mpr h2; positivity
      linarith
    have h2 : ∀ s, b < s → HasDerivAt (fun s => exp (-s) * (R s - 3 / 2 + d)) (exp (-s) * (R' s - (R s - 3 / 2 + d))) s := fun s hs =>
      ((hasDerivAt_neg' s).exp.fun_mul (((hRd s hs).sub_const (3 / 2)).add_const d)).congr_deriv (by ring)
    have h3 : AntitoneOn (fun s => exp (-s) * (R s - 3 / 2 + d)) (Icc s₂ s₃) :=
      antitoneOn_of_deriv_nonpos (convex_Icc _ _) (fun s hs => (h2 s (hs2.trans_le hs.1)).continuousAt.continuousWithinAt)
        (fun s hs => by rw [interior_Icc] at hs; exact (h2 s (hs2.trans hs.1)).differentiableAt.differentiableWithinAt) fun s hs => by
          rw [interior_Icc] at hs
          rw [(h2 s (hs2.trans hs.1)).deriv]
          exact mul_nonpos_of_nonneg_of_nonpos (exp_pos _).le (by linarith [h1 s hs.1.le])
    have h4 := h3 (left_mem_Icc.mpr hs23) (right_mem_Icc.mpr hs23) hs23
    simp only [hs2R, hs3R] at h4
    have h5 : exp (-s₃) ≤ exp (-s₂ + -y) := by
      rw [Real.exp_add, ← hd]
      have := mul_le_mul_of_nonneg_left (show (1 : ℝ) ≤ 3 - 3 / 2 + d by linarith) (exp_pos (-s₃)).le
      linarith
    have h6 := Real.exp_le_exp.mp h5
    linarith
  have hv3 : y / 2 ≤ v s₃ := by
    have h1 : MonotoneOn (fun s => v s - s / 2) (Ici b) :=
      monotoneOn_of_deriv_nonneg (convex_Ici b) (fun s _ => ((hvd s).fun_sub ((hasDerivAt_id' s).div_const 2)).continuousAt.continuousWithinAt)
        (fun s _ => ((hvd s).fun_sub ((hasDerivAt_id' s).div_const 2)).differentiableAt.differentiableWithinAt) fun s hs => by
          rw [interior_Ici] at hs
          have hs' : b ≤ s := le_of_lt hs
          rw [((hvd s).fun_sub ((hasDerivAt_id' s).div_const 2)).deriv, hgs s hs', sub_nonneg]
          have h2 := hq s hs'
          have h3 := hpos s hs'
          have h4 : b / R s ^ 2 ≤ 1 := by
            rw [div_le_one (by positivity)]
            exact (hRb s hs').trans (le_self_pow₀ (hb1.le.trans (hRb s hs')) two_ne_zero)
          exact one_div_le_one_div_of_le (by positivity) (by linarith [hq1 s hs'])
    have h2 := h1 (mem_Ici.mpr le_rfl) (mem_Ici.mpr hs3.le) hs3.le
    simp only [hvb] at h2
    linarith
  -- from R = 3 on it is one of LCC24's slices, with this far time
  set T := v s₃ - star 1 3 - outer 1 0 (-b) 3 with hT
  have hsame : ∀ s, s₃ ≤ s → v s - star 1 (R s) = outer 1 T (-b) (R s) := fun s hs => by
    have hd0 : ∀ x, s₃ ≤ x → HasDerivAt (fun s => v s - star 1 (R s) - outer 1 T (-b) (R s)) 0 x := fun x hx => by
      have hxb : b < x := hs3.trans_le hx
      have h1 : 3 ≤ R x := by rw [← hs3R]; exact hRm.monotoneOn (mem_Ici.mpr hs3.le) (mem_Ici.mpr hxb.le) hx
      have h2 := hpos x hxb.le
      have h3 := outer_along (M := 1) (R_b := 5 / 2) (C := -b) one_pos.le (by norm_num) T (by linarith) (hRd x hxb) (hq2 x hxb.le) (hq x hxb.le)
      refine (((hvd x).fun_sub ((star_slope h2 (by linarith)).comp x (hRd x hxb))).fun_sub h3).congr_deriv ?_
      have h4 := hg1 x hxb.le
      have h5 : R x - 2 ≠ 0 := by linarith
      have h6 : 1 - 2 * 1 / R x = (R x - 2) / R x := by field_simp
      rw [h6] at h4 ⊢
      have h7 : g x = (R' x - b / R x ^ 2) * (R x / (R x - 2)) := by rw [← h4]; field_simp
      rw [h7, mul_one]; field_simp; ring
    have h1 : ∀ x ∈ Icc s₃ s, (fun s => v s - star 1 (R s) - outer 1 T (-b) (R s)) x = (fun s => v s - star 1 (R s) - outer 1 T (-b) (R s)) s₃ :=
      constant_of_derivWithin_zero (fun x hx => (hd0 x hx.1).differentiableAt.differentiableWithinAt) fun x hx =>
        (hd0 x hx.1).hasDerivWithinAt.derivWithin ((uniqueDiffOn_Icc (hx.1.trans_lt hx.2)) x ⟨hx.1, hx.2.le⟩)
    have h2 := h1 s (right_mem_Icc.mpr hs)
    simp only [hs3R, outer_shift 1 T (-b) 3] at h2
    have h3 : v s₃ - star 1 3 - (T + outer 1 0 (-b) 3) = 0 := by rw [hT]; ring
    linarith
  have o := LCC24.outer_outside (M := 1) (b := 5 / 2) one_pos.le (by norm_num) T (-b)
  have hfar : Tendsto (fun s => v s - star 1 (R s)) atTop (𝓝 T) := by
    refine (o.1.far.comp F.far).congr' ?_
    filter_upwards [Ici_mem_atTop s₃] with s hs using (hsame s hs).symm
  refine ⟨b, T, hb1, hb3, ⟨R, R', k, _, ρ, _, _, v, g, _, -b, b, h, m, ⟨hb0, F.surface, ?_, F.outward, hRd, fun s _ => hvd s, fun s hs => ?_,
    fun s hs => ?_, fun s hs => F.empty s hs.le, F.far, hfar⟩⟩, ?_⟩
  · have := (hvd b).continuousAt.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi b))
    rwa [hvb] at this
  · have h1 := hg1 s hs.le
    have h2 := hgs s hs.le
    have h3 := hpos s hs.le
    have h4 := hq s hs.le
    have h5 : R' s + b / R s ^ 2 ≠ 0 := by positivity
    calc -(1 - 2 * 1 / R s) * g s ^ 2 + 2 * g s * R' s = g s * (2 * R' s - (1 - 2 * 1 / R s) * g s) := by ring
      _ = g s * (R' s + b / R s ^ 2) := by rw [h1]; ring
      _ = 1 := by rw [h2, one_div_mul_cancel h5]
  · have h3 := hpos s hs.le
    rw [hg1 s hs.le]; field_simp; ring
  · have h1 := time_le (M := 1) (R_b := 5 / 2) (T := 0) (C := -b) one_pos.le (by norm_num) (LCC24.outer_outside one_pos.le (by norm_num) 0 (-b)).1
      (LCC24.outer_outside one_pos.le (by norm_num) 0 (-b)).2 (r₁ := 3) (r := 3) (by norm_num) le_rfl (by norm_num)
    have h2 := (abs_le.mp h1).1
    have h3 : 0 < outα 1 3 ^ 3 * 3 := by
      have : 0 < outα 1 3 := Real.sqrt_pos.mpr (by norm_num)
      positivity
    have h4 : |-b| / (outα 1 3 ^ 3 * 3) ≤ 3 / 2 / (outα 1 3 ^ 3 * 3) := by
      rw [abs_neg, abs_of_pos hb0]; exact div_le_div_of_nonneg_right hb3.le h3.le
    have h5 : star 1 3 = 3 := by rw [star, show (3 : ℝ) - 2 * 1 = 1 by norm_num, Real.log_one]; ring
    rw [hT, h5]; linarith

/-- **T4 without R0 > 2M is false.** M = 1. Even slices with a smooth centre, with no negative energy and with the momentum held by the energy, can cross
the surface of a body all at the same ingoing time v = 0, at radii between 1 and 3/2, inside the hole, and have any far time. -/
theorem Altered.not_T4_inside_a_hole : ¬ ∃ B : ℝ, ∀ R_b T : ℝ, 1 < R_b → R_b < 3 / 2 → CrossesIn 1 R_b 0 T → T ≤ B := by
  rintro ⟨B, h⟩
  have h0 : 0 ≤ 3 / 2 / (outα 1 3 ^ 3 * 3) := by
    have : 0 < outα 1 3 := Real.sqrt_pos.mpr (by norm_num)
    positivity
  have hB := abs_nonneg B
  obtain ⟨b, T, h1, h2, h3, h4⟩ := late (y := 2 * (|B| + 4 + 3 / 2 / (outα 1 3 ^ 3 * 3))) (by linarith)
  have h5 := h b T h1 h2 h3
  have h6 := le_abs_self B
  linarith

end

end LCC27

#print axioms LCC27.Through.leaves
#print axioms LCC27.CrossesIn.crosses
#print axioms LCC27.steep_hole
#print axioms LCC27.late
#print axioms LCC27.Altered.not_T4_inside_a_hole
