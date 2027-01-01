import LCC28_Last

/-!
# LCC28, part 9: beyond a fixed distance the slice stays well below the light (T3 in full, T4)

T1, T3 and part 8 put together: beyond a distance that depends on the far zone alone, the averages of `f` over directions hardly change, for
every slice. And then `f` is low there: if `f ≥ r/2` at one place, then `f` is a good part of r over a patch of directions around it, while
further in, at a twentieth of r, the last light keeps it low in all directions. So the averages would have to rise. So: **`f < r/2` beyond
a distance that is the same for all slices, whatever their far time.**
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ENNReal

namespace LCC28

noncomputable section

variable {Z : Zone} {S : Slice} {T : ℝ}

/-- the distance from which on energy and unsteadiness no longer count, for a wanted smallness `e` -/
def start (Z : Zone) (e : ℝ) : ℝ := (110592 * (Z.E + (28 * Z.C) ^ 2) / e ^ 4) ^ 3

/-- **T1, T3 and part 8 together, with numbers** -/
theorem slow_beyond (h1 : H1 Z T S) (h2 : H2 Z S) (h3 : H3 Z S) (h4 : H4' Z S) (h5 : H5' Z S) {r0 e : ℝ}
    (hr0 : Z.R1 < r0) (he : 0 < e) (he1 : e ≤ 3 / 100) (ho : ∀ s, r0 ≤ s → Z.om s ≤ e / 3) (hs : start Z e ≤ r0) : SlowFrom S r0 e := by
  have hE := Z.E_pos; have hC := Z.C_pos
  have hr1 : 1 ≤ r0 := Z.one_le_R1.trans hr0.le
  have hr : 0 < r0 := one_pos.trans_le hr1
  have hJ := settles_last h2 h3 h4 h5 hr0 (fun s hs => (ho s hs).trans (by linarith))
  set b := r0 ^ (1 / 6 : ℝ) with hbdef
  have hb : 0 < b := Real.rpow_pos_of_pos hr _
  have hb1 : 1 ≤ b := Real.one_le_rpow hr1 (by norm_num)
  have hb6 : b ^ 6 = r0 := by rw [hbdef, ← Real.rpow_natCast, ← Real.rpow_mul hr.le]; norm_num
  refine slow h1 hr0 he.le fun r hr' => mean_slope h1 h2 h3 h4 hr0 hr' he (by linarith) ho (by positivity) hJ ?_
  have h6 : 110592 * (Z.E + (28 * Z.C) ^ 2) / e ^ 4 ≤ b ^ 2 := by
    refine le_of_pow_le_pow_left₀ (n := 3) (by norm_num) (by positivity) ?_
    rw [← pow_mul, show 2 * 3 = 6 by norm_num, hb6]; exact hs
  have h7 : Z.E / r0 ≤ Z.E / b ^ 2 := by
    gcongr
    rw [← hb6]; exact pow_le_pow_right₀ hb1 (by norm_num)
  rw [div_le_iff₀ (by positivity)] at h6
  calc Z.E / r0 + (28 * Z.C / b) ^ 2 ≤ Z.E / b ^ 2 + (28 * Z.C / b) ^ 2 := by gcongr
    _ = (Z.E + (28 * Z.C) ^ 2) / b ^ 2 := by rw [div_pow, ← add_div]
    _ ≤ _ := by rw [div_le_iff₀ (by positivity)]; linarith

/-- a distance from which on everything in T1, T3 and T4 holds with the smallness 1/40000 -/
def FarEnough (Z : Zone) (r : ℝ) : Prop := Z.R1 < r ∧ (∀ s, r ≤ s → Z.om s ≤ 1 / 120000) ∧ start Z (1 / 40000) ≤ r

/-- **T3.** For every wanted smallness `e` there is a distance `L` such that for every slice, whatever its far time, the averages of `f`
over two spheres beyond `L` differ by at most `e` times the distance between them. -/
theorem means_level (Z : Zone) {e : ℝ} (he : 0 < e) : ∃ L, Z.R1 < L ∧ ∀ (T : ℝ) (S : Slice), H1 Z T S → H2 Z S → H3 Z S → H4' Z S →
    H5' Z S → ∀ a b, L ≤ a → a ≤ b → |mean S.f b - mean S.f a| ≤ e * (b - a) := by
  set d := min e (3 / 100) with hd
  have hd0 : 0 < d := lt_min he (by norm_num)
  obtain ⟨R2, hR2, hom⟩ := Z.om_small (show 0 < d / 3 by positivity)
  have hL : Z.R1 < max (R2 + 1) (start Z d) := (by linarith : Z.R1 < R2 + 1).trans_le (le_max_left _ _)
  refine ⟨_, hL, fun T S h1 h2 h3 h4 h5 a b ha hab => ?_⟩
  have h8 := slow_beyond h1 h2 h3 h4 h5 hL hd0 (min_le_right _ _)
    (fun s hs => hom s (by have := (le_max_left _ _).trans hs; linarith)) (le_max_right _ _)
  exact (mean_close h1 hL hd0.le h8 ha hab).trans (mul_le_mul_of_nonneg_right (min_le_left _ _) (by linarith))

/-- **T4, one place:** if the averages change slowly beyond `r0`, then `f < r/2` at the distance `20 r0`. -/
theorem near_low (h1 : H1 Z T S) (h6 : H6 Z S) {r0 : ℝ} (hr0 : Z.R1 < r0) (ho : Z.om r0 ≤ 1 / 100)
    (hs : SlowFrom S r0 (1 / 40000)) {x0 : Space} (hx0 : ‖x0‖ = 20 * r0) : S.f x0 < ‖x0‖ / 2 := by
  have hr : 0 < r0 := Z.R1_pos.trans hr0
  have hpi := Real.pi_pos
  by_contra hcon
  rw [not_lt, hx0] at hcon
  have hb : (0 : ℝ) < 20 * r0 := by positivity
  set w0 : Dir := ⟨(20 * r0)⁻¹ • x0, by
    rw [mem_sphere_zero_iff_norm, norm_smul, hx0, norm_inv, Real.norm_of_nonneg hb.le, inv_mul_cancel₀ hb.ne']⟩ with hw0
  have hxw : x0 = (20 * r0) • (w0 : Space) := by rw [hw0, smul_smul, mul_inv_cancel₀ hb.ne', one_smul]
  have key : ∀ w ∈ ball w0 (1 / 5), 459 / 100 * r0 ≤ |S.f ((20 * r0) • (w : Space)) - S.f (r0 • (w : Space))| := fun w hw => by
    have h8 : ‖(20 * r0) • (w : Space) - x0‖ < 4 * r0 := by
      rw [hxw, ← smul_sub, norm_smul, Real.norm_of_nonneg hb.le]
      have : ‖(w : Space) - (w0 : Space)‖ < 1 / 5 := by rw [← dist_eq_norm]; exact hw
      nlinarith
    have h9 : segment ℝ ((20 * r0) • (w : Space)) x0 ⊆ far Z.R1 := by
      refine ((convex_ball x0 (4 * r0)).segment_subset (by rwa [mem_ball, dist_eq_norm]) (mem_ball_self (by positivity))).trans ?_
      intro y hy
      rw [mem_ball, dist_eq_norm] at hy
      have h10 : ‖x0‖ ≤ ‖y‖ + ‖y - x0‖ := by
        have := norm_sub_le y (y - x0); rwa [sub_sub_cancel] at this
      rw [far, mem_ofPred_eq]; linarith
    have h11 := (abs_le.mp (h1.spacelike _ _ h9)).1
    have h12 := h6 _ (ray_mem Z.R1_pos.le (dir_norm w) hr0)
    rw [ray_norm (dir_norm w) hr.le] at h12
    refine le_trans ?_ (le_abs_self _)
    nlinarith
  have h13 := hs r0 (20 * r0) le_rfl (by linarith)
  have h14 : ENNReal.ofReal (459 / 100 * r0) * ENNReal.ofReal (4 * Real.pi / 8000)
      ≤ ENNReal.ofReal (4 * Real.pi * (1 / 40000 * (20 * r0 - r0))) := by
    calc _ ≤ ENNReal.ofReal (459 / 100 * r0) * dirs (ball w0 (1 / 5)) := by gcongr; exact patch w0
      _ = ∫⁻ _ in ball w0 (1 / 5), ENNReal.ofReal (459 / 100 * r0) ∂dirs := by rw [setLIntegral_const]
      _ ≤ ∫⁻ w in ball w0 (1 / 5), ENNReal.ofReal |S.f ((20 * r0) • (w : Space)) - S.f (r0 • (w : Space))| ∂dirs :=
          setLIntegral_mono' measurableSet_ball fun w hw => ENNReal.ofReal_le_ofReal (key w hw)
      _ ≤ _ := setLIntegral_le_lintegral _ _
      _ ≤ _ := h13
  rw [← ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_le_ofReal_iff (by nlinarith)] at h14
  nlinarith [mul_pos hpi hr]

/-- further out is far enough too -/
theorem FarEnough.further {r r' : ℝ} (h : FarEnough Z r) (hr : r ≤ r') : FarEnough Z r' :=
  ⟨h.1.trans_le hr, fun s hs => h.2.1 s (hr.trans hs), h.2.2.trans hr⟩

/-- there is such a distance -/
theorem exists_farEnough (Z : Zone) : ∃ r, FarEnough Z r := by
  obtain ⟨R2, hR2, hom⟩ := Z.om_small (show (0 : ℝ) < 1 / 120000 by norm_num)
  refine ⟨max (R2 + 1) (start Z (1 / 40000)), ?_, fun s hs => hom s ?_, le_max_right _ _⟩
  · exact (by linarith : Z.R1 < R2 + 1).trans_le (le_max_left _ _)
  · have := (le_max_left _ _).trans hs; linarith

/-- **T4.** Beyond twenty times that distance every slice is low: `f < r/2`. The distance does not depend on the slice or on its far time. -/
theorem low_beyond (h1 : H1 Z T S) (h2 : H2 Z S) (h3 : H3 Z S) (h4 : H4' Z S) (h5 : H5' Z S) (h6 : H6 Z S) {r : ℝ}
    (hr : FarEnough Z r) {x : Space} (hx : 20 * r ≤ ‖x‖) : S.f x < ‖x‖ / 2 := by
  have hfar := hr.further (show r ≤ ‖x‖ / 20 by linarith)
  have h10 := slow_beyond h1 h2 h3 h4 h5 hfar.1 (by norm_num) (by norm_num) (fun s hs => (hfar.2.1 s hs).trans (by norm_num)) hfar.2.2
  exact near_low h1 h6 hfar.1 ((hfar.2.1 _ le_rfl).trans (by norm_num)) h10 (by ring)

/-- **T4 in one line:** there is one distance beyond which every slice, whatever its far time, lies below `r/2`. -/
theorem always_low (Z : Zone) : ∃ L, ∀ (T : ℝ) (S : Slice), H1 Z T S → H2 Z S → H3 Z S → H4' Z S → H5' Z S → H6 Z S →
    ∀ x, L ≤ ‖x‖ → S.f x < ‖x‖ / 2 := by
  obtain ⟨r, hr⟩ := exists_farEnough Z
  exact ⟨20 * r, fun T S h1 h2 h3 h4 h5 h6 x hx => low_beyond h1 h2 h3 h4 h5 h6 hr hx⟩

end

end LCC28
