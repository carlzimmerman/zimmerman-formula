import LCC27_End

/-!
# LCC27: how to build whole slices

Given any inner part of a slice up to the surface, and a pull C so that R' fits there (or drops there, at a thin shell), there is a whole slice: inside
as given, outside the even slice with the pull C in Schwarzschild's space-time. Outside, the radius as a function of the length is the length
Int dr / sqrt(1 - 2M/r + C^2/r^4) read backwards. The examples and the counterexamples of this lane are all built in this way. The surface need not
be outside 2M, as long as 1 - 2M/r + C^2/r^4 > 0 from there on.
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Real
open LCC24 (outα outβ pullS slopeS Outside outer)

namespace LCC27

noncomputable section

/-- the slope of 1 - 2M/r + C^2/r^4 -/
theorem steep_slope (M C : ℝ) {r : ℝ} (hr : 0 < r) : HasDerivAt (steep M C) (2 * M / r ^ 2 - 4 * C ^ 2 / r ^ 5) r := by
  have h1 := (hasDerivAt_inv hr.ne').const_mul (2 * M)
  have h2 := ((hasDerivAt_pow 4 r).fun_inv (by positivity)).const_mul (C ^ 2)
  refine ((h1.const_sub 1).add h2).congr_deriv ?_ |>.congr_of_eventuallyEq (Eventually.of_forall fun x => ?_)
  · push_cast; field_simp; ring
  · simp only [steep, div_eq_mul_inv, Pi.add_apply]

/-- **The outer part:** the radius P as a function of the length s >= s_b, for the pull C: P' = sqrt(1 - 2M/P + C^2/P^4). -/
theorem outer_part {M R_b C : ℝ} (hM : 0 ≤ M) (h0 : 0 < R_b) (hst : ∀ r, R_b ≤ r → 0 < steep M C r) (s_b : ℝ) :
    ∃ P : ℝ → ℝ, P s_b = R_b ∧ (∀ s, s_b < s → R_b < P s) ∧ (∀ s, s_b ≤ s → HasDerivAt P (√(steep M C (P s))) s) ∧
      Tendsto P atTop atTop := by
  set w : ℝ → ℝ := fun r => 1 / √(steep M C (max r R_b)) with hw
  have h1 : ∀ r, 0 < max r R_b := fun r => lt_max_of_lt_right h0
  have h3 : ∀ r, 0 < steep M C (max r R_b) := fun r => hst _ (le_max_right _ _)
  have hc : Continuous w := by
    have h4 : Continuous fun r : ℝ => max r R_b := continuous_id.max continuous_const
    have h5 : Continuous fun r => steep M C (max r R_b) := by
      unfold steep
      exact (continuous_const.sub (continuous_const.div h4 fun r => (h1 r).ne')).add
        (continuous_const.div (h4.pow 4) fun r => (pow_pos (h1 r) 4).ne')
    exact continuous_const.div h5.sqrt fun r => (Real.sqrt_pos.mpr (h3 r)).ne'
  have hlow : ∀ r, 1 / √(1 + C ^ 2 / R_b ^ 4) ≤ w r := fun r => by
    refine one_div_le_one_div_of_le (Real.sqrt_pos.mpr (h3 r)) (Real.sqrt_le_sqrt ?_)
    have h4 : 0 ≤ 2 * M / max r R_b := div_nonneg (by linarith) (h1 r).le
    have h5 : C ^ 2 / max r R_b ^ 4 ≤ C ^ 2 / R_b ^ 4 :=
      div_le_div_of_nonneg_left (sq_nonneg C) (by positivity) (pow_le_pow_left₀ h0.le (le_max_right _ _) 4)
    rw [steep]; linarith
  have hpos : ∀ r, 0 < w r := fun r => one_div_pos.mpr (Real.sqrt_pos.mpr (h3 r))
  obtain ⟨P, -, hP1, hP2, hP4, hP3⟩ := length_backwards hc (fun r _ => hpos r) (c := 1 / √(1 + C ^ 2 / R_b ^ 4))
    (one_div_pos.mpr (Real.sqrt_pos.mpr (by positivity))) (fun r _ => hlow r) s_b R_b
  refine ⟨P, hP2, fun s hs => by rw [← hP2]; exact hP1 hs, fun s hs => ?_, hP4⟩
  have h4 : R_b ≤ P s := by rw [← hP2]; exact hP1.monotone hs
  have h5 := hP3 s (hpos _).ne'
  have h6 : w (P s) = 1 / √(steep M C (P s)) := by simp only [hw, max_eq_left h4]
  rwa [h6, one_div, inv_inv] at h5

/-- **Outside, the right slope is enough:** if R' = sqrt(1 - 2M/R + C^2/R^4) beyond s_b, then R is the radius along the even slice of pull C. -/
theorem leaves_of_slope {M R_b C s_b : ℝ} (hM : 0 ≤ M) (h0 : 0 < R_b) (hb : 2 * M < R_b) (hs : 0 < s_b) {R R' ρ : ℝ → ℝ} (hR : R s_b = R_b)
    (out : ∀ s, s_b < s → R_b < R s) (hR' : ∀ s, s_b < s → R' s = √(steep M C (R s))) (empty : ∀ s, s_b < s → ρ s = 0) (T : ℝ) :
    Leaves M R_b (outer M T C R_b) T R R' ρ (outer M T C) s_b := by
  obtain ⟨hO1, hO2⟩ := LCC24.outer_outside hM hb T C
  refine ⟨hs, hR, ?_, hO1, out, fun s h => ?_, empty⟩
  · have hb' : 2 * M < (2 * M + R_b) / 2 := by linarith
    exact (LCC24.outer_deriv hM hb' T C (by linarith)).continuousAt.tendsto.mono_left nhdsWithin_le_nhds
  · have h1 := out s h
    have h2 := length_out (h0.trans h1) (hb.trans h1) (hO1.space _ h1) (hO2 _ h1)
    have h3 := steep_pos (h0.trans h1) (hb.trans h1) C
    rw [hR' s h, eq_div_of_mul_eq h3.ne' h2, ← Real.sqrt_mul h3.le, mul_one_div_cancel h3.ne', Real.sqrt_one]

/-- outside, the constraint holds with k = C/R^3 and no matter -/
theorem constraint_outside (M C : ℝ) {r : ℝ} (hr : 0 < r) :
    2 * (1 - steep M C r) / r ^ 2 - 4 * ((2 * M / r ^ 2 - 4 * C ^ 2 / r ^ 5) / 2) / r = 6 * (C / r ^ 3) ^ 2 + 16 * π * 0 := by
  rw [steep]; field_simp; ring

/-- a thin shell of surface density σ₀ at the place c, none elsewhere -/
def shellAt (c σ₀ s : ℝ) : ℝ := if s = c then σ₀ else 0

theorem shellAt_zero (c : ℝ) : shellAt c 0 = fun _ => 0 := funext fun s => by rw [shellAt, ite_self]

/-- what the joined slice is, inside and outside the surface -/
structure Fitted (M R_b C s_b : ℝ) (u u' k₀ ρ₀ R R' k ρ : ℝ → ℝ) : Prop where
  inside : ∀ s < s_b, R s = u s ∧ R' s = u' s ∧ k s = k₀ s ∧ ρ s = ρ₀ s
  surface : R s_b = R_b
  outward : ∀ s, s_b < s → R_b < R s
  slope : ∀ s, s_b ≤ s → R' s = √(steep M C (R s))
  bend : ∀ s, s_b ≤ s → k s = C / R s ^ 3
  empty : ∀ s, s_b ≤ s → ρ s = 0
  far : Tendsto R atTop atTop

theorem Fitted.leaves {M R_b C s_b : ℝ} {u u' k₀ ρ₀ R R' k ρ : ℝ → ℝ} (F : Fitted M R_b C s_b u u' k₀ ρ₀ R R' k ρ) (hM : 0 ≤ M) (h0 : 0 < R_b)
    (hb : 2 * M < R_b) (hs : 0 < s_b) (T : ℝ) : Leaves M R_b (outer M T C R_b) T R R' ρ (outer M T C) s_b :=
  leaves_of_slope hM h0 hb hs F.surface F.outward (fun s h => F.slope s h.le) (fun s h => F.empty s h.le) T

/-- **Inner part + outer part = a whole slice.** u is R inside, with the slopes u', u''; k₀ and ρ₀ are the bending and the density inside; σ₀ is the
surface density of a thin shell at the surface (0: no shell). What is asked: R > 0, the constraint, that R fits at the surface, and that R' drops
there by 4 pi σ₀ R_b. -/
theorem fit {M R_b C s_b σ₀ : ℝ} (hM : 0 ≤ M) (h0 : 0 < R_b) (hst : ∀ r, R_b ≤ r → 0 < steep M C r) {u u' u'' k₀ ρ₀ : ℝ → ℝ}
    (hu : ∀ s, HasDerivAt u (u' s) s) (hu' : ∀ s, HasDerivAt u' (u'' s) s) (pos : ∀ s, 0 < s → s < s_b → 0 < u s)
    (con : ∀ s, 0 < s → s < s_b → 2 * (1 - u' s ^ 2) / u s ^ 2 - 4 * u'' s / u s = 6 * k₀ s ^ 2 + 16 * π * ρ₀ s)
    (hR : u s_b = R_b) (hR' : u' s_b = √(steep M C R_b) + 4 * π * σ₀ * R_b) :
    ∃ R R' k ρ : ℝ → ℝ, Shape R R' k ρ (shellAt s_b σ₀) {s_b} ∧ Fitted M R_b C s_b u u' k₀ ρ₀ R R' k ρ := by
  obtain ⟨P, hP1, hP2, hP3, hP4⟩ := outer_part hM h0 hst s_b
  have hP0 : ∀ s, s_b ≤ s → R_b ≤ P s := fun s h => by
    rcases h.eq_or_lt with e | h
    · rw [← e, hP1]
    · exact (hP2 s h).le
  have hsP : ∀ s, s_b ≤ s → 0 < steep M C (P s) := fun s h => hst _ (hP0 s h)
  set V : ℝ → ℝ := fun s => √(steep M C (P s)) with hVdef
  have hV : ∀ s, s_b ≤ s → HasDerivAt V ((2 * M / P s ^ 2 - 4 * C ^ 2 / P s ^ 5) / 2) s := fun s h => by
    refine (((steep_slope M C (h0.trans_le (hP0 s h))).comp s (hP3 s h)).sqrt (hsP s h).ne').congr_deriv ?_
    have h2 := Real.sqrt_pos.mpr (hsP s h)
    simp only [Function.comp_apply]
    field_simp
  have hbent : ∀ s, s ≠ s_b → HasDerivAt (join s_b u' V) (if s < s_b then u'' s else (2 * M / P s ^ 2 - 4 * C ^ 2 / P s ^ 5) / 2) s :=
    fun s h => by
      rcases lt_or_gt_of_ne h with h1 | h1
      · rw [ite_eq_left h1]; exact (hu' s).congr_of_eventuallyEq (join_near_left h1)
      · rw [ite_eq_right (not_lt.mpr h1.le)]; exact (hV s h1.le).congr_of_eventuallyEq (join_near_right h1)
  have hslope : ∀ s, s ≠ s_b → HasDerivAt (join s_b u P) (join s_b u' V s) s := fun s h => by
    rcases lt_or_gt_of_ne h with h1 | h1
    · rw [join_left h1]; exact (hu s).congr_of_eventuallyEq (join_near_left h1)
    · rw [join_right h1.le]; exact (hP3 s h1.le).congr_of_eventuallyEq (join_near_right h1)
  refine ⟨join s_b u P, join s_b u' V, join s_b k₀ fun s => C / P s ^ 3, join s_b ρ₀ fun _ => 0,
    ⟨fun s h => ?_, fun s _ => ?_, fun s _ h => hslope s h, fun s _ => ?_, fun s _ => ?_, fun s _ h => (hbent s h).differentiableAt,
      fun s h1 h2 => ?_, countable_singleton s_b⟩,
    ⟨fun s h => ⟨join_left h, join_left h, join_left h, join_left h⟩, by rw [join_right le_rfl, hP1],
      fun s h => by rw [join_right h.le]; exact hP2 s h, fun s h => by rw [join_right h, join_right h],
      fun s h => by rw [join_right h, join_right h], fun s h => join_right h, hP4.congr' ?_⟩⟩
  · rcases lt_or_ge s s_b with h1 | h1
    · rw [join_left h1]; exact pos s h h1
    · rw [join_right h1]; exact h0.trans_le (hP0 s h1)
  · by_cases h1 : s = s_b
    · rw [h1]; exact join_contAt (hu s_b).continuousAt (hP3 s_b le_rfl).continuousAt (hR.trans hP1.symm)
    · exact (hslope s h1).continuousAt
  · -- from the right
    rcases lt_or_ge s s_b with h1 | h1
    · exact (hbent s h1.ne).continuousAt.tendsto.mono_left nhdsWithin_le_nhds
    · rw [join_right h1]
      exact ((hV s h1).continuousAt.tendsto.mono_left nhdsWithin_le_nhds).congr' (join_from_right h1).symm
  · -- from the left
    by_cases h1 : s = s_b
    · rw [h1, shellAt, ite_eq_left rfl, join_right le_rfl, join_right le_rfl, hP1, show V s_b = √(steep M C R_b) by rw [hVdef]; simp only [hP1],
        ← hR']
      exact ((hu' s_b).continuousAt.tendsto.mono_left nhdsWithin_le_nhds).congr' (join_from_left le_rfl).symm
    · rw [shellAt, ite_eq_right h1, mul_zero, zero_mul, add_zero]
      exact (hbent s h1).continuousAt.tendsto.mono_left nhdsWithin_le_nhds
  · rw [(hbent s h2).deriv]
    rcases lt_or_gt_of_ne (show s ≠ s_b from h2) with h3 | h3
    · rw [ite_eq_left h3, join_left h3, join_left h3, join_left h3, join_left h3]; exact con s h1 h3
    · rw [ite_eq_right (not_lt.mpr h3.le), join_right h3.le, join_right h3.le, join_right h3.le, join_right h3.le, Real.sq_sqrt (hsP s h3.le).le]
      exact constraint_outside M C (h0.trans (hP2 s h3))
  · filter_upwards [Ici_mem_atTop s_b] with s hs using (join_right hs).symm

/-- **With a smooth centre, and a density inside and a shell that are nowhere negative, it meets every hypothesis of T1.** -/
theorem fit_even {M R_b C s_b σ₀ : ℝ} (hM : 0 ≤ M) (h0 : 0 < R_b) (hst : ∀ r, R_b ≤ r → 0 < steep M C r) (hs : 0 < s_b)
    {u u' u'' k₀ ρ₀ : ℝ → ℝ} (hu : ∀ s, HasDerivAt u (u' s) s) (hu' : ∀ s, HasDerivAt u' (u'' s) s) (pos : ∀ s, 0 < s → s < s_b → 0 < u s)
    (con : ∀ s, 0 < s → s < s_b → 2 * (1 - u' s ^ 2) / u s ^ 2 - 4 * u'' s / u s = 6 * k₀ s ^ 2 + 16 * π * ρ₀ s)
    (hR : u s_b = R_b) (hR' : u' s_b = √(steep M C R_b) + 4 * π * σ₀ * R_b) (c0 : u 0 = 0) (c1 : u' 0 = 1)
    (hρ : ∀ s, 0 < s → s < s_b → 0 ≤ ρ₀ s) (hσ : 0 ≤ σ₀) :
    ∃ R R' k ρ : ℝ → ℝ, EvenSlice R R' k ρ (shellAt s_b σ₀) {s_b} ∧ Fitted M R_b C s_b u u' k₀ ρ₀ R R' k ρ := by
  obtain ⟨R, R', k, ρ, h1, F⟩ := fit hM h0 hst hu hu' pos con hR hR'
  have h4 : ∀ᶠ s in 𝓝[>] (0 : ℝ), s < s_b := by filter_upwards [Ioo_mem_nhdsGT hs] with s h using h.2
  refine ⟨R, R', k, ρ, ⟨h1, ?_, ?_, fun s h => ?_, fun s _ => ?_⟩, F⟩
  · have h5 := (hu 0).continuousAt.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0))
    rw [c0] at h5
    exact h5.congr' (by filter_upwards [h4] with s h using (F.inside s h).1.symm)
  · have h5 := (hu' 0).continuousAt.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0))
    rw [c1] at h5
    exact h5.congr' (by filter_upwards [h4] with s h using (F.inside s h).2.1.symm)
  · rcases lt_or_ge s s_b with h5 | h5
    · rw [(F.inside s h5).2.2.2]; exact hρ s h h5
    · rw [F.empty s h5]
  · rw [shellAt]; split_ifs; exacts [hσ, le_rfl]

/-! ## How far the time at the surface lags behind the far time -/

theorem outer_shift (M T C r : ℝ) : outer M T C r = T + outer M 0 C r := by rw [outer, outer]; ring

/-- a slice without pull is t = T outside -/
theorem outer_zero (M T r : ℝ) : outer M T 0 r = T := by
  simp [LCC24.outer, LCC24.slopeS_zero]

section

variable {M R_b : ℝ} (hM : 0 ≤ M) (hb : 2 * M < R_b)
include hM hb

theorem slope_nonneg {C r : ℝ} (hC : 0 ≤ C) (hr : R_b ≤ r) : 0 ≤ slopeS (outα M) (outβ M) C r := by
  rw [LCC24.slope_out hM hb hr]
  have h1 : 0 < r - 2 * M := by linarith
  have h2 : 0 < r := by linarith
  have h3 := Real.sqrt_pos.mpr (LCC24.quart_pos hM hb hr C)
  positivity

/-- **The lag from below:** if the slope of the slice is at least G' from R_b to r, then T - t_b >= G(r) - G(R_b). -/
theorem lag_ge {C : ℝ} (hC : 0 ≤ C) (T : ℝ) {G G' : ℝ → ℝ} {r : ℝ} (hr : R_b ≤ r) (hG : ∀ x, R_b ≤ x → HasDerivAt G (G' x) x)
    (hle : ∀ x, R_b ≤ x → x ≤ r → G' x ≤ slopeS (outα M) (outβ M) C x) : G r - G R_b ≤ T - outer M T C R_b := by
  have hb' : 2 * M < (2 * M + R_b) / 2 := by linarith
  have hd : ∀ x, R_b ≤ x → HasDerivAt (outer M T C) (slopeS (outα M) (outβ M) C x) x := fun x hx =>
    LCC24.outer_deriv hM hb' T C (by linarith)
  have h1 : MonotoneOn (fun x => outer M T C x - G x) (Icc R_b r) :=
    monotoneOn_of_deriv_nonneg (convex_Icc _ _) (fun x hx => ((hd x hx.1).sub (hG x hx.1)).continuousAt.continuousWithinAt)
      (fun x hx => by rw [interior_Icc] at hx; exact ((hd x hx.1.le).fun_sub (hG x hx.1.le)).differentiableAt.differentiableWithinAt)
      fun x hx => by
        rw [interior_Icc] at hx
        rw [((hd x hx.1.le).fun_sub (hG x hx.1.le)).deriv]
        linarith [hle x hx.1.le hx.2.le]
  have h2 : MonotoneOn (outer M T C) (Ici R_b) :=
    monotoneOn_of_deriv_nonneg (convex_Ici _) (fun x hx => (hd x hx).continuousAt.continuousWithinAt)
      (fun x hx => by rw [interior_Ici] at hx; exact (hd x (le_of_lt hx)).differentiableAt.differentiableWithinAt)
      fun x hx => by rw [interior_Ici] at hx; rw [(hd x (le_of_lt hx)).deriv]; exact slope_nonneg hM hb hC (le_of_lt hx)
  have h3 : outer M T C r ≤ T := ge_of_tendsto (LCC24.outer_outside hM hb T C).1.far (by
    filter_upwards [Ici_mem_atTop r] with x hx using h2 (mem_Ici.mpr hr) (mem_Ici.mpr (hr.trans hx)) hx)
  have h4 := h1 (left_mem_Icc.mpr hr) (right_mem_Icc.mpr hr) hr
  simp only at h4
  linarith

/-- a slice with a pull C > 0 is earlier at the surface than far away -/
theorem outer_lt {C : ℝ} (hC : 0 < C) (T : ℝ) : outer M T C R_b < T := by
  have h1 : ∀ x ∈ Icc R_b (R_b + 1), 0 < slopeS (outα M) (outβ M) C x := fun x hx => by
    rw [LCC24.slope_out hM hb hx.1]
    have h2 : 0 < x - 2 * M := by linarith [hx.1]
    have h3 : 0 < x := by linarith [hx.1]
    have h4 := Real.sqrt_pos.mpr (LCC24.quart_pos hM hb hx.1 C)
    positivity
  obtain ⟨m, hm, hmin⟩ := isCompact_Icc.exists_isMinOn (nonempty_Icc.mpr (by linarith : R_b ≤ R_b + 1))
    ((LCC24.slope_out_cont hM hb C).mono fun x hx => hx.1)
  have h2 := lag_ge hM hb hC.le T (G := fun x => slopeS (outα M) (outβ M) C m * x) (G' := fun _ => slopeS (outα M) (outβ M) C m)
    (r := R_b + 1) (by linarith) (fun x _ => ((hasDerivAt_id' x).const_mul _).congr_deriv (by ring)) fun x h3 h4 => hmin ⟨h3, h4⟩
  have h3 := h1 m hm
  linarith

end

end

end LCC27

#print axioms LCC27.steep_slope
#print axioms LCC27.outer_part
#print axioms LCC27.leaves_of_slope
#print axioms LCC27.constraint_outside
#print axioms LCC27.shellAt_zero
#print axioms LCC27.Fitted.leaves
#print axioms LCC27.fit
#print axioms LCC27.fit_even
#print axioms LCC27.outer_shift
#print axioms LCC27.outer_zero
#print axioms LCC27.slope_nonneg
#print axioms LCC27.lag_ge
#print axioms LCC27.outer_lt
