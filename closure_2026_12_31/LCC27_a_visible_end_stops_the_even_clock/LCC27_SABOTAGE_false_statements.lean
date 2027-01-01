import LCC27_Light

/-!
# LCC27, T6: altered statements, each proved FALSE

Nothing in this file is a target. Each theorem that starts with "not" says that a target stops being true when one line or number of it is changed.
1. Without rho >= 0: an inside of negative curvature, R = sinh(C s)/C. No mass, yet any pull; the far time has no bound.
2. Without a smooth centre: the slice of LCC24 that hangs on a point in flat space. The same.
3. With a thin shell of negative density. The same.
4. With a smaller constant in T2 or T3, or with abs(C) <= M R_b: a flat inside, and all of the bending outside. Nothing was asked of the
   momentum, so this is allowed. The better bound of LCC27_Momentum cannot have a smaller constant either: a shell of light.
5. Without a floor R0 above 2M: the far time has no bound, even if every surface is outside 2M. For surfaces inside a hole see LCC27_SABOTAGE_hole.
6. For a body that shines, without a start of its light: the far time has no bound.
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Real
open LCC24 (outα outβ pullS slopeS Outside outer quart)

namespace LCC27.Altered

open LCC27

noncomputable section

/-- `EvenSlice` without its line `density` -/
structure NoDensity (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ) : Prop extends Shape R R' k ρ σ J where
  centre : Tendsto R (𝓝[>] 0) (𝓝 0)
  smooth : Tendsto R' (𝓝[>] 0) (𝓝 1)
  shells : ∀ s, 0 < s → 0 ≤ σ s

/-- `EvenSlice` without its line `smooth` -/
structure NoSmooth (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ) : Prop extends Shape R R' k ρ σ J where
  centre : Tendsto R (𝓝[>] 0) (𝓝 0)
  density : ∀ s, 0 < s → 0 ≤ ρ s
  shells : ∀ s, 0 < s → 0 ≤ σ s

/-- `EvenSlice` without its line `shells` -/
structure NoShells (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ) : Prop extends Shape R R' k ρ σ J where
  centre : Tendsto R (𝓝[>] 0) (𝓝 0)
  smooth : Tendsto R' (𝓝[>] 0) (𝓝 1)
  density : ∀ s, 0 < s → 0 ≤ ρ s

/-! ## Tools: flat space outside the radius 1 -/

theorem steep_one (C : ℝ) : steep 0 C 1 = 1 + C ^ 2 := by rw [steep]; ring

theorem one_lt_root {C : ℝ} (hC : 0 < C) : 1 < √(1 + C ^ 2) := by
  rw [Real.lt_sqrt one_pos.le]; nlinarith

/-- without mass, a strong pull makes the lag as large as one likes -/
theorem big_lag (B : ℝ) : ∃ C > 0, B < -outer 0 0 C 1 := by
  set r := 2 * |B| + 3 with hr
  have hr1 : 1 ≤ r := by have := abs_nonneg B; linarith
  have hr0 : 0 < r := by linarith
  refine ⟨r ^ 2, by positivity, ?_⟩
  have h1 := lag_ge (M := 0) (R_b := 1) le_rfl (by norm_num) (C := r ^ 2) (by positivity) 0 (G := fun x => x / 2) (G' := fun _ => 1 / 2)
    (r := r) hr1 (fun x _ => (hasDerivAt_id' x).div_const 2) fun x hx1 hx2 => by
      have hx0 : 0 < x := by linarith
      rw [LCC24.slope_out le_rfl (by norm_num) hx1]
      have hq := LCC24.quart_pos (M := 0) (b := 1) le_rfl (by norm_num) hx1 (r ^ 2)
      have h2 : √(quart 0 (r ^ 2) x) ≤ 2 * r ^ 2 := by
        rw [Real.sqrt_le_left (by positivity), quart]
        have h3 : x ^ 4 ≤ r ^ 4 := pow_le_pow_left₀ hx0.le hx2 4
        have h4 : 0 ≤ r ^ 4 := by positivity
        nlinarith
      rw [mul_zero, sub_zero, div_le_div_iff₀ two_pos (mul_pos hx0 (Real.sqrt_pos.mpr hq))]
      have := mul_le_mul_of_nonneg_left h2 hx0.le
      linarith
  have h2 := le_abs_self B
  linarith

/-- the far time for which the slice crosses the radius 1 at the time 0 -/
theorem at_zero (C : ℝ) : outer 0 (-outer 0 0 C 1) C 1 = 0 := by rw [outer_shift]; ring

/-! ## 1. Without rho >= 0 -/

/-- R = sinh(C s)/C inside: negative curvature, so the constraint asks for a negative density. Outside: no mass, and the pull C. -/
theorem below_zero {C : ℝ} (hC : 0 < C) (T : ℝ) : ∃ (R R' k ρ : ℝ → ℝ) (s_b : ℝ), NoDensity R R' k ρ (fun _ => 0) {s_b} ∧
    Leaves 0 1 (outer 0 T C 1) T R R' ρ (outer 0 T C) s_b ∧ R' s_b = √(1 + C ^ 2) := by
  have hs : 0 < arsinh C / C := div_pos (Real.arsinh_pos_iff.mpr hC) hC
  have he : C * (arsinh C / C) = arsinh C := by field_simp
  have hd : ∀ s, HasDerivAt (fun s => C * s) C s := fun s => ((hasDerivAt_id' s).const_mul C).congr_deriv (by ring)
  obtain ⟨R, R', k, ρ, h1, F⟩ := fit (M := 0) (R_b := 1) (C := C) (s_b := arsinh C / C) (σ₀ := 0) le_rfl one_pos
    (steep_pos_from one_pos (by norm_num) C) (u := fun s => sinh (C * s) / C) (u' := fun s => cosh (C * s)) (u'' := fun s => C * sinh (C * s))
    (k₀ := fun _ => 0) (ρ₀ := fun _ => -(3 * C ^ 2 / (8 * π)))
    (fun s => ((hd s).sinh.div_const C).congr_deriv (by field_simp)) (fun s => (hd s).cosh.congr_deriv (by ring))
    (fun s h _ => div_pos (Real.sinh_pos_iff.mpr (by positivity)) hC) (fun s h _ => by
      have h6 : 0 < sinh (C * s) := Real.sinh_pos_iff.mpr (by positivity)
      have := pi_pos
      rw [Real.cosh_sq]; field_simp; ring)
    (by simp only [he, Real.sinh_arsinh]; field_simp) (by simp only [he, Real.cosh_arsinh, steep_one]; ring)
  rw [shellAt_zero] at h1
  have h6 : ∀ᶠ s in 𝓝[>] (0 : ℝ), s < arsinh C / C := by filter_upwards [Ioo_mem_nhdsGT hs] with s h using h.2
  refine ⟨R, R', k, ρ, _, ⟨h1, ?_, ?_, fun _ _ => le_rfl⟩, F.leaves le_rfl one_pos (by norm_num) hs T,
    by rw [F.slope _ le_rfl, F.surface, steep_one]⟩
  · have h7 : Tendsto (fun s => sinh (C * s) / C) (𝓝[>] 0) (𝓝 0) := by
      have h8 : Continuous fun s : ℝ => sinh (C * s) / C := (Real.continuous_sinh.comp (continuous_const.mul continuous_id)).div_const C
      have h9 := h8.tendsto 0
      rw [mul_zero, Real.sinh_zero, zero_div] at h9
      exact h9.mono_left nhdsWithin_le_nhds
    exact h7.congr' (by filter_upwards [h6] with s h using (F.inside s h).1.symm)
  · have h7 : Tendsto (fun s => cosh (C * s)) (𝓝[>] 0) (𝓝 1) := by
      have h8 : Continuous fun s : ℝ => cosh (C * s) := Real.continuous_cosh.comp (continuous_const.mul continuous_id)
      have h9 := h8.tendsto 0
      rw [mul_zero, Real.cosh_zero] at h9
      exact h9.mono_left nhdsWithin_le_nhds
    exact h7.congr' (by filter_upwards [h6] with s h using (F.inside s h).2.1.symm)

/-- **T1 without rho >= 0 is false.** -/
theorem not_T1_without_density : ¬ ∀ (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ), NoDensity R R' k ρ σ J → ∀ s, 0 < s → R' s ≤ 1 := fun h => by
  obtain ⟨R, R', k, ρ, s_b, h1, h2, h3⟩ := below_zero one_pos 0
  have h4 := h R R' k ρ _ _ h1 s_b h2.place
  rw [h3] at h4
  exact absurd (one_lt_root one_pos) (not_lt.mpr h4)

/-- **T2 without rho >= 0 is false:** no mass, and yet a pull. -/
theorem not_T2_without_density : ¬ ∀ (M R_b t_b T s_b C : ℝ) (R R' k ρ σ f : ℝ → ℝ) (J : Set ℝ), NoDensity R R' k ρ σ J →
    Leaves M R_b t_b T R R' ρ f s_b → 2 * M < R_b → (∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) → C ^ 2 ≤ 2 * M * R_b ^ 3 := fun h => by
  obtain ⟨R, R', k, ρ, s_b, h1, h2, -⟩ := below_zero one_pos 0
  have h3 := h 0 1 _ 0 s_b 1 R R' k ρ _ _ _ h1 h2 (by norm_num) (LCC24.outer_outside le_rfl (by norm_num) 0 1).2
  norm_num at h3

/-- **T3 and T4 without rho >= 0 are false:** with no mass, a slice can cross the radius 1 at the time 0 and have any far time. -/
theorem not_T4_without_density : ¬ ∃ B : ℝ, ∀ (T s_b : ℝ) (R R' k ρ σ f : ℝ → ℝ) (J : Set ℝ), NoDensity R R' k ρ σ J →
    Leaves 0 1 0 T R R' ρ f s_b → T ≤ B := by
  rintro ⟨B, h⟩
  obtain ⟨C, hC, hB⟩ := big_lag B
  obtain ⟨R, R', k, ρ, s_b, h1, h2, -⟩ := below_zero hC (-outer 0 0 C 1)
  rw [at_zero] at h2
  exact absurd (h _ s_b R R' k ρ _ _ _ h1 h2) (not_le.mpr hB)

/-! ## 2. Without a smooth centre -/

/-- **The slice that hangs on a point in flat space:** no mass, no matter, the pull C > 0 all the way in. Near the point R' grows without limit. -/
theorem hung {C : ℝ} (hC : 0 < C) (T : ℝ) : ∃ (R R' k : ℝ → ℝ) (s_b : ℝ), NoSmooth R R' k (fun _ => 0) (fun _ => 0) ∅ ∧
    Leaves 0 1 (outer 0 T C 1) T R R' (fun _ => 0) (outer 0 T C) s_b := by
  have hq : ∀ r : ℝ, 0 < r ^ 4 + C ^ 2 := fun r => by positivity
  have hc : Continuous fun r : ℝ => r ^ 2 / √(r ^ 4 + C ^ 2) :=
    (continuous_pow 2).div ((continuous_pow 4).add continuous_const).sqrt fun r => (Real.sqrt_pos.mpr (hq r)).ne'
  have hpos : ∀ r : ℝ, r ≠ 0 → 0 < r ^ 2 / √(r ^ 4 + C ^ 2) := fun r hr => div_pos (by positivity) (Real.sqrt_pos.mpr (hq r))
  have hC1 : 0 < √(1 + C ^ 2) := Real.sqrt_pos.mpr (by positivity)
  obtain ⟨P, hPc, hPm, hP0, hPt, hPd⟩ := length_backwards hc hpos (c := 1 / √(1 + C ^ 2)) (one_div_pos.mpr hC1) (fun r hr => by
    have h1 : 1 ≤ r ^ 2 := by rw [← sq_abs]; nlinarith
    rw [div_le_div_iff₀ hC1 (Real.sqrt_pos.mpr (hq r)), one_mul, Real.sqrt_le_left (by positivity), mul_pow, Real.sq_sqrt (by positivity)]
    nlinarith [sq_nonneg C, mul_le_mul_of_nonneg_left (show 1 ≤ r ^ 4 by nlinarith) (sq_nonneg C)]) 0 0
  have hP : ∀ s, 0 < s → 0 < P s := fun s hs => by rw [← hP0]; exact hPm hs
  have hst : ∀ s, 0 < s → 0 < steep 0 C (P s) := fun s hs => steep_pos (hP s hs) (by rw [mul_zero]; exact hP s hs) C
  have hd : ∀ s, 0 < s → HasDerivAt P (√(steep 0 C (P s))) s := fun s hs => by
    have h1 := hP s hs
    have h2 := hPd s (hpos _ h1.ne').ne'
    have h3 : (P s ^ 2 / √(P s ^ 4 + C ^ 2))⁻¹ = √(steep 0 C (P s)) := by
      rw [inv_div, show steep 0 C (P s) = (P s ^ 4 + C ^ 2) / (P s ^ 2) ^ 2 by rw [steep]; field_simp; ring, Real.sqrt_div (hq _).le,
        Real.sqrt_sq (by positivity)]
    rwa [h3] at h2
  have hV : ∀ s, 0 < s → HasDerivAt (fun s => √(steep 0 C (P s))) ((2 * 0 / P s ^ 2 - 4 * C ^ 2 / P s ^ 5) / 2) s := fun s hs => by
    refine (((steep_slope 0 C (hP s hs)).comp s (hd s hs)).sqrt (hst s hs).ne').congr_deriv ?_
    have h2 := Real.sqrt_pos.mpr (hst s hs)
    simp only [Function.comp_apply]
    field_simp
  obtain ⟨s_b, hsb, hsb1⟩ : ∃ s_b, 0 < s_b ∧ P s_b = 1 := by
    obtain ⟨N, hN1, hN0⟩ := ((hPt.eventually_ge_atTop 1).and (eventually_ge_atTop 0)).exists
    obtain ⟨s, hs, hs1⟩ := intermediate_value_Icc hN0 hPc.continuousOn ⟨by rw [hP0]; exact zero_le_one, hN1⟩
    refine ⟨s, lt_of_le_of_ne hs.1 fun e => ?_, hs1⟩
    rw [← e, hP0] at hs1; exact zero_ne_one hs1
  refine ⟨P, fun s => √(steep 0 C (P s)), fun s => C / P s ^ 3, s_b,
    ⟨⟨hP, fun s _ => hPc.continuousAt, fun s h _ => hd s h, fun s h => (hV s h).continuousAt.tendsto.mono_left nhdsWithin_le_nhds,
      fun s h => ?_, fun s h _ => (hV s h).differentiableAt, fun s h _ => ?_, countable_empty⟩, ?_, fun _ _ => le_rfl, fun _ _ => le_rfl⟩,
    leaves_of_slope le_rfl one_pos (by norm_num) hsb hsb1 (fun s h => by rw [← hsb1]; exact hPm h) (fun _ _ => rfl) (fun _ _ => rfl) T⟩
  · rw [mul_zero, zero_mul, add_zero]; exact (hV s h).continuousAt.tendsto.mono_left nhdsWithin_le_nhds
  · rw [(hV s h).deriv, Real.sq_sqrt (hst s h).le]; exact constraint_outside 0 C (hP s h)
  · have := hPc.tendsto 0
    rw [hP0] at this
    exact this.mono_left nhdsWithin_le_nhds

/-- **T2 without a smooth centre is false.** -/
theorem not_T2_without_centre : ¬ ∀ (M R_b t_b T s_b C : ℝ) (R R' k ρ σ f : ℝ → ℝ) (J : Set ℝ), NoSmooth R R' k ρ σ J →
    Leaves M R_b t_b T R R' ρ f s_b → 2 * M < R_b → (∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) → C ^ 2 ≤ 2 * M * R_b ^ 3 := fun h => by
  obtain ⟨R, R', k, s_b, h1, h2⟩ := hung one_pos 0
  have h3 := h 0 1 _ 0 s_b 1 R R' k _ _ _ _ h1 h2 (by norm_num) (LCC24.outer_outside le_rfl (by norm_num) 0 1).2
  norm_num at h3

/-- **T3 and T4 without a smooth centre are false:** slices that hang on a point have any far time. T4 does not speak of them. -/
theorem not_T4_without_centre : ¬ ∃ B : ℝ, ∀ (T s_b : ℝ) (R R' k ρ σ f : ℝ → ℝ) (J : Set ℝ), NoSmooth R R' k ρ σ J →
    Leaves 0 1 0 T R R' ρ f s_b → T ≤ B := by
  rintro ⟨B, h⟩
  obtain ⟨C, hC, hB⟩ := big_lag B
  obtain ⟨R, R', k, s_b, h1, h2⟩ := hung hC (-outer 0 0 C 1)
  rw [at_zero] at h2
  exact absurd (h _ s_b R R' k _ _ _ _ h1 h2) (not_le.mpr hB)

/-! ## 3. With a shell of negative density -/

/-- flat space inside and outside, and at the radius 1 a shell of negative density, at which R' jumps up from 1 to sqrt(1 + C^2) -/
theorem negative_shell {C : ℝ} (hC : 0 < C) (T : ℝ) : ∃ (R R' k ρ : ℝ → ℝ) (σ₀ : ℝ), σ₀ < 0 ∧ NoShells R R' k ρ (shellAt 1 σ₀) {1} ∧
    Leaves 0 1 (outer 0 T C 1) T R R' ρ (outer 0 T C) 1 ∧ R' 1 = √(1 + C ^ 2) := by
  have hpi := pi_pos
  obtain ⟨R, R', k, ρ, h1, F⟩ := fit (M := 0) (R_b := 1) (C := C) (s_b := 1) (σ₀ := (1 - √(1 + C ^ 2)) / (4 * π)) le_rfl
    one_pos (steep_pos_from one_pos (by norm_num) C) (u := fun s => s) (u' := fun _ => 1) (u'' := fun _ => 0) (k₀ := fun _ => 0)
    (ρ₀ := fun _ => 0) (fun s => hasDerivAt_id' s) (fun s => hasDerivAt_const s 1) (fun s h _ => h) (fun s _ _ => by simp) rfl
    (by rw [steep_one]; field_simp; ring)
  have h6 : ∀ᶠ s in 𝓝[>] (0 : ℝ), s < 1 := by filter_upwards [Ioo_mem_nhdsGT one_pos] with s h using h.2
  refine ⟨R, R', k, ρ, _, div_neg_of_neg_of_pos (by linarith [one_lt_root hC]) (by positivity), ⟨h1, ?_, ?_, fun s _ => ?_⟩,
    F.leaves le_rfl one_pos (by norm_num) one_pos T, by rw [F.slope 1 le_rfl, F.surface, steep_one]⟩
  · exact (tendsto_id.mono_left nhdsWithin_le_nhds).congr' (by filter_upwards [h6] with s h using (F.inside s h).1.symm)
  · exact tendsto_const_nhds.congr' (by filter_upwards [h6] with s h using (F.inside s h).2.1.symm)
  · rcases lt_or_ge s 1 with h8 | h8
    · rw [(F.inside s h8).2.2.2]
    · rw [F.empty s h8]

/-- **T1 with shells of any sign is false.** -/
theorem not_T1_without_shells : ¬ ∀ (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ), NoShells R R' k ρ σ J → ∀ s, 0 < s → R' s ≤ 1 := fun h => by
  obtain ⟨R, R', k, ρ, σ₀, -, h1, -, h3⟩ := negative_shell one_pos 0
  have h4 := h R R' k ρ _ _ h1 1 one_pos
  rw [h3] at h4
  exact absurd (one_lt_root one_pos) (not_lt.mpr h4)

/-- **T3 and T4 with shells of any sign are false.** -/
theorem not_T4_without_shells : ¬ ∃ B : ℝ, ∀ (T s_b : ℝ) (R R' k ρ σ f : ℝ → ℝ) (J : Set ℝ), NoShells R R' k ρ σ J →
    Leaves 0 1 0 T R R' ρ f s_b → T ≤ B := by
  rintro ⟨B, h⟩
  obtain ⟨C, hC, hB⟩ := big_lag B
  obtain ⟨R, R', k, ρ, σ₀, -, h1, h2, -⟩ := negative_shell hC (-outer 0 0 C 1)
  rw [at_zero] at h2
  exact absurd (h _ 1 R R' k ρ _ _ _ h1 h2) (not_le.mpr hB)

/-! ## 4. Smaller constants, a wrong power -/

/-- **T2 with any constant below 2 is false.** -/
theorem not_T2_smaller {c : ℝ} (hc : c < 2) : ¬ ∀ (M R_b t_b T s_b C : ℝ) (R R' k ρ σ f : ℝ → ℝ) (J : Set ℝ), EvenSlice R R' k ρ σ J →
    Leaves M R_b t_b T R R' ρ f s_b → 2 * M < R_b → (∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) → C ^ 2 ≤ c * M * R_b ^ 3 := fun h => by
  have h0 : √(54 : ℝ) ^ 2 = 54 := Real.sq_sqrt (by norm_num)
  obtain ⟨R, R', k, ρ, h1, h2⟩ := flat_inside (M := 1) (R_b := 3) (C := √54) one_pos.le (by norm_num) (by norm_num) (by rw [h0]; norm_num) 0
  have h3 := h 1 3 _ 0 _ √54 R R' k ρ _ _ _ h1 h2 (by norm_num) (LCC24.outer_outside one_pos.le (by norm_num) 0 _).2
  rw [h0] at h3
  linarith

/-- **"abs(C) <= M R_b" is false** as long as nothing is asked of the momentum. -/
theorem not_T2_mass_times_radius : ¬ ∀ (M R_b t_b T s_b C : ℝ) (R R' k ρ σ f : ℝ → ℝ) (J : Set ℝ), EvenSlice R R' k ρ σ J →
    Leaves M R_b t_b T R R' ρ f s_b → 2 * M < R_b → (∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) → |C| ≤ M * R_b := fun h => by
  have h0 : √(54 : ℝ) ^ 2 = 54 := Real.sq_sqrt (by norm_num)
  obtain ⟨R, R', k, ρ, h1, h2⟩ := flat_inside (M := 1) (R_b := 3) (C := √54) one_pos.le (by norm_num) (by norm_num) (by rw [h0]; norm_num) 0
  have h3 := h 1 3 _ 0 _ √54 R R' k ρ _ _ _ h1 h2 (by norm_num) (LCC24.outer_outside one_pos.le (by norm_num) 0 _).2
  have h4 := pow_le_pow_left₀ (abs_nonneg _) h3 2
  rw [sq_abs, h0] at h4
  norm_num at h4

/-- for a surface at the radius 1, the lag is at least C / sqrt(1 + C^2) -/
theorem lag_low {m C : ℝ} (hm : 0 ≤ m) (hb : 2 * m < 1) (hC : 0 ≤ C) (T : ℝ) : C / √(1 + C ^ 2) ≤ T - outer m T C 1 := by
  have h4 : ∀ r : ℝ, 1 ≤ r → C / √(1 + C ^ 2) * (1 - 1 / r) ≤ T - outer m T C 1 := fun r hr => by
    have h5 := lag_ge hm hb hC T (G := fun x => C / √(1 + C ^ 2) * (1 - 1 / x)) (G' := fun x => C / √(1 + C ^ 2) * (1 / x ^ 2)) (r := r) hr
      (fun x hx => by
        have hx0 : x ≠ 0 := by linarith
        have h6 := ((hasDerivAt_inv hx0).const_sub 1).const_mul (C / √(1 + C ^ 2))
        simpa [one_div] using h6) fun x hx _ => by
        have hx0 : 0 < x := by linarith
        have hx2 : 0 < x - 2 * m := by linarith
        rw [LCC24.slope_out hm hb hx]
        have h6 : √(quart m C x) ≤ x ^ 2 * √(1 + C ^ 2) := by
          rw [Real.sqrt_le_left (by positivity), mul_pow, Real.sq_sqrt (by positivity), quart]
          have h7 := mul_le_mul_of_nonneg_right (show 1 ≤ x ^ 4 from one_le_pow₀ hx) (sq_nonneg C)
          have h8 : 0 ≤ x ^ 3 * m := by positivity
          linarith
        have h7 := Real.sqrt_pos.mpr (LCC24.quart_pos hm hb hx C)
        calc C / √(1 + C ^ 2) * (1 / x ^ 2) = C * x / (x * (x ^ 2 * √(1 + C ^ 2))) := by field_simp
          _ ≤ C * x / ((x - 2 * m) * √(quart m C x)) := by
            refine div_le_div_of_nonneg_left (by positivity) (by positivity) ?_
            exact mul_le_mul (by linarith) h6 h7.le hx0.le
    simpa using h5
  have h6 : Tendsto (fun r : ℝ => C / √(1 + C ^ 2) * (1 - 1 / r)) atTop (𝓝 (C / √(1 + C ^ 2) * (1 - 0))) :=
    ((tendsto_const_nhds.div_atTop tendsto_id).const_sub 1).const_mul _
  rw [sub_zero, mul_one] at h6
  exact le_of_tendsto h6 (by filter_upwards [Ici_mem_atTop 1] with r hr using h4 r hr)

/-- for a small enough mass m, c sqrt(1 + 2m) < (1 - 2m)^(3/2) -/
theorem small_mass {c : ℝ} (hc : c < 1) : ∃ m : ℝ, 0 < m ∧ 2 * m < 1 ∧ c * √(1 + 2 * m) < (1 - 2 * m) ^ (3 / 2 : ℝ) := by
  have h1 : Tendsto (fun m : ℝ => c * √(1 + 2 * m)) (𝓝[>] 0) (𝓝 (c * √(1 + 2 * 0))) :=
    ((by fun_prop : Continuous fun m : ℝ => c * √(1 + 2 * m)).tendsto 0).mono_left nhdsWithin_le_nhds
  have h2 : Tendsto (fun m : ℝ => (1 - 2 * m) ^ (3 / 2 : ℝ)) (𝓝[>] 0) (𝓝 ((1 - 2 * 0) ^ (3 / 2 : ℝ))) :=
    ((continuous_const.sub (continuous_const.mul continuous_id)).rpow_const (fun _ => Or.inr (by norm_num))).tendsto 0
      |>.mono_left nhdsWithin_le_nhds
  have h3 : c * √(1 + 2 * 0) < (1 - 2 * 0) ^ (3 / 2 : ℝ) := by simpa using hc
  obtain ⟨m, h4, h5⟩ := ((h1.eventually_lt h2 h3).and (Ioo_mem_nhdsGT (by norm_num : (0 : ℝ) < 1 / 4))).exists
  exact ⟨m, h5.1, by linarith [h5.2], h4⟩

/-- **T3 with any constant below 1 in front is false:** for a small mass the flat inside comes as near to the bound as one likes. -/
theorem not_T3_smaller {c : ℝ} (hc : c < 1) : ¬ ∀ (M R_b t_b T s_b : ℝ) (R R' k ρ σ f : ℝ → ℝ) (J : Set ℝ), EvenSlice R R' k ρ σ J →
    Leaves M R_b t_b T R R' ρ f s_b → 2 * M < R_b → |T - t_b| ≤ c * (√(2 * M * R_b) / (1 - 2 * M / R_b) ^ (3 / 2 : ℝ)) := fun h => by
  obtain ⟨m, hm0, hm1, hm⟩ := small_mass hc
  have hC : 0 < √(2 * m) := Real.sqrt_pos.mpr (by linarith)
  have hC2 : √(2 * m) ^ 2 = 2 * m := Real.sq_sqrt (by linarith)
  obtain ⟨R, R', k, ρ, h1, h2⟩ := flat_inside (M := m) (R_b := 1) (C := √(2 * m)) hm0.le one_pos hm1 (by rw [hC2]; ring) 0
  have h6 := (lag_low hm0.le hm1 hC.le 0).trans ((le_abs_self _).trans (h m 1 _ 0 _ R R' k ρ _ _ _ h1 h2 hm1))
  have hw : (0 : ℝ) < (1 - 2 * m) ^ (3 / 2 : ℝ) := Real.rpow_pos_of_pos (by linarith) _
  rw [hC2, mul_one, div_one, ← mul_div_assoc, div_le_div_iff₀ (Real.sqrt_pos.mpr (by linarith)) hw] at h6
  have h7 := mul_lt_mul_of_pos_left hm hC
  linarith

/-- **The better bound cannot have a smaller constant either.** With the momentum held by the energy, abs(T - t_b) <= c M / (1 - 2M/R_b)^(3/2) is false
for any c below 1: a shell of light of small mass. -/
theorem not_mass_bound_smaller {c : ℝ} (hc : c < 1) : ¬ ∀ (M R_b t_b T s_b : ℝ) (R R' k j ρ τ σ f : ℝ → ℝ) (J : Set ℝ), EvenSlice R R' k ρ σ J →
    Held R R' k j ρ τ σ J → Leaves M R_b t_b T R R' ρ f s_b → 2 * M < R_b → |T - t_b| ≤ c * (M / (1 - 2 * M / R_b) ^ (3 / 2 : ℝ)) := fun h => by
  obtain ⟨m, hm0, hm1, hm⟩ := small_mass (max_lt hc one_pos)
  obtain ⟨R, R', k, ρ, h1, h2, F⟩ := light_shell (M := m) (R_b := 1) (C := m) hm0 (by linarith) (by rw [abs_of_pos hm0, mul_one])
    (steep_pos_from one_pos hm1 m)
  have h6 := (lag_low hm0.le hm1 hm0.le 0).trans ((le_abs_self _).trans
    (h m 1 _ 0 _ R R' k _ ρ _ _ _ _ h1 h2 (F.leaves hm0.le one_pos hm1 one_pos 0) hm1))
  have hw : (0 : ℝ) < (1 - 2 * m) ^ (3 / 2 : ℝ) := Real.rpow_pos_of_pos (by linarith) _
  rw [div_one, ← mul_div_assoc, div_le_div_iff₀ (Real.sqrt_pos.mpr (by positivity)) hw] at h6
  have h7 : c * √(1 + m ^ 2) ≤ max c 0 * √(1 + 2 * m) :=
    mul_le_mul (le_max_left c 0) (Real.sqrt_le_sqrt (by nlinarith)) (Real.sqrt_nonneg _) (le_max_right c 0)
  have h8 := mul_lt_mul_of_pos_left (h7.trans_lt hm) hm0
  linarith

/-! ## 5. Without a floor above 2M -/

/-- **T4 without the floor R0 > 2M is false:** if the surface may be as near to 2M as it likes, slices that cross it at the time 0 have any far time. -/
theorem not_T4_without_floor : ¬ ∃ B : ℝ, ∀ R_b t_b T : ℝ, Crosses 1 R_b t_b T → 2 < R_b → R_b ≤ 3 → t_b ≤ 0 → T ≤ B := by
  rintro ⟨B, h⟩
  set δ := exp (-(9 / 8 * (|B| + 1))) with hδ
  have hδ0 : 0 < δ := exp_pos _
  have hδ1 : δ ≤ 1 := by rw [hδ, exp_le_one_iff]; have := abs_nonneg B; linarith
  set b := 2 + δ with hb
  have hb2 : 2 * (1 : ℝ) < b := by linarith
  have hb3 : b ≤ 3 := by linarith
  have hb0 : 0 < b := by linarith
  have hC2 : √(2 * b ^ 3) ^ 2 = 2 * b ^ 3 := Real.sq_sqrt (by positivity)
  have h4 : 4 ≤ √(2 * b ^ 3) := by
    refine Real.le_sqrt_of_sq_le ?_
    have : (2 : ℝ) ^ 3 ≤ b ^ 3 := pow_le_pow_left₀ two_pos.le (by linarith) 3
    linarith
  obtain ⟨R, R', k, ρ, h1, h2⟩ := flat_inside (M := 1) (R_b := b) (C := √(2 * b ^ 3)) one_pos.le hb0 hb2 (by rw [hC2]; ring)
    (-outer 1 0 √(2 * b ^ 3) b)
  have h3 : outer 1 (-outer 1 0 √(2 * b ^ 3) b) √(2 * b ^ 3) b = 0 := by rw [outer_shift]; ring
  rw [h3] at h2
  have h5 := h b 0 _ ⟨R, R', k, ρ, _, _, _, _, h1, h2⟩ (by linarith) hb3 le_rfl
  have h6 := lag_ge one_pos.le hb2 (C := √(2 * b ^ 3)) (by linarith) 0 (G := fun x => 8 / 9 * log (x - 2)) (G' := fun x => 8 / 9 * (1 / (x - 2)))
    (r := 3) hb3 (fun x hx => (((hasDerivAt_id' x).sub_const 2).log (by linarith : x - 2 ≠ 0)).const_mul (8 / 9)) fun x hx1 hx2 => by
      have hx0 : 0 < x := by linarith
      have hx3 : 0 < x - 2 := by linarith
      rw [LCC24.slope_out one_pos.le hb2 hx1, mul_one]
      have hq := Real.sqrt_pos.mpr (LCC24.quart_pos one_pos.le hb2 hx1 √(2 * b ^ 3))
      have h7 : √(quart 1 √(2 * b ^ 3) x) ≤ 9 := by
        rw [Real.sqrt_le_left (by norm_num), quart, hC2]
        have h8 : x ^ 3 ≤ 3 ^ 3 := pow_le_pow_left₀ hx0.le hx2 3
        have h9 : b ^ 3 ≤ 3 ^ 3 := pow_le_pow_left₀ hb0.le hb3 3
        have h10 : x ^ 3 * (x - 2 * 1) ≤ 27 * 1 := mul_le_mul (by linarith) (by linarith) (by linarith) (by norm_num)
        linarith
      rw [← mul_div_assoc, mul_one, div_le_div_iff₀ hx3 (mul_pos hx3 hq)]
      have h8 : 8 ≤ √(2 * b ^ 3) * x := by nlinarith
      have h9 := mul_le_mul_of_nonneg_left h7 hx3.le
      have h10 := mul_le_mul_of_nonneg_right h8 hx3.le
      nlinarith
  have h7 : b - 2 = δ := by rw [hb]; ring
  rw [show (3 : ℝ) - 2 = 1 by norm_num, Real.log_one, h7, hδ, Real.log_exp] at h6
  have := le_abs_self B
  linarith

/-- **"T <= t0" is false:** the far time can be later than the last crossing. -/
theorem not_T4_at_once : ¬ ∀ M R₀ Rmax t₀ R_b t_b T : ℝ, 2 * M < R₀ → Crosses M R_b t_b T → R₀ ≤ R_b → R_b ≤ Rmax → t_b ≤ t₀ → T ≤ t₀ := fun h => by
  obtain ⟨C, t_b, -, h1, R, R', k, ρ, f, s_b, h2, h3, -⟩ := moving_ball (M := 1) (R_b := 3) one_pos (by norm_num) 0
  exact absurd (h 1 3 3 t_b 3 t_b 0 (by norm_num) ⟨R, R', k, ρ, _, _, f, s_b, h2, h3⟩ le_rfl le_rfl le_rfl) (not_le.mpr h1)

/-- **T1 with "<" is false:** in flat space R' = 1. -/
theorem not_T1_strict : ¬ ∀ (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ), EvenSlice R R' k ρ σ J → ∀ s, 0 < s → R' s < 1 := fun h =>
  lt_irrefl _ (h _ _ _ _ _ _ (flat_space one_pos 0).1 1 one_pos)

/-! ## 6. A body that shines, without a start of its light -/

/-- **`far_time_lit` without a start of the light is false.** M = 1; the slices leave the body at the radius 3 on the ray u = 0. If the first light that the
body ever sent may be as early as one likes, they have any far time. -/
theorem not_lit_without_start : ¬ ∃ B : ℝ, ∀ (R R' k j ρ τ σ u u' f : ℝ → ℝ) (J : Set ℝ) (T s_b s_e : ℝ), EvenSlice R R' k ρ σ J →
    Held R R' k j ρ τ σ J → Lit R R' k u u' J s_b s_e → Leaves 1 (R s_e) (u s_e + star 1 (R s_e)) T R R' ρ f s_e → R s_b = 3 → u s_b = 0 →
    T ≤ B := by
  rintro ⟨B, h⟩
  have h1 := Real.add_one_le_exp (|B| + 1)
  have h2 := abs_nonneg B
  obtain ⟨R, R', k, j, ρ, τ, σ, u, u', f, J, T, s_b, s_e, a1, a2, a3, a4, a5, -, a7, -, a9⟩ :=
    shell_going_out (M := 1) (R_b := 3) (R_e := 2 + exp (|B| + 1)) one_pos (by norm_num) (by linarith) 0
  have h3 := h R R' k j ρ τ σ u u' f J T s_b s_e a1 a2 a3 a4 a5 a7
  rw [show 2 + exp (|B| + 1) - 2 * 1 = exp (|B| + 1) by ring, Real.log_exp] at a9
  have h4 := le_abs_self B
  linarith

end

end LCC27.Altered

#print axioms LCC27.Altered.steep_one
#print axioms LCC27.Altered.one_lt_root
#print axioms LCC27.Altered.big_lag
#print axioms LCC27.Altered.at_zero
#print axioms LCC27.Altered.below_zero
#print axioms LCC27.Altered.not_T1_without_density
#print axioms LCC27.Altered.not_T2_without_density
#print axioms LCC27.Altered.not_T4_without_density
#print axioms LCC27.Altered.hung
#print axioms LCC27.Altered.not_T2_without_centre
#print axioms LCC27.Altered.not_T4_without_centre
#print axioms LCC27.Altered.negative_shell
#print axioms LCC27.Altered.not_T1_without_shells
#print axioms LCC27.Altered.not_T4_without_shells
#print axioms LCC27.Altered.not_T2_smaller
#print axioms LCC27.Altered.not_T2_mass_times_radius
#print axioms LCC27.Altered.lag_low
#print axioms LCC27.Altered.small_mass
#print axioms LCC27.Altered.not_T3_smaller
#print axioms LCC27.Altered.not_mass_bound_smaller
#print axioms LCC27.Altered.not_T4_without_floor
#print axioms LCC27.Altered.not_T4_at_once
#print axioms LCC27.Altered.not_T1_strict
#print axioms LCC27.Altered.not_lit_without_start
