import LCC27_Fit

/-!
# LCC27, T5: slices that meet every hypothesis

1. Flat space.
2. A ball of even density at the moment of rest: R = a sin(s/a) inside, Schwarzschild's space-time outside, no bending, t = T outside.
3. A hollow thin shell at rest: R' drops there.
4. A ball with a pull C that is not zero: the same shape inside, bent by k = C R^2 / R_b^5, which fits C/R_b^3 at the surface. The density that
   Einstein's constraint then asks for is nowhere negative as long as C^2 <= M R_b^3.
5. A flat inside with all of the bending outside: it has the largest pull that T2 allows, so T2 cannot be made better without asking more.
6. For a surface that moves as it likes, at each time a slice that crosses it there and stays under every later light (`seen_ball`).
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Real
open LCC24 (outα outβ pullS slopeS Outside outer)

namespace LCC27

noncomputable section

/-- **Flat space:** the flat slice t = T, seen from any sphere of radius b. -/
theorem flat_space {b : ℝ} (hb : 0 < b) (T : ℝ) :
    EvenSlice (fun s => s) (fun _ => 1) (fun _ => 0) (fun _ => 0) (fun _ => 0) ∅ ∧
      Leaves 0 b T T (fun s => s) (fun _ => 1) (fun _ => 0) (fun _ => T) b := by
  refine ⟨⟨⟨fun s hs => hs, fun s _ => continuousAt_id, fun s _ _ => hasDerivAt_id' s, fun s _ => tendsto_const_nhds, fun s _ => by simp,
    fun s _ _ => differentiableAt_const _, fun s _ _ => by simp, countable_empty⟩, tendsto_id.mono_left nhdsWithin_le_nhds,
    tendsto_const_nhds, fun _ _ => le_rfl, fun _ _ => le_rfl⟩,
    ⟨hb, rfl, tendsto_const_nhds, ⟨fun r _ => differentiableAt_const T, fun r hr => ?_, fun r _ => ?_, tendsto_const_nhds⟩,
      fun s hs => hs, fun s hs => ?_, fun _ _ => rfl⟩⟩
  · rw [deriv_const, abs_zero, mul_zero]
    simp [LCC24.outβ]
  · exact (hasDerivAt_const r (0 : ℝ)).congr_of_eventuallyEq (Eventually.of_forall fun x => by simp [LCC24.pullS, LCC24.normalS])
  · simp [LCC24.outβ, LCC24.outα]

theorem steep_pos_from {M R_b : ℝ} (h0 : 0 < R_b) (hb : 2 * M < R_b) (C : ℝ) : ∀ r, R_b ≤ r → 0 < steep M C r := fun _ hr =>
  steep_pos (h0.trans_le hr) (hb.trans_le hr) C

/-- **A ball of matter, with any pull C up to C^2 = M R_b^3.** Inside: R = a sin(s/a) with 1/a^2 = 2M/R_b^3 - C^2/R_b^6, the bending
k = C R^2/R_b^5, and the density that the constraint asks for. Outside: the even slice of pull C that goes to the far time T. All hypotheses of
T1 to T4 are met. -/
theorem ball {M R_b C : ℝ} (hM : 0 < M) (hb : 2 * M < R_b) (hC : C ^ 2 ≤ M * R_b ^ 3) (T : ℝ) :
    ∃ (R R' k ρ : ℝ → ℝ) (a s_b : ℝ), 0 < a ∧ 1 / a ^ 2 = 2 * M / R_b ^ 3 - C ^ 2 / R_b ^ 6 ∧
      EvenSlice R R' k ρ (fun _ => 0) {s_b} ∧
      Leaves M R_b (outer M T C R_b) T R R' ρ (outer M T C) s_b ∧
      ∀ s < s_b, R s = a * sin (s / a) ∧ k s = C * R s ^ 2 / R_b ^ 5 ∧ ρ s = 3 / (8 * π) * (1 / a ^ 2 - k s ^ 2) := by
  have h0 : 0 < R_b := by linarith
  set A := 2 * M / R_b ^ 3 - C ^ 2 / R_b ^ 6 with hA
  have hC6 : C ^ 2 / R_b ^ 6 ≤ M / R_b ^ 3 := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    calc C ^ 2 * R_b ^ 3 ≤ M * R_b ^ 3 * R_b ^ 3 := mul_le_mul_of_nonneg_right hC (by positivity)
      _ = _ := by ring
  have hA1 : C ^ 2 / R_b ^ 6 ≤ A := by rw [hA, show 2 * M / R_b ^ 3 = M / R_b ^ 3 + M / R_b ^ 3 by ring]; linarith
  have hA0 : 0 < A := by
    have : 0 < M / R_b ^ 3 := by positivity
    rw [hA, show 2 * M / R_b ^ 3 = M / R_b ^ 3 + M / R_b ^ 3 by ring]; linarith
  set a := 1 / √A with ha
  have hqA := Real.sqrt_pos.mpr hA0
  have ha0 : 0 < a := one_div_pos.mpr hqA
  have ha2 : 1 / a ^ 2 = A := by rw [ha, div_pow, one_pow, Real.sq_sqrt hA0.le, one_div_one_div]
  set x := R_b / a with hx
  have hx0 : 0 < x := div_pos h0 ha0
  have hx2 : 1 - x ^ 2 = steep M C R_b := by
    rw [hx, div_pow, div_eq_mul_one_div, ha2, hA, steep]; field_simp; ring
  have hst := steep_pos h0 hb C
  have hx1 : x ≤ 1 := by nlinarith
  set s_b := a * arcsin x with hsb
  have hsb0 : 0 < s_b := mul_pos ha0 (Real.arcsin_pos.mpr hx0)
  have hsa : s_b / a = arcsin x := by rw [hsb]; field_simp
  have hRb : a * sin (s_b / a) = R_b := by
    rw [hsa, Real.sin_arcsin (by linarith) hx1, hx]; field_simp
  have hang : ∀ s, 0 < s → s ≤ s_b → 0 < s / a ∧ s / a ≤ arcsin x := fun s h1 h2 =>
    ⟨div_pos h1 ha0, by rw [← hsa]; exact div_le_div_of_nonneg_right h2 ha0.le⟩
  have hhalf := Real.arcsin_le_pi_div_two x
  have hsin : ∀ s, 0 < s → s ≤ s_b → 0 < sin (s / a) := fun s h1 h2 => by
    obtain ⟨h3, h4⟩ := hang s h1 h2
    exact Real.sin_pos_of_pos_of_lt_pi h3 (by linarith [pi_pos])
  have hle : ∀ s, 0 < s → s ≤ s_b → a * sin (s / a) ≤ R_b := fun s h1 h2 => by
    obtain ⟨h3, h4⟩ := hang s h1 h2
    rw [← hRb]
    refine mul_le_mul_of_nonneg_left (Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith [pi_pos]) (by rw [hsa]; exact hhalf) ?_) ha0.le
    rw [hsa]; exact h4
  have hd : ∀ s, HasDerivAt (fun s => s / a) (1 / a) s := fun s => (hasDerivAt_id' s).div_const a
  have hu : ∀ s, HasDerivAt (fun s => a * sin (s / a)) (cos (s / a)) s := fun s =>
    (((hd s).sin).const_mul a).congr_deriv (by field_simp)
  have hu' : ∀ s, HasDerivAt (fun s => cos (s / a)) (-(sin (s / a) / a)) s := fun s =>
    ((hd s).cos).congr_deriv (by ring)
  obtain ⟨R, R', k, ρ, h1, F⟩ := fit_even (M := M) (R_b := R_b) (C := C) (s_b := s_b) (σ₀ := 0) hM.le h0 (steep_pos_from h0 hb C) hsb0 hu hu'
    (k₀ := fun s => C * (a * sin (s / a)) ^ 2 / R_b ^ 5)
    (ρ₀ := fun s => 3 / (8 * π) * (1 / a ^ 2 - (C * (a * sin (s / a)) ^ 2 / R_b ^ 5) ^ 2))
    (fun s h1 h2 => mul_pos ha0 (hsin s h1 h2.le)) (fun s h1 h2 => by
      have h3 := hsin s h1 h2.le
      have h4 : 1 - cos (s / a) ^ 2 = sin (s / a) ^ 2 := by rw [← Real.sin_sq_add_cos_sq (s / a)]; ring
      have h5 := pi_pos
      have e : 6 * (C * (a * sin (s / a)) ^ 2 / R_b ^ 5) ^ 2
          + 16 * π * (3 / (8 * π) * (1 / a ^ 2 - (C * (a * sin (s / a)) ^ 2 / R_b ^ 5) ^ 2)) = 6 / a ^ 2 := by field_simp; ring
      rw [e, h4]; field_simp; ring) hRb
    (by rw [hsa, Real.cos_arcsin, hx2]; ring) (by simp) (by simp) (fun s h1 h2 => by
      have h3 := hsin s h1 h2.le
      have h4 := hle s h1 h2.le
      have h5 : 0 ≤ a * sin (s / a) := (mul_pos ha0 h3).le
      have h6 : (C * (a * sin (s / a)) ^ 2 / R_b ^ 5) ^ 2 ≤ C ^ 2 / R_b ^ 6 := by
        have h7 : ((a * sin (s / a)) ^ 2) ^ 2 ≤ (R_b ^ 2) ^ 2 := pow_le_pow_left₀ (by positivity) (pow_le_pow_left₀ h5 h4 2) 2
        rw [div_pow, mul_pow, div_le_div_iff₀ (by positivity) (by positivity)]
        calc C ^ 2 * ((a * sin (s / a)) ^ 2) ^ 2 * R_b ^ 6 ≤ C ^ 2 * (R_b ^ 2) ^ 2 * R_b ^ 6 :=
              mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h7 (sq_nonneg C)) (by positivity)
          _ = _ := by ring
      have h7 : 0 ≤ 1 / a ^ 2 - (C * (a * sin (s / a)) ^ 2 / R_b ^ 5) ^ 2 := by rw [ha2]; linarith
      have := pi_pos
      positivity) le_rfl
  rw [shellAt_zero] at h1
  refine ⟨R, R', k, ρ, a, s_b, ha0, by rw [ha2], h1, F.leaves hM.le h0 hb hsb0 T, fun s hs => ?_⟩
  obtain ⟨h4, -, h5, h6⟩ := F.inside s hs
  exact ⟨h4, by rw [h5, h4], by rw [h6, h5]⟩

/-- **A ball of even density at the moment of rest:** no bending, the density M/(4/3 pi R_b^3) everywhere inside, and t = T at the surface and
all the way out. -/
theorem ball_at_rest {M R_b : ℝ} (hM : 0 < M) (hb : 2 * M < R_b) (T : ℝ) :
    ∃ (R R' k ρ : ℝ → ℝ) (a s_b : ℝ), 0 < a ∧ EvenSlice R R' k ρ (fun _ => 0) {s_b} ∧
      Leaves M R_b T T R R' ρ (fun _ => T) s_b ∧
      ∀ s < s_b, R s = a * sin (s / a) ∧ k s = 0 ∧ ρ s = M / (4 / 3 * π * R_b ^ 3) := by
  have h0 : 0 < R_b := by linarith
  obtain ⟨R, R', k, ρ, a, s_b, h1, h2, h3, h4, h5⟩ := ball hM hb (C := 0) (by rw [zero_pow two_ne_zero]; positivity) T
  have e : outer M T 0 = fun _ => T := funext fun r => outer_zero M T r
  rw [e] at h4
  refine ⟨R, R', k, ρ, a, s_b, h1, h3, h4, fun s hs => ?_⟩
  obtain ⟨h6, h7, h8⟩ := h5 s hs
  have h9 : k s = 0 := by rw [h7]; ring
  refine ⟨h6, h9, ?_⟩
  have := pi_pos
  rw [h8, h9, h2]; field_simp; ring

/-- **A ball with a pull that is not zero.** The time at its surface is not the far time. -/
theorem moving_ball {M R_b : ℝ} (hM : 0 < M) (hb : 2 * M < R_b) (T : ℝ) :
    ∃ C t_b : ℝ, 0 < C ∧ t_b < T ∧ ∃ (R R' k ρ f : ℝ → ℝ) (s_b : ℝ), EvenSlice R R' k ρ (fun _ => 0) {s_b} ∧
      Leaves M R_b t_b T R R' ρ f s_b ∧ ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C := by
  have h0 : 0 < R_b := by linarith
  obtain ⟨C, hC, hC2⟩ : ∃ C > 0, C ^ 2 ≤ M * R_b ^ 3 :=
    ⟨√(M * R_b ^ 3), Real.sqrt_pos.mpr (by positivity), (Real.sq_sqrt (by positivity)).le⟩
  obtain ⟨R, R', k, ρ, a, s_b, -, -, h1, h2, -⟩ := ball hM hb hC2 T
  exact ⟨C, _, hC, outer_lt hM.le hb hC T, R, R', k, ρ, _, s_b, h1, h2, (LCC24.outer_outside hM.le hb T C).2⟩

/-- **A hollow thin shell at rest:** flat space inside, Schwarzschild's outside. R' drops at the shell from 1 to sqrt(1 - 2M/R_b). -/
theorem hollow_shell {M R_b : ℝ} (hM : 0 < M) (hb : 2 * M < R_b) (T : ℝ) :
    ∃ (R R' k ρ : ℝ → ℝ) (σ₀ : ℝ), 0 < σ₀ ∧ 4 * π * σ₀ * R_b = 1 - √(1 - 2 * M / R_b) ∧ EvenSlice R R' k ρ (shellAt R_b σ₀) {R_b} ∧
      Leaves M R_b T T R R' ρ (fun _ => T) R_b ∧ (∀ s < R_b, R s = s ∧ R' s = 1 ∧ k s = 0 ∧ ρ s = 0) ∧ R' R_b = √(1 - 2 * M / R_b) := by
  have h0 : 0 < R_b := by linarith
  have hpi := pi_pos
  have hw := well_pos h0 hb
  have h1 : √(1 - 2 * M / R_b) < 1 := by
    rw [Real.sqrt_lt' one_pos]
    have : 0 < 2 * M / R_b := by positivity
    linarith
  have e : steep M 0 R_b = 1 - 2 * M / R_b := by rw [steep]; ring
  have hσ : 0 < (1 - √(1 - 2 * M / R_b)) / (4 * π * R_b) := div_pos (by linarith) (by positivity)
  have hσ2 : 4 * π * ((1 - √(1 - 2 * M / R_b)) / (4 * π * R_b)) * R_b = 1 - √(1 - 2 * M / R_b) := by field_simp
  obtain ⟨R, R', k, ρ, h2, F⟩ := fit_even (M := M) (R_b := R_b) (C := 0) (s_b := R_b) hM.le h0 (steep_pos_from h0 hb 0) h0 (u := fun s => s)
    (u' := fun _ => 1) (u'' := fun _ => 0) (k₀ := fun _ => 0) (ρ₀ := fun _ => 0) (fun s => hasDerivAt_id' s) (fun s => hasDerivAt_const s 1)
    (fun s h _ => h) (fun s _ _ => by simp) rfl (by rw [hσ2, e]; ring) rfl rfl (fun _ _ _ => le_rfl) hσ.le
  have h3 := F.leaves hM.le h0 hb h0 T
  have e2 : outer M T 0 = fun _ => T := funext fun r => outer_zero M T r
  rw [e2] at h3
  exact ⟨R, R', k, ρ, _, hσ, hσ2, h2, h3, F.inside, by rw [F.slope _ le_rfl, F.surface, e]⟩

/-- **A flat inside, and all of the bending outside:** R = s up to the surface, no matter, no bending; outside the pull C with C^2 = 2 M R_b^3, so that
R' = 1 on both sides. It meets every hypothesis of T1 to T4 and has the largest pull that T2 allows. Nothing was asked of the momentum, so this is
allowed. -/
theorem flat_inside {M R_b C : ℝ} (hM : 0 ≤ M) (h0 : 0 < R_b) (hb : 2 * M < R_b) (hC : C ^ 2 = 2 * M * R_b ^ 3) (T : ℝ) :
    ∃ R R' k ρ : ℝ → ℝ, EvenSlice R R' k ρ (fun _ => 0) {R_b} ∧ Leaves M R_b (outer M T C R_b) T R R' ρ (outer M T C) R_b := by
  have e : steep M C R_b = 1 := by rw [steep, hC]; field_simp; ring
  obtain ⟨R, R', k, ρ, h1, F⟩ := fit_even (M := M) (R_b := R_b) (C := C) (s_b := R_b) (σ₀ := 0) hM h0 (steep_pos_from h0 hb C) h0
    (u := fun s => s) (u' := fun _ => 1) (u'' := fun _ => 0) (k₀ := fun _ => 0) (ρ₀ := fun _ => 0) (fun s => hasDerivAt_id' s)
    (fun s => hasDerivAt_const s 1) (fun s h _ => h) (fun s _ _ => by simp) rfl (by rw [e, Real.sqrt_one]; ring) rfl rfl (fun _ _ _ => le_rfl)
    le_rfl
  rw [shellAt_zero] at h1
  exact ⟨R, R', k, ρ, h1, F.leaves hM h0 hb h0 T⟩

/-- **T4 is not empty:** there are slices that cross in time, and T\* bounds their far times. -/
theorem some_cross {M R_b : ℝ} (hM : 0 < M) (hb : 2 * M < R_b) (t₀ : ℝ) : Crosses M R_b t₀ t₀ ∧ t₀ ≤ lastTime M R_b R_b t₀ := by
  obtain ⟨R, R', k, ρ, a, s_b, -, h1, h2, -⟩ := ball_at_rest hM hb t₀
  have h3 : Crosses M R_b t₀ t₀ := ⟨R, R', k, ρ, _, _, _, s_b, h1, h2⟩
  exact ⟨h3, far_time_le_last hb h3 le_rfl le_rfl le_rfl⟩

/-- **`visible_end` is not empty either, whatever the surface does:** at each time t_b <= t0 there is an even slice with a smooth centre that crosses the
surface at the radius X(t_b), has a later far time, and stays under the light that leaves the surface at t0. -/
theorem seen_ball {M : ℝ} (hM : 0 < M) {X X' : ℝ → ℝ} (S : Surface M X X') {t_b t₀ : ℝ} (h : t_b ≤ t₀) :
    ∃ T : ℝ, t_b < T ∧ ∃ (R R' k ρ f : ℝ → ℝ) (s_b : ℝ), EvenSlice R R' k ρ (fun _ => 0) {s_b} ∧ Leaves M (X t_b) t_b T R R' ρ f s_b ∧
      ∀ r, X t_b < r → X t₀ ≤ r → f r ≤ t₀ + lightTime M (X t₀) r := by
  have hb := S.out t_b
  have h0 : 0 < X t_b := by linarith
  obtain ⟨C, hC, hC2⟩ : ∃ C > 0, C ^ 2 ≤ M * X t_b ^ 3 :=
    ⟨√(M * X t_b ^ 3), Real.sqrt_pos.mpr (by positivity), (Real.sq_sqrt (by positivity)).le⟩
  have h1 : outer M (t_b - outer M 0 C (X t_b)) C (X t_b) = t_b := by rw [outer_shift]; ring
  obtain ⟨R, R', k, ρ, a, s_b, -, -, h2, h3, -⟩ := ball hM hb hC2 (t_b - outer M 0 C (X t_b))
  have h4 := outer_lt hM.le hb hC (t_b - outer M 0 C (X t_b))
  rw [h1] at h3 h4
  exact ⟨_, h4, R, R', k, ρ, _, s_b, h2, h3, fun r hr _ => under_light hM.le S h3.even h3.time h hr⟩

end

end LCC27

#print axioms LCC27.flat_space
#print axioms LCC27.steep_pos_from
#print axioms LCC27.ball
#print axioms LCC27.ball_at_rest
#print axioms LCC27.moving_ball
#print axioms LCC27.hollow_shell
#print axioms LCC27.flat_inside
#print axioms LCC27.some_cross
#print axioms LCC27.seen_ball
