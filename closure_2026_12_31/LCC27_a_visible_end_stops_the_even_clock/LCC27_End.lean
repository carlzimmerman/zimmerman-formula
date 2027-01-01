import LCC27_Outside

/-!
# LCC27, T4: a singular end that can be seen from far stops the even clock

1. If every slice has to cross the surface of the body no later than t0, at a radius between R0 > 2M and Rmax, then no even slice with a smooth
   centre has a far time later than T* = t0 + sqrt(2 M Rmax) / (1 - 2M/R0)^(3/2).
2. Why no later than t0: the first light from the singular end leaves the body at the time t0, at the radius X(t0) > 2M. A slice in the part of
   space-time that the start decides stays under that light. The surface is slower than light, so such a slice crosses it no later than t0; and a
   slice that crosses no later than t0 stays under that light (`under_light_iff`).
3. The bound of LCC24 (`finite_clock_time`) without its named hypothesis, and for one slice alone.
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Real
open LCC24 (outα outβ pullS Outside)

namespace LCC27

noncomputable section

/-- **T\***, the last far time: t0 + sqrt(2 M Rmax) / (1 - 2M/R0)^(3/2) -/
def lastTime (M R₀ Rmax t₀ : ℝ) : ℝ := t₀ + √(2 * M * Rmax) / (1 - 2 * M / R₀) ^ (3 / 2 : ℝ)

variable {M R_b t_b T s_b R₀ Rmax t₀ : ℝ} {R R' k ρ σ f : ℝ → ℝ} {J : Set ℝ}

/-- **T4. Every even slice with a smooth centre that crosses the surface no later than t0, at a radius between R0 > 2M and Rmax, has a far time
T <= T\*.** -/
theorem far_time_le_last (h0 : 2 * M < R₀) (c : Crosses M R_b t_b T) (h1 : R₀ ≤ R_b) (h2 : R_b ≤ Rmax) (h3 : t_b ≤ t₀) :
    T ≤ lastTime M R₀ Rmax t₀ := by
  obtain ⟨R, R', k, ρ, σ, J, f, s_b, h, o⟩ := c
  have hb : 2 * M < R_b := h0.trans_le h1
  have hM := mass_nonneg h o hb
  have hR0 : 0 < R₀ := by linarith
  have h4 := (abs_le.mp (far_time h o hb)).2
  have hw := well_pos hR0 h0
  have h5 : 1 - 2 * M / R₀ ≤ 1 - 2 * M / R_b := by
    have : 2 * M / R_b ≤ 2 * M / R₀ := div_le_div_of_nonneg_left (by linarith) hR0 h1
    linarith
  have h6 : √(2 * M * R_b) / (1 - 2 * M / R_b) ^ (3 / 2 : ℝ) ≤ √(2 * M * Rmax) / (1 - 2 * M / R₀) ^ (3 / 2 : ℝ) := by
    refine div_le_div₀ (Real.sqrt_nonneg _) (Real.sqrt_le_sqrt (by nlinarith)) (Real.rpow_pos_of_pos hw _) ?_
    exact Real.rpow_le_rpow hw.le h5 (by norm_num)
  rw [lastTime]; linarith

/-- **There is none with a later far time.** -/
theorem no_late_slice (h0 : 2 * M < R₀) :
    ¬ ∃ R_b t_b T : ℝ, Crosses M R_b t_b T ∧ R₀ ≤ R_b ∧ R_b ≤ Rmax ∧ t_b ≤ t₀ ∧ lastTime M R₀ Rmax t₀ < T := by
  rintro ⟨R_b, t_b, T, c, h1, h2, h3, h4⟩
  exact absurd (far_time_le_last h0 c h1 h2 h3) (not_le.mpr h4)

/-- **LCC24's finite time without its named hypothesis.** One slice is enough. If it passes the radius r outside the body no later than t0, then
its far time is bounded: nothing is asked of how the clock's rate falls off, of earlier slices or of their lags. -/
theorem finite_clock_time (h : EvenSlice R R' k ρ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) {r : ℝ} (hr : R_b < r)
    (under : f r ≤ t₀) : T ≤ t₀ + √(2 * M * r) / (1 - 2 * M / r) ^ (3 / 2 : ℝ) := by
  have := (abs_le.mp (far_time_at h o hb hr)).2
  linarith

/-! ## The first light from the singular end -/

/-- r* = r + 2M log(r - 2M). Outside 2M, light going out runs along t - r* = const, light coming in along t + r* = const. -/
def star (M r : ℝ) : ℝ := r + 2 * M * log (r - 2 * M)

theorem star_slope {r : ℝ} (h0 : 0 < r) (hr : 2 * M < r) : HasDerivAt (star M) (1 / (1 - 2 * M / r)) r := by
  have h1 : r - 2 * M ≠ 0 := by linarith
  have hw := well_pos h0 hr
  refine ((hasDerivAt_id' r).fun_add ((((hasDerivAt_id' r).sub_const (2 * M)).log h1).const_mul (2 * M))).congr_deriv ?_
  rw [show 1 - 2 * M / r = (r - 2 * M) / r by field_simp]; field_simp; ring

/-- the time light takes from the radius a out to the radius r; negative for r < a -/
def lightTime (M a r : ℝ) : ℝ := star M r - star M a

theorem lightTime_self (M a : ℝ) : lightTime M a a = 0 := sub_self _

theorem lightTime_swap (M a r : ℝ) : lightTime M a r = -lightTime M r a := by rw [lightTime, lightTime]; ring

/-- it is light's: alpha dt = beta dr, that is dt/dr = 1/(1 - 2M/r) -/
theorem lightTime_slope (hM : 0 ≤ M) (a : ℝ) {r : ℝ} (hr : 2 * M < r) :
    HasDerivAt (lightTime M a) (1 / (1 - 2 * M / r)) r ∧ 1 / (1 - 2 * M / r) = outβ M r / outα M r := by
  have hr0 : 0 < r := by linarith
  refine ⟨(star_slope hr0 hr).sub_const _, ?_⟩
  rw [outβ, outα, div_div, ← sq, Real.sq_sqrt (well_pos hr0 hr).le]

/-- **The surface of the body:** at the time t it is at the radius X(t) > 2M, and it is slower than light. -/
structure Surface (M : ℝ) (X X' : ℝ → ℝ) : Prop where
  out : ∀ t, 2 * M < X t
  moves : ∀ t, HasDerivAt X (X' t) t
  slow : ∀ t, |X' t| < 1 - 2 * M / X t

/-- light that leaves the surface stays ahead of it, outward and inward -/
theorem light_ahead (hM : 0 ≤ M) {X X' : ℝ → ℝ} (S : Surface M X X') {t₁ t₂ : ℝ} (h : t₁ < t₂) :
    |lightTime M (X t₁) (X t₂)| < t₂ - t₁ := by
  have hd : ∀ t, HasDerivAt (fun t => lightTime M (X t₁) (X t)) (1 / (1 - 2 * M / X t) * X' t) t := fun t =>
    (lightTime_slope hM (X t₁) (S.out t)).1.comp t (S.moves t)
  have hs : ∀ t, |1 / (1 - 2 * M / X t) * X' t| < 1 := fun t => by
    have hw : 0 < 1 - 2 * M / X t := well_pos (by linarith [S.out t]) (S.out t)
    rw [abs_mul, abs_of_pos (one_div_pos.mpr hw), one_div_mul_eq_div, div_lt_one hw]
    exact S.slow t
  have h1 : StrictAnti fun t => lightTime M (X t₁) (X t) - t := strictAnti_of_deriv_neg fun t => by
    rw [((hd t).fun_sub (hasDerivAt_id' t)).deriv]
    linarith [(abs_lt.mp (hs t)).2]
  have h2 : StrictAnti fun t => -lightTime M (X t₁) (X t) - t := strictAnti_of_deriv_neg fun t => by
    rw [((hd t).fun_neg.fun_sub (hasDerivAt_id' t)).deriv]
    linarith [(abs_lt.mp (hs t)).1]
  have h3 := h1 h
  have h4 := h2 h
  simp only [lightTime_self] at h3 h4
  rw [abs_lt]; constructor <;> linarith

/-- **A slice under the first light crosses the surface before that light leaves it.** The light leaves the surface at the time t0 and runs along
t = t0 + lightTime (X t0) r, r >= X t0. -/
theorem crosses_before_light (hM : 0 ≤ M) {X X' : ℝ → ℝ} (S : Surface M X X') (hf : Outside M (X t_b) T f)
    (ht : Tendsto f (𝓝[>] (X t_b)) (𝓝 t_b))
    (under : ∀ r, X t_b < r → X t₀ ≤ r → f r ≤ t₀ + lightTime M (X t₀) r) : t_b ≤ t₀ := by
  by_contra hcon
  push Not at hcon
  have h1 := abs_lt.mp (light_ahead hM S hcon)
  rcases le_or_gt (X t₀) (X t_b) with h2 | h2
  · have h3 : Tendsto (fun r => t₀ + lightTime M (X t₀) r) (𝓝[>] (X t_b)) (𝓝 (t₀ + lightTime M (X t₀) (X t_b))) :=
      ((lightTime_slope hM (X t₀) (S.out t_b)).1.continuousAt.tendsto.mono_left nhdsWithin_le_nhds).const_add t₀
    have h4 : t_b ≤ t₀ + lightTime M (X t₀) (X t_b) := le_of_tendsto_of_tendsto ht h3 (by
      filter_upwards [self_mem_nhdsWithin] with r hr using under r hr (h2.trans (le_of_lt hr)))
    linarith
  · -- the surface has shrunk: outward from the crossing the slice falls more slowly than light
    have hb : ∀ r, X t_b < r → 2 * M < r := fun r hr => (S.out t_b).trans hr
    have hd : ∀ r, X t_b < r → HasDerivAt (fun r => f r + lightTime M (X t_b) r) (deriv f r + 1 / (1 - 2 * M / r)) r := fun r hr =>
      (hf.diff r hr).hasDerivAt.add (lightTime_slope hM (X t_b) (hb r hr)).1
    have hp : ∀ r, X t_b < r → 0 < deriv f r + 1 / (1 - 2 * M / r) := fun r hr => by
      have hw := well_pos (by linarith [hb r hr]) (hb r hr)
      have ha : 0 < outα M r := Real.sqrt_pos.mpr hw
      have h3 := hf.space r hr
      rw [(lightTime_slope hM (X t_b) (hb r hr)).2]
      have h4 : |deriv f r| < outβ M r / outα M r := by rw [lt_div_iff₀ ha, mul_comm]; exact h3
      linarith [(abs_lt.mp h4).1]
    have hm : StrictMonoOn (fun r => f r + lightTime M (X t_b) r) (Ioi (X t_b)) :=
      strictMonoOn_of_deriv_pos (convex_Ioi _) (fun r hr => (hd r hr).continuousAt.continuousWithinAt) fun r hr => by
        rw [interior_Ioi] at hr
        rw [(hd r hr).deriv]; exact hp r hr
    have h3 : Tendsto (fun r => f r + lightTime M (X t_b) r) (𝓝[>] (X t_b)) (𝓝 (t_b + lightTime M (X t_b) (X t_b))) :=
      ht.add ((lightTime_slope hM (X t_b) (S.out t_b)).1.continuousAt.tendsto.mono_left nhdsWithin_le_nhds)
    have h4 : t_b + lightTime M (X t_b) (X t_b) ≤ f (X t₀) + lightTime M (X t_b) (X t₀) := le_of_tendsto h3 (by
      filter_upwards [Ioo_mem_nhdsGT h2] with r hr using (hm (mem_Ioi.mpr hr.1) (mem_Ioi.mpr h2) hr.2).le)
    have h5 := under (X t₀) h2 le_rfl
    rw [lightTime_self] at h4 h5
    rw [lightTime_swap M (X t_b)] at h4
    linarith

/-- **And the other way round:** a slice that crosses the surface no later than t0 stays under the light that leaves it at t0. -/
theorem under_light (hM : 0 ≤ M) {X X' : ℝ → ℝ} (S : Surface M X X') (hf : Outside M (X t_b) T f)
    (ht : Tendsto f (𝓝[>] (X t_b)) (𝓝 t_b)) (h : t_b ≤ t₀) {r : ℝ} (hr : X t_b < r) : f r ≤ t₀ + lightTime M (X t₀) r := by
  have hb : ∀ r, X t_b < r → 2 * M < r := fun r hr => (S.out t_b).trans hr
  have hd : ∀ r, X t_b < r → HasDerivAt (fun r => lightTime M (X t_b) r - f r) (1 / (1 - 2 * M / r) - deriv f r) r := fun r hr =>
    (lightTime_slope hM (X t_b) (hb r hr)).1.sub (hf.diff r hr).hasDerivAt
  have hm : StrictMonoOn (fun r => lightTime M (X t_b) r - f r) (Ioi (X t_b)) :=
    strictMonoOn_of_deriv_pos (convex_Ioi _) (fun r hr => (hd r hr).continuousAt.continuousWithinAt) fun r hr => by
      rw [interior_Ioi] at hr
      have ha : 0 < outα M r := Real.sqrt_pos.mpr (well_pos (by linarith [hb r hr]) (hb r hr))
      have h1 : |deriv f r| < outβ M r / outα M r := by rw [lt_div_iff₀ ha, mul_comm]; exact hf.space r hr
      rw [(hd r hr).deriv, (lightTime_slope hM (X t_b) (hb r hr)).2]
      linarith [(abs_lt.mp h1).2]
  have h2 : Tendsto (fun r => lightTime M (X t_b) r - f r) (𝓝[>] (X t_b)) (𝓝 (lightTime M (X t_b) (X t_b) - t_b)) :=
    ((lightTime_slope hM (X t_b) (S.out t_b)).1.continuousAt.tendsto.mono_left nhdsWithin_le_nhds).sub ht
  have h3 : lightTime M (X t_b) (X t_b) - t_b ≤ lightTime M (X t_b) r - f r := le_of_tendsto h2 (by
    filter_upwards [Ioo_mem_nhdsGT hr] with x hx using (hm (mem_Ioi.mpr hx.1) (mem_Ioi.mpr hr) hx.2).le)
  have h4 : lightTime M (X t_b) (X t₀) ≤ t₀ - t_b := by
    rcases h.eq_or_lt with h5 | h5
    · rw [h5, lightTime_self, sub_self]
    · exact (abs_lt.mp (light_ahead hM S h5)).2.le
  have h6 : lightTime M (X t_b) r = lightTime M (X t_b) (X t₀) + lightTime M (X t₀) r := by simp only [lightTime]; ring
  rw [lightTime_self] at h3
  linarith

/-- **"The slice stays under the first light" and "it crosses the surface no later than t0" are one and the same.** -/
theorem under_light_iff (hM : 0 ≤ M) {X X' : ℝ → ℝ} (S : Surface M X X') (hf : Outside M (X t_b) T f)
    (ht : Tendsto f (𝓝[>] (X t_b)) (𝓝 t_b)) : (∀ r, X t_b < r → X t₀ ≤ r → f r ≤ t₀ + lightTime M (X t₀) r) ↔ t_b ≤ t₀ :=
  ⟨crosses_before_light hM S hf ht, fun h _ hr _ => under_light hM S hf ht h hr⟩

/-- **A singular end that can be seen from far stops the even clock.** The surface of a round body of mass M moves as it likes, slower than light.
Its first light from a singular end leaves it at the time t0, outside 2M; up to then the surface was at radii between R0 > 2M and Rmax. Then no even
slice with a smooth centre that stays under that light has a far time later than T\*. -/
theorem visible_end {X X' : ℝ → ℝ} (S : Surface M X X') (h0 : 2 * M < R₀) (range : ∀ t ≤ t₀, R₀ ≤ X t ∧ X t ≤ Rmax)
    (h : EvenSlice R R' k ρ σ J) (o : Leaves M (X t_b) t_b T R R' ρ f s_b)
    (under : ∀ r, X t_b < r → X t₀ ≤ r → f r ≤ t₀ + lightTime M (X t₀) r) : T ≤ lastTime M R₀ Rmax t₀ := by
  have hM := mass_nonneg h o (S.out t_b)
  have h1 := crosses_before_light hM S o.even o.time under
  exact far_time_le_last h0 ⟨R, R', k, ρ, σ, J, f, s_b, h, o⟩ (range t_b h1).1 (range t_b h1).2 h1

end

end LCC27

#print axioms LCC27.far_time_le_last
#print axioms LCC27.no_late_slice
#print axioms LCC27.finite_clock_time
#print axioms LCC27.star_slope
#print axioms LCC27.lightTime_self
#print axioms LCC27.lightTime_swap
#print axioms LCC27.lightTime_slope
#print axioms LCC27.light_ahead
#print axioms LCC27.crosses_before_light
#print axioms LCC27.under_light
#print axioms LCC27.under_light_iff
#print axioms LCC27.visible_end
