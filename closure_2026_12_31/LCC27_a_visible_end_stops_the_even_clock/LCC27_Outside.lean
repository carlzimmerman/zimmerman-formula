import LCC27_Slice
import LCC24_Meeting

/-!
# LCC27, T2 and T3: what an even slice can do outside the body

Outside, space-time is Schwarzschild's: ds^2 = -(1 - 2M/r) dt^2 + dr^2/(1 - 2M/r) + r^2 (round part), and the slice is an even slice
t = f(r) in the sense of LCC24 (`Outside`, `pullS`), with one number C, its pull. There R'^2 = 1 - 2M/R + C^2/R^4. At the surface R' <= 1 by T1,
so C^2 <= 2 M R_b^3. That bounds the time between the surface and the far end.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Real
open LCC24 (outα outβ pullS slopeS Outside outer quart)

namespace LCC27

noncomputable section

/-- **Outside the body.** At the place `s_b` the slice crosses the sphere of radius `R_b` around a round body of mass `M`, at the time `t_b`
(the surface of the body, or any sphere around it). From there on space is empty, space-time is Schwarzschild's, and the slice is a graph
t = f(r), r > R_b, that is even in the sense of LCC24 (`Outside`: the pull `pullS` has the slope zero) and goes to the time `T` far away.
`length`: s goes on to be the length of the slice, ds = sqrt(beta^2 - alpha^2 f'^2) dr. -/
structure Leaves (M R_b t_b T : ℝ) (R R' ρ f : ℝ → ℝ) (s_b : ℝ) : Prop where
  place : 0 < s_b
  radius : R s_b = R_b
  time : Tendsto f (𝓝[>] R_b) (𝓝 t_b)
  even : Outside M R_b T f
  outward : ∀ s, s_b < s → R_b < R s
  length : ∀ s, s_b < s → R' s * √(outβ M (R s) ^ 2 - outα M (R s) ^ 2 * deriv f (R s) ^ 2) = 1
  empty : ∀ s, s_b < s → ρ s = 0

/-- **There is an even slice with a smooth centre**, through matter whose energy density is nowhere negative, that crosses the sphere of radius
R_b around a round body of mass M at the time t_b and has the far time T. -/
def Crosses (M R_b t_b T : ℝ) : Prop :=
  ∃ (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ) (f : ℝ → ℝ) (s_b : ℝ), EvenSlice R R' k ρ σ J ∧ Leaves M R_b t_b T R R' ρ f s_b

/-- 1 - 2M/r + C^2/r^4, the square of R' outside -/
def steep (M C r : ℝ) : ℝ := 1 - 2 * M / r + C ^ 2 / r ^ 4

theorem well_pos {M r : ℝ} (hr : 0 < r) (h : 2 * M < r) : 0 < 1 - 2 * M / r := by rw [sub_pos, div_lt_one hr]; exact h

theorem steep_pos {M r : ℝ} (hr : 0 < r) (h : 2 * M < r) (C : ℝ) : 0 < steep M C r := by
  have := well_pos hr h
  rw [steep]; positivity

/-- **The length of an even slice outside:** (ds/dr)^2 (1 - 2M/r + C^2/r^4) = 1, with C the pull as LCC24 defines it. M may have any sign. -/
theorem length_out {M C r : ℝ} {f : ℝ → ℝ} (hr : 0 < r) (h : 2 * M < r) (space : outα M r * |deriv f r| < outβ M r)
    (hC : pullS (outα M) (outβ M) f r = C) : (outβ M r ^ 2 - outα M r ^ 2 * deriv f r ^ 2) * steep M C r = 1 := by
  have hw := well_pos hr h
  have ha : 0 < outα M r := Real.sqrt_pos.mpr hw
  have hb : 0 < outβ M r := one_div_pos.mpr ha
  have ha2 : outα M r ^ 2 = 1 - 2 * M / r := Real.sq_sqrt hw.le
  have hq : 0 < outα M r ^ 2 * r ^ 4 + C ^ 2 := by positivity
  have h1 := (LCC24.pull_at_place hr ha hb space).mp hC
  have h2 : √(outα M r ^ 2 * r ^ 4 + C ^ 2) ^ 2 = outα M r ^ 2 * r ^ 4 + C ^ 2 := Real.sq_sqrt hq.le
  have h3 := Real.sqrt_pos.mpr hq
  have h4 : (C * (1 / outα M r) / (outα M r * √(outα M r ^ 2 * r ^ 4 + C ^ 2))) ^ 2
      = C ^ 2 / (outα M r ^ 4 * √(outα M r ^ 2 * r ^ 4 + C ^ 2) ^ 2) := by field_simp
  rw [h1, LCC24.slopeS_eq C hr ha, steep, ← ha2, show outβ M r = 1 / outα M r from rfl, h4, h2]
  field_simp
  ring

section

variable {M R_b t_b T s_b : ℝ} {R R' k ρ σ f : ℝ → ℝ} {J : Set ℝ}

/-- the slice outside has one pull C -/
theorem Leaves.pull (o : Leaves M R_b t_b T R R' ρ f s_b) : ∃! C : ℝ, ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C := by
  refine ⟨pullS (outα M) (outβ M) f (R_b + 1), fun r hr => ?_, fun C hC => (hC _ (lt_add_one R_b)).symm⟩
  exact isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi
    (fun x hx => (o.even.even x hx).differentiableAt.differentiableWithinAt)
    (fun x hx => (o.even.even x hx).deriv) hr (mem_Ioi.mpr (lt_add_one R_b))

/-- outside, R'^2 = 1 - 2M/R + C^2/R^4 and R' > 0 -/
theorem Leaves.slope_sq (o : Leaves M R_b t_b T R R' ρ f s_b) (h0 : 0 < R_b) (hb : 2 * M < R_b) {C : ℝ}
    (hC : ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) {s : ℝ} (hs : s_b < s) : R' s ^ 2 = steep M C (R s) ∧ 0 < R' s := by
  have h1 := o.outward s hs
  have h2 := length_out (h0.trans h1) (hb.trans h1) (o.even.space _ h1) (hC _ h1)
  have h3 := steep_pos (h0.trans h1) (hb.trans h1) C
  have h4 : 0 < outβ M (R s) ^ 2 - outα M (R s) ^ 2 * deriv f (R s) ^ 2 := by
    by_contra h5
    push Not at h5
    have := mul_nonpos_of_nonpos_of_nonneg h5 h3.le
    linarith
  have h5 := o.length s hs
  have h6 := Real.sqrt_pos.mpr h4
  have h7 := Real.sq_sqrt h4.le
  have h8 : 0 < R' s := by
    by_contra h9
    push Not at h9
    have := mul_nonpos_of_nonpos_of_nonneg h9 h6.le
    linarith
  refine ⟨?_, h8⟩
  have h9 : R' s ^ 2 * (outβ M (R s) ^ 2 - outα M (R s) ^ 2 * deriv f (R s) ^ 2) = 1 := by
    rw [← h7, ← mul_pow, h5, one_pow]
  refine mul_right_cancel₀ h4.ne' ?_
  rw [h9, mul_comm, h2]

theorem Leaves.radius_pos (o : Leaves M R_b t_b T R R' ρ f s_b) (h : Shape R R' k ρ σ J) : 0 < R_b := by
  rw [← o.radius]; exact h.pos _ o.place

/-- **T2. The pull of an even slice with a smooth centre: C^2 <= 2 M R_b^3.** C is the pull of LCC24. -/
theorem pull_le (h : EvenSlice R R' k ρ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) {C : ℝ}
    (hC : ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) : C ^ 2 ≤ 2 * M * R_b ^ 3 := by
  have h0 := o.radius_pos h.toShape
  have h1 : Tendsto (fun s => 2 * M * R s ^ 3) (𝓝[>] s_b) (𝓝 (2 * M * R_b ^ 3)) := by
    have := (h.cont s_b o.place).tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi s_b))
    rw [o.radius] at this
    exact (this.pow 3).const_mul _
  refine ge_of_tendsto h1 ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  have hs' : s_b < s := hs
  obtain ⟨h2, h3⟩ := o.slope_sq h0 hb hC hs'
  have h4 := slope_le_one h s (o.place.trans hs')
  have h5 : 0 < R s := h0.trans (o.outward s hs')
  have h6 : steep M C (R s) ≤ 1 := by rw [← h2]; nlinarith
  have h7 : C ^ 2 / R s ^ 4 ≤ 2 * M / R s := by rw [steep] at h6; linarith
  rw [div_le_div_iff₀ (by positivity) h5] at h7
  have h8 : C ^ 2 * R s ≤ (2 * M * R s ^ 3) * R s := by calc C ^ 2 * R s ≤ 2 * M * R s ^ 4 := h7
    _ = _ := by ring
  exact le_of_mul_le_mul_right h8 h5

/-- the mass is not negative; this is not asked, it follows -/
theorem mass_nonneg (h : EvenSlice R R' k ρ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) : 0 ≤ M := by
  obtain ⟨C, hC, -⟩ := o.pull
  have h1 := pull_le h o hb hC
  have h2 : 0 < R_b ^ 3 := pow_pos (o.radius_pos h.toShape) 3
  by_contra h3
  push Not at h3
  nlinarith [sq_nonneg C, mul_neg_of_neg_of_pos h3 h2]

/-- **The two halves of the slice fit.** The bending that the constraint asks for outside is the one of the graph: k^2 R^6 = C^2. -/
theorem bending_outside (h : EvenSlice R R' k ρ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) {C : ℝ}
    (hC : ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) {s : ℝ} (hs : s_b < s) (hJ : s ∉ J) : k s ^ 2 * R s ^ 6 = C ^ 2 := by
  have h0 := o.radius_pos h.toShape
  have hs0 := o.place.trans hs
  have hR : 0 < R s := h0.trans (o.outward s hs)
  obtain ⟨h2, h3⟩ := o.slope_sq h0 hb hC hs
  have hd := h.slope s hs0 hJ
  have h4 : HasDerivAt (fun x => R' x ^ 2) (2 * R' s * deriv R' s) s := by
    have := (h.bent s hs0 hJ).hasDerivAt.fun_pow 2
    simpa using this
  have h5 : HasDerivAt (fun x => steep M C (R x)) ((2 * M / R s ^ 2 - 4 * C ^ 2 / R s ^ 5) * R' s) s := by
    have h6 : HasDerivAt (fun r : ℝ => 1 - 2 * M / r + C ^ 2 / r ^ 4) (2 * M / R s ^ 2 - 4 * C ^ 2 / R s ^ 5) (R s) := by
      have h7 := (hasDerivAt_inv hR.ne').const_mul (2 * M)
      have h8 := ((hasDerivAt_pow 4 (R s)).fun_inv (by positivity)).const_mul (C ^ 2)
      refine ((h7.const_sub 1).add h8).congr_deriv ?_ |>.congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)
      · push_cast; field_simp; ring
      · simp only [div_eq_mul_inv, Pi.add_apply]
    exact h6.comp s hd
  have h6 : (fun x => R' x ^ 2) =ᶠ[𝓝 s] fun x => steep M C (R x) := by
    filter_upwards [lt_mem_nhds hs] with x hx using (o.slope_sq h0 hb hC hx).1
  have h7 := h4.unique (h5.congr_of_eventuallyEq h6)
  have h8 : 2 * deriv R' s = 2 * M / R s ^ 2 - 4 * C ^ 2 / R s ^ 5 := by
    refine mul_right_cancel₀ h3.ne' ?_
    rw [← h7]; ring
  have h9 := h.constraint s hs0 hJ
  rw [o.empty s hs, h2, steep, show 4 * deriv R' s = 2 * (2 * deriv R' s) by ring, h8] at h9
  have h10 : 2 * (1 - (1 - 2 * M / R s + C ^ 2 / R s ^ 4)) / R s ^ 2 - 2 * (2 * M / R s ^ 2 - 4 * C ^ 2 / R s ^ 5) / R s
      = 6 * C ^ 2 / R s ^ 6 := by field_simp; ring
  rw [h10] at h9
  field_simp at h9
  linarith

/-! ## The time between the surface and the far end -/

/-- the time from r to the far end, for a slice of pull C -/
theorem time_le (hM : 0 ≤ M) (hb : 2 * M < R_b) (hf : Outside M R_b T f) {C : ℝ}
    (hC : ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) {r₁ r : ℝ} (h1 : R_b ≤ r₁) (h2 : r₁ ≤ r) (hr : R_b < r) :
    |T - f r| ≤ |C| / (outα M r₁ ^ 3 * r₁) := by
  have hr1 : 0 < r₁ := by linarith
  have hr0 : 0 < r := by linarith
  have ha := LCC24.outα_pos hM hb h1
  obtain ⟨D, h3, h4⟩ := LCC24.outside_form hM hb hf
  have h5 : D = C := (h3 r hr).symm.trans (hC r hr)
  subst h5
  have h6 : T - f r = ∫ s in Ioi r, slopeS (outα M) (outβ M) D s := by rw [h4 r hr, outer]; ring
  have h7 := norm_integral_le_of_norm_le ((LCC24.inv_sq_tail hr0).1.const_mul (|D| / outα M r₁ ^ 3))
    (f := slopeS (outα M) (outβ M) D) (by
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with s hs
      exact LCC24.slope_out_le hM hb h1 (h2.trans (le_of_lt hs)) D)
  rw [integral_const_mul, (LCC24.inv_sq_tail hr0).2, Real.norm_eq_abs] at h7
  rw [h6]
  refine h7.trans ?_
  calc |D| / outα M r₁ ^ 3 * (1 / r) ≤ |D| / outα M r₁ ^ 3 * (1 / r₁) :=
        mul_le_mul_of_nonneg_left (one_div_le_one_div_of_le hr1 h2) (by positivity)
    _ = _ := by field_simp

/-- a pull with C^2 <= 2 M r^3 gives the bound of T3 at the radius r -/
theorem time_bound {C r : ℝ} (hr : 0 < r) (h : 2 * M < r) (hC : C ^ 2 ≤ 2 * M * r ^ 3) :
    |C| / (outα M r ^ 3 * r) ≤ √(2 * M * r) / (1 - 2 * M / r) ^ (3 / 2 : ℝ) := by
  have hw := well_pos hr h
  have ha : 0 < outα M r := Real.sqrt_pos.mpr hw
  rw [three_halves hw.le, show √(1 - 2 * M / r) = outα M r from rfl]
  have h1 : |C| ≤ r * √(2 * M * r) := by
    refine Real.abs_le_sqrt hC |>.trans (le_of_eq ?_)
    rw [show 2 * M * r ^ 3 = r ^ 2 * (2 * M * r) by ring, Real.sqrt_mul (by positivity), Real.sqrt_sq hr.le]
  calc |C| / (outα M r ^ 3 * r) ≤ r * √(2 * M * r) / (outα M r ^ 3 * r) := div_le_div_of_nonneg_right h1 (by positivity)
    _ = _ := by field_simp

/-- **T3. An even slice with a smooth centre that crosses the surface at the radius R_b > 2M and the time t_b has a far time T close to t_b.** -/
theorem far_time (h : EvenSlice R R' k ρ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) :
    |T - t_b| ≤ √(2 * M * R_b) / (1 - 2 * M / R_b) ^ (3 / 2 : ℝ) := by
  obtain ⟨C, hC, -⟩ := o.pull
  have hM := mass_nonneg h o hb
  have h1 : |T - t_b| ≤ |C| / (outα M R_b ^ 3 * R_b) := by
    refine le_of_tendsto ((o.time.const_sub T).abs) ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    exact time_le hM hb o.even hC le_rfl (le_of_lt hr) hr
  exact h1.trans (time_bound (o.radius_pos h.toShape) hb (pull_le h o hb hC))

/-- the same at every radius outside, in place of the surface -/
theorem far_time_at (h : EvenSlice R R' k ρ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) {r : ℝ} (hr : R_b < r) :
    |T - f r| ≤ √(2 * M * r) / (1 - 2 * M / r) ^ (3 / 2 : ℝ) := by
  obtain ⟨C, hC, -⟩ := o.pull
  have hM := mass_nonneg h o hb
  have h0 := o.radius_pos h.toShape
  refine (time_le hM hb o.even hC hr.le le_rfl hr).trans (time_bound (h0.trans hr) (hb.trans hr) ?_)
  exact (pull_le h o hb hC).trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ h0.le hr.le 3) (by positivity))

end

end

end LCC27

#print axioms LCC27.well_pos
#print axioms LCC27.steep_pos
#print axioms LCC27.length_out
#print axioms LCC27.Leaves.pull
#print axioms LCC27.Leaves.slope_sq
#print axioms LCC27.Leaves.radius_pos
#print axioms LCC27.pull_le
#print axioms LCC27.mass_nonneg
#print axioms LCC27.bending_outside
#print axioms LCC27.time_le
#print axioms LCC27.time_bound
#print axioms LCC27.far_time
#print axioms LCC27.far_time_at
