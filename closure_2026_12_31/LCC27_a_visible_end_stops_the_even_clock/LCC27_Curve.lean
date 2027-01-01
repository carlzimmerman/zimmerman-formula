import LCC27_End

/-!
# LCC27: a slice outside given as a curve is one of LCC24's

Outside the body a round slice is a curve s -> (t(s), R(s)), s its length. It is even if R^2 (1 - 2M/R) dt/ds is one and the same number C.
Here it is proved that such a curve is a graph t = f(r), even in the sense of LCC24 (`Outside`, `pullS`) with the pull C. So T2, T3 and T4 hold for
it. Nothing is asked of the sign of R' further out: if the curve leaves the sphere R_b > 2M outward, it never turns back, since R' = 0 would need
1 - 2M/R + C^2/R^4 = 0. And it does leave outward, if the surface is slower than light and the slice goes to its outside.
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Real
open LCC24 (outα outβ pullS slopeS Outside outer quart)

namespace LCC27

noncomputable section

/-- **A slice outside the sphere R_b, given as a curve in Schwarzschild's space-time.** `unit`: s is its length. `even`: R^2 (1 - 2M/R) t' = C all
along. `outward`: it leaves the sphere outward. `far`: the time goes to T along it. -/
structure Curve (M R_b t_b T C : ℝ) (t t' R R' : ℝ → ℝ) (s_b : ℝ) : Prop where
  tslope : ∀ s, s_b < s → HasDerivAt t (t' s) s
  Rslope : ∀ s, s_b < s → HasDerivAt R (R' s) s
  time : Tendsto t (𝓝[>] s_b) (𝓝 t_b)
  radius : Tendsto R (𝓝[>] s_b) (𝓝 R_b)
  outward : ∀ᶠ s in 𝓝[>] s_b, R_b < R s
  unit : ∀ s, s_b < s → -(1 - 2 * M / R s) * t' s ^ 2 + R' s ^ 2 / (1 - 2 * M / R s) = 1
  even : ∀ s, s_b < s → R s ^ 2 * (1 - 2 * M / R s) * t' s = C
  far : Tendsto t atTop (𝓝 T)

/-- along a slice with R'^2 = 1 - 2M/R + C^2/R^4 and R' > 0, LCC24's closed form grows by C / (R (R - 2M)) for each unit of length -/
theorem outer_along {M R_b C : ℝ} (hM : 0 ≤ M) (hb : 2 * M < R_b) (T : ℝ) {R R' : ℝ → ℝ} {s : ℝ} (hR : R_b < R s) (hd : HasDerivAt R (R' s) s)
    (hsq : R' s ^ 2 = steep M C (R s)) (h0 : 0 < R' s) : HasDerivAt (fun s => outer M T C (R s)) (C / (R s * (R s - 2 * M))) s := by
  have hR1 : 0 < R s := by linarith
  have hR2 : 0 < R s - 2 * M := by linarith
  refine ((LCC24.outer_deriv hM hb T C hR).comp s hd).congr_deriv ?_
  have h1 : √(quart M C (R s)) = R s ^ 2 * R' s := by
    rw [Real.sqrt_eq_iff_mul_self_eq_of_pos (by positivity)]
    calc R s ^ 2 * R' s * (R s ^ 2 * R' s) = R s ^ 4 * R' s ^ 2 := by ring
      _ = R s ^ 4 * steep M C (R s) := by rw [hsq]
      _ = quart M C (R s) := by rw [steep, quart]; field_simp
  rw [LCC24.slope_out hM hb hR.le, h1]
  field_simp

/-- **A slice that goes to the outside of a surface slower than light leaves it outward:** v is the speed dX/dt of the surface, (y, x) = (t', R')
the direction of the slice, one unit long. -/
theorem outward_of_surface {F v x y : ℝ} (hF : 0 < F) (hv : |v| < F) (unit : -F * y ^ 2 + x ^ 2 / F = 1) (outside : v * y ≤ x) : 0 < x := by
  have h1 : x ^ 2 = F + F ^ 2 * y ^ 2 := by field_simp at unit; linarith
  by_contra hcon
  push Not at hcon
  have h2 : |x| ≤ |v| * |y| := by rw [← abs_mul, abs_of_nonpos hcon]; linarith [neg_abs_le (v * y)]
  have h3 : |x| ≤ F * |y| := h2.trans (mul_le_mul_of_nonneg_right hv.le (abs_nonneg y))
  have h4 := pow_le_pow_left₀ (abs_nonneg x) h3 2
  rw [sq_abs, mul_pow, sq_abs] at h4
  linarith

section

variable {M R_b t_b T C s_b : ℝ} {t t' R R' : ℝ → ℝ} (hM : 0 ≤ M) (hb : 2 * M < R_b) (c : Curve M R_b t_b T C t t' R R' s_b)
include hM hb c

/-- outside, R'^2 = 1 - 2M/R + C^2/R^4 -/
theorem Curve.slope_sq {s : ℝ} (hs : s_b < s) (hr : R_b < R s) : R' s ^ 2 = steep M C (R s) := by
  have hR : 0 < R s := by linarith
  have hw := well_pos hR (hb.trans hr)
  have h1 := c.unit s hs
  have h2 := c.even s hs
  rw [steep, ← h2]
  set F := 1 - 2 * M / R s with hF
  field_simp at h1 ⊢
  linarith

/-- it would have to turn to come back, and it cannot turn -/
theorem Curve.no_turn {p q : ℝ} (hp : s_b < p) (hpq : p < q) (h1 : R_b < R p) (h2 : R q < R p) : False := by
  obtain ⟨a, haR, ha⟩ := ((c.radius.eventually_lt_const h1).and (Ioo_mem_nhdsGT hp)).exists
  have hcont : ContinuousOn R (Icc a q) := fun x hx => (c.Rslope x (ha.1.trans_le hx.1)).continuousAt.continuousWithinAt
  obtain ⟨m, hm, hmax⟩ := isCompact_Icc.exists_isMaxOn ⟨p, ha.2.le, hpq.le⟩ hcont
  have h3 : R p ≤ R m := hmax ⟨ha.2.le, hpq.le⟩
  have h4 : a < m := lt_of_le_of_ne hm.1 fun e => by rw [← e] at h3; linarith
  have h5 : m < q := lt_of_le_of_ne hm.2 fun e => by rw [e] at h3; linarith
  have h6 : IsLocalMax R m := hmax.isLocalMax (Icc_mem_nhds h4 h5)
  have hsm : s_b < m := ha.1.trans h4
  have h7 := h6.hasDerivAt_eq_zero (c.Rslope m hsm)
  have h8 := c.slope_sq hM hb hsm (h1.trans_le h3)
  have h9 := steep_pos (show 0 < R m by linarith) (show 2 * M < R m by linarith) C
  rw [h7] at h8
  linarith [show (0 : ℝ) ^ 2 = 0 by norm_num]

/-- **The curve never comes back to the sphere, and R' > 0 all the way out.** -/
theorem Curve.goes_out {s : ℝ} (hs : s_b < s) : R_b < R s ∧ 0 < R' s := by
  have h1 : R_b < R s := by
    by_contra hcon
    push Not at hcon
    obtain ⟨p, hpR, hp⟩ := (c.outward.and (Ioo_mem_nhdsGT hs)).exists
    exact c.no_turn hM hb hp.1 hp.2 hpR (hcon.trans_lt hpR)
  refine ⟨h1, ?_⟩
  have h2 := c.slope_sq hM hb hs h1
  have h3 := steep_pos (show 0 < R s by linarith) (hb.trans h1) C
  by_contra hcon
  push Not at hcon
  have h4 : R' s < 0 := lt_of_le_of_ne hcon fun e => by rw [e] at h2; linarith [show (0 : ℝ) ^ 2 = 0 by norm_num]
  have h5 : ∀ᶠ x in 𝓝[<] s, R s < R x := by
    have h6 := (hasDerivWithinAt_iff_tendsto_slope' (s := Iio s) (by simp)).mp (c.Rslope s hs).hasDerivWithinAt
    filter_upwards [h6.eventually_lt_const h4, self_mem_nhdsWithin] with x h7 h8
    have h9 : x - s < 0 := sub_neg.mpr h8
    rw [slope_def_field, div_lt_iff_of_neg h9] at h7
    linarith
  obtain ⟨p, hpR, hp⟩ := (h5.and (Ioo_mem_nhdsLT hs)).exists
  exact c.no_turn hM hb hp.1 hp.2 (h1.trans hpR) hpR

theorem Curve.tendsto_radius : Tendsto R atTop atTop := by
  have hR0 : 0 < R_b := by linarith
  have hw := well_pos hR0 hb
  set κ := √(1 - 2 * M / R_b) with hκ
  have hκ0 : 0 < κ := Real.sqrt_pos.mpr hw
  have h1 : ∀ s, s_b < s → κ ≤ R' s := fun s hs => by
    obtain ⟨h2, h3⟩ := c.goes_out hM hb hs
    rw [hκ, Real.sqrt_le_left h3.le, c.slope_sq hM hb hs h2, steep]
    have h4 : 2 * M / R s ≤ 2 * M / R_b := div_le_div_of_nonneg_left (by linarith) hR0 h2.le
    have h5 : 0 ≤ C ^ 2 / R s ^ 4 := by positivity
    linarith
  have h2 : ∀ s, s_b < s → HasDerivAt (fun s => R s - κ * s) (R' s - κ) s := fun s hs =>
    ((c.Rslope s hs).fun_sub ((hasDerivAt_id' s).const_mul κ)).congr_deriv (by ring)
  have h3 : MonotoneOn (fun s => R s - κ * s) (Ici (s_b + 1)) :=
    monotoneOn_of_deriv_nonneg (convex_Ici _) (fun s hs => (h2 s (by linarith [mem_Ici.mp hs])).continuousAt.continuousWithinAt)
      (fun s hs => by rw [interior_Ici] at hs; exact (h2 s (by linarith [mem_Ioi.mp hs])).differentiableAt.differentiableWithinAt)
      fun s hs => by
        rw [interior_Ici] at hs
        have hs' : s_b < s := by linarith [mem_Ioi.mp hs]
        rw [(h2 s hs').deriv]; linarith [h1 s hs']
  refine tendsto_atTop_mono' atTop (f₁ := fun s => R (s_b + 1) - κ * (s_b + 1) + κ * s) ?_
    (tendsto_atTop_add_const_left _ _ (tendsto_id.const_mul_atTop hκ0))
  filter_upwards [Ici_mem_atTop (s_b + 1)] with s hs
  have := h3 (mem_Ici.mpr le_rfl) hs hs
  simp only at this; linarith

/-- **A curve of this kind is a graph that is even in the sense of LCC24**, with the pull C: t(s) = f(R(s)) with f = `outer M T C`. -/
theorem Curve.is_graph : Outside M R_b T (outer M T C) ∧ (∀ r, R_b < r → pullS (outα M) (outβ M) (outer M T C) r = C) ∧
    (∀ s, s_b < s → t s = outer M T C (R s)) ∧ Tendsto (outer M T C) (𝓝[>] R_b) (𝓝 t_b) := by
  obtain ⟨h1, h2⟩ := LCC24.outer_outside hM hb T C
  have h3 : ∀ s, s_b < s → t s = outer M T C (R s) := by
    have hd : ∀ s, s_b < s → HasDerivAt (fun s => t s - outer M T C (R s)) 0 s := fun s hs => by
      obtain ⟨h4, h5⟩ := c.goes_out hM hb hs
      have hR : 0 < R s := by linarith
      have hR2 : 0 < R s - 2 * M := by linarith
      refine ((c.tslope s hs).fun_sub (outer_along hM hb T h4 (c.Rslope s hs) (c.slope_sq hM hb hs h4) h5)).congr_deriv ?_
      have h8 := c.even s hs
      rw [show 1 - 2 * M / R s = (R s - 2 * M) / R s by field_simp] at h8
      rw [sub_eq_zero, eq_div_iff (by positivity), ← h8]; field_simp
    intro s hs
    have h4 : ∀ x ∈ Ioi s_b, (fun s => t s - outer M T C (R s)) x = (fun s => t s - outer M T C (R s)) s := fun x hx =>
      isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi (fun y hy => (hd y hy).differentiableAt.differentiableWithinAt)
        (fun y hy => (hd y hy).deriv) hx hs
    have h5 : Tendsto (fun s => t s - outer M T C (R s)) atTop (𝓝 (T - T)) := c.far.sub (h1.far.comp (c.tendsto_radius hM hb))
    have h6 : T - T = t s - outer M T C (R s) := tendsto_nhds_unique h5 (tendsto_const_nhds.congr' (by
      filter_upwards [Ioi_mem_atTop s_b] with x hx using (h4 x hx).symm))
    linarith
  refine ⟨h1, h2, h3, ?_⟩
  have hb' : 2 * M < (2 * M + R_b) / 2 := by linarith
  have h4 : ContinuousAt (outer M T C) R_b := (LCC24.outer_deriv hM hb' T C (by linarith)).continuousAt
  have h5 : Tendsto t (𝓝[>] s_b) (𝓝 (outer M T C R_b)) := by
    refine (h4.tendsto.comp c.radius).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs using (h3 s hs).symm
  rw [tendsto_nhds_unique c.time h5]
  exact h4.tendsto.mono_left nhdsWithin_le_nhds

/-- **The bridge:** the curve fits the structure `Leaves` of the main theorems. -/
theorem Curve.leaves {ρ : ℝ → ℝ} (place : 0 < s_b) (hR : R s_b = R_b) (empty : ∀ s, s_b < s → ρ s = 0) :
    Leaves M R_b t_b T R R' ρ (outer M T C) s_b := by
  obtain ⟨h1, h2, -, h4⟩ := c.is_graph hM hb
  refine ⟨place, hR, h4, h1, fun s hs => (c.goes_out hM hb hs).1, fun s hs => ?_, empty⟩
  obtain ⟨h5, h6⟩ := c.goes_out hM hb hs
  have hR0 : 0 < R s := by linarith
  have h7 := length_out hR0 (hb.trans h5) (h1.space _ h5) (h2 _ h5)
  have h8 := steep_pos hR0 (hb.trans h5) C
  rw [← c.slope_sq hM hb hs h5] at h7 h8
  rw [show outβ M (R s) ^ 2 - outα M (R s) ^ 2 * deriv (outer M T C) (R s) ^ 2 = (R' s)⁻¹ ^ 2 by
    rw [inv_pow]; exact eq_inv_of_mul_eq_one_left h7, Real.sqrt_sq (by positivity)]
  exact mul_inv_cancel₀ h6.ne'

end

/-- **T2, T3 for a slice given as a curve outside.** -/
theorem curve_bounds {M R_b t_b T C s_b : ℝ} {t t' R R' k ρ σ : ℝ → ℝ} {J : Set ℝ} (hM : 0 ≤ M) (hb : 2 * M < R_b)
    (h : EvenSlice R R' k ρ σ J) (c : Curve M R_b t_b T C t t' R R' s_b) (place : 0 < s_b) (hR : R s_b = R_b)
    (empty : ∀ s, s_b < s → ρ s = 0) :
    C ^ 2 ≤ 2 * M * R_b ^ 3 ∧ |T - t_b| ≤ √(2 * M * R_b) / (1 - 2 * M / R_b) ^ (3 / 2 : ℝ) := by
  have o := c.leaves hM hb place hR empty
  exact ⟨pull_le h o hb (c.is_graph hM hb).2.1, far_time h o hb⟩

end

end LCC27

#print axioms LCC27.outer_along
#print axioms LCC27.outward_of_surface
#print axioms LCC27.Curve.slope_sq
#print axioms LCC27.Curve.no_turn
#print axioms LCC27.Curve.goes_out
#print axioms LCC27.Curve.tendsto_radius
#print axioms LCC27.Curve.is_graph
#print axioms LCC27.Curve.leaves
#print axioms LCC27.curve_bounds
