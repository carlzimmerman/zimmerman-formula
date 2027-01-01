import LCC27_Momentum

/-!
# LCC27, optional: the body shines

Up to here space around the body was empty. Now the body sends light out. Beyond the first light that it ever sent space is still empty, with the whole
mass M. Inside that front the metric is the one of light going out, -(1 - 2m/r) du^2 - 2 du dr + r^2 (round part): u is the same along each ray that goes
out, by the time of far clocks, and m is the mass inside, which falls with u.
On an even slice with a smooth centre, and with its momentum held by its energy, u + R does not grow outward (`Lit.no_growth`). That is enough: if the
slice leaves the body at the radius R_b, on the ray u_b, and passes the first light on the ray u_e, then
    T <= u_b + R_b + 2M log(R_b - 2M + (u_b - u_e)) + M / (1 - 2M/R_b)^(3/2).
So the last far time moves out, but only with the logarithm of the time that the body has shone. A shell of light shows that it does move out.
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Real
open LCC24 (outα outβ pullS slopeS Outside outer)

namespace LCC27

noncomputable section

/-- the mass m inside the sphere through s: 1 - 2m/R = R'^2 - R^2 k^2 -/
def massIn (R R' k : ℝ → ℝ) (s : ℝ) : ℝ := R s / 2 * (1 - R' s ^ 2 + R s ^ 2 * k s ^ 2)

/-- **The part of the slice that crosses the body's light.** At s_b the slice leaves the body, at s_e it passes the first light that the body ever sent.
In between space-time is -(1 - 2m/r) du^2 - 2 du dr + r^2 (round part), with m the mass inside (`massIn`).
* `u s`: the ray that the slice meets at s. `unit`: s is the length of the slice. `goes`: farther out the slice meets earlier light.
* `outward`: it passes the first light at a radius not smaller than the one at which it left the body.
* `J`: as in `Shape`, the places where the density jumps or a thin shell sits; the shell may be one of light. -/
structure Lit (R R' k u u' : ℝ → ℝ) (J : Set ℝ) (s_b s_e : ℝ) : Prop where
  place : 0 < s_b
  later : s_b ≤ s_e
  cont : ContinuousOn u (Icc s_b s_e)
  moves : ∀ s ∈ Ioo s_b s_e, s ∉ J → HasDerivAt u (u' s) s
  unit : ∀ s ∈ Ioo s_b s_e, -(1 - 2 * massIn R R' k s / R s) * u' s ^ 2 - 2 * u' s * R' s = 1
  goes : ∀ s ∈ Ioo s_b s_e, u' s < 0
  outward : R s_b ≤ R s_e

section

variable {M T s_b s_e R₀ Rmax u₀ u₁ : ℝ} {R R' k j ρ τ σ u u' f : ℝ → ℝ} {J : Set ℝ}

/-- for each unit of its length the slice meets light that is earlier by 1 at least -/
theorem Lit.falls (l : Lit R R' k u u' J s_b s_e) (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) {s : ℝ} (hs : s ∈ Ioo s_b s_e) :
    u' s ≤ -1 := by
  have hs0 : 0 < s := l.place.trans hs.1
  have hR := h.pos s hs0
  have h1 := l.unit s hs
  have h2 := l.goes s hs
  have h3 := speed_le_one h m s hs0
  have h4 : 1 - 2 * massIn R R' k s / R s = R' s ^ 2 - R s ^ 2 * k s ^ 2 := by rw [massIn]; field_simp; ring
  rw [h4] at h1
  have h5 : (u' s * (R' s - R s * k s) + 1) * (u' s * (R' s + R s * k s) + 1) = 0 := by linear_combination -h1
  have h6 : R s * k s ≤ R s * |k s| := mul_le_mul_of_nonneg_left (le_abs_self _) hR.le
  have h7 : -(R s * k s) ≤ R s * |k s| := by rw [← mul_neg]; exact mul_le_mul_of_nonneg_left (neg_le_abs _) hR.le
  rcases mul_eq_zero.mp h5 with h8 | h8
  · have := mul_le_mul_of_nonpos_left (show R' s - R s * k s ≤ 1 by linarith) h2.le
    linarith
  · have := mul_le_mul_of_nonpos_left (show R' s + R s * k s ≤ 1 by linarith) h2.le
    linarith

/-- **u + R does not grow outward along the slice.** -/
theorem Lit.no_growth (l : Lit R R' k u u' J s_b s_e) (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) :
    u s_e + R s_e ≤ u s_b + R s_b := by
  have hcont : ∀ x ∈ Icc s_b s_e, ContinuousWithinAt (fun s => -(u s + R s)) (Icc s_b s_e) x := fun x hx =>
    ((l.cont x hx).add (h.cont x (l.place.trans_le hx.1)).continuousWithinAt).neg
  have h1 := le_of_rises (h := fun s => -(u s + R s)) l.later h.breaks
    (fun x hx => ⟨_, le_rfl, (hcont x ⟨hx.1.le, hx.2⟩).tendsto.mono_left (nhdsWithin_le_of_mem
      (mem_of_superset (Ioo_mem_nhdsLT hx.1) fun y hy => ⟨hy.1.le, hy.2.le.trans hx.2⟩))⟩)
    (fun x hx => ⟨_, le_rfl, (hcont x ⟨hx.1, hx.2.le⟩).tendsto.mono_left (nhdsWithin_le_of_mem
      (mem_of_superset (Ioo_mem_nhdsGT hx.2) fun y hy => ⟨hx.1.trans hy.1.le, hy.2.le⟩))⟩)
    fun x hx hxJ => by
      have hx0 : 0 < x := l.place.trans hx.1
      exact rises_of_slope ((l.moves x hx hxJ).fun_add (h.slope x hx0 hxJ)).neg.hasDerivWithinAt
        (by linarith [l.falls h m hx, slope_le_one h x hx0])
  linarith

/-- **The bound for a body that shines.** -/
theorem far_time_lit (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) (l : Lit R R' k u u' J s_b s_e)
    (o : Leaves M (R s_e) (u s_e + star M (R s_e)) T R R' ρ f s_e) (hb : 2 * M < R s_b) :
    T ≤ u s_b + R s_b + 2 * M * log (R s_b - 2 * M + (u s_b - u s_e)) + M / (1 - 2 * M / R s_b) ^ (3 / 2 : ℝ) := by
  have hM := mass_nonneg h o (hb.trans_le l.outward)
  have h1 := far_time_le_mass h m o hb l.outward le_rfl
  have h2 := l.no_growth h m
  have h3 : log (R s_e - 2 * M) ≤ log (R s_b - 2 * M + (u s_b - u s_e)) :=
    Real.log_le_log (by linarith [l.outward]) (by linarith)
  have h4 := mul_le_mul_of_nonneg_left h3 (by linarith : 0 ≤ 2 * M)
  rw [star] at h1
  linarith

/-- **A visible end stops the even clock of a body that shines, too.** The first light from the singular end leaves the body on the ray u1, the first light
that the body ever sent on the ray u0. A slice under the first of them leaves the body on a ray u <= u1. Then T has a bound that no slice passes. -/
theorem visible_end_lit (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) (l : Lit R R' k u u' J s_b s_e)
    (o : Leaves M (R s_e) (u s_e + star M (R s_e)) T R R' ρ f s_e) (h0 : 2 * M < R₀) (h1 : R₀ ≤ R s_b) (h2 : R s_b ≤ Rmax)
    (under : u s_b ≤ u₁) (start : u₀ ≤ u s_e) :
    T ≤ u₁ + Rmax + 2 * M * log (Rmax - 2 * M + (u₁ - u₀)) + M / (1 - 2 * M / R₀) ^ (3 / 2 : ℝ) := by
  have hM := mass_nonneg h o ((h0.trans_le h1).trans_le l.outward)
  have h3 := far_time_le_mass h m o h0 (h1.trans l.outward) le_rfl
  have h4 := l.no_growth h m
  have h5 : log (R s_e - 2 * M) ≤ log (Rmax - 2 * M + (u₁ - u₀)) := Real.log_le_log (by linarith [l.outward]) (by linarith)
  have h6 := mul_le_mul_of_nonneg_left h5 (by linarith : 0 ≤ 2 * M)
  rw [star] at h3
  linarith

end

/-- **An example that meets every hypothesis, with light around the body.** Space is empty and flat around the sphere R_b up to the radius R_e; there a thin
shell of light of mass M goes out. Its slice has a far time later than u_b + R_b + 2M log(R_e - 2M), so the logarithm in the bound is needed. -/
theorem shell_going_out {M R_b R_e : ℝ} (hM : 0 < M) (hb : 2 * M < R_b) (he : R_b < R_e) (u_b : ℝ) :
    ∃ (R R' k j ρ τ σ u u' f : ℝ → ℝ) (J : Set ℝ) (T s_b s_e : ℝ), EvenSlice R R' k ρ σ J ∧ Held R R' k j ρ τ σ J ∧ Lit R R' k u u' J s_b s_e ∧
      Leaves M (R s_e) (u s_e + star M (R s_e)) T R R' ρ f s_e ∧ R s_b = R_b ∧ R s_e = R_e ∧ u s_b = u_b ∧ u s_e = u_b - (R_e - R_b) ∧
      u_b + R_b + 2 * M * log (R_e - 2 * M) < T := by
  have h0 : 0 < R_b := by linarith
  have h1 : 0 < R_e := h0.trans he
  have h2 : 2 * M < R_e := hb.trans he
  obtain ⟨R, R', k, ρ, h, m, F⟩ := light_shell (M := M) (R_b := R_e) (C := M * R_e) hM (by linarith) (abs_of_pos (by positivity))
    (steep_pos_from h1 h2 _)
  set T := u_b - (R_e - R_b) + star M R_e - outer M 0 (M * R_e) R_e with hT
  have h3 : outer M T (M * R_e) R_e = u_b - (R_e - R_b) + star M R_e := by rw [outer_shift, hT]; ring
  have o := F.leaves hM.le h1 h2 h1 T
  have hRb : R R_b = R_b := (F.inside R_b he).1
  refine ⟨R, R', k, _, ρ, _, _, fun s => u_b - (s - R_b), fun _ => -1, outer M T (M * R_e), _, T, R_b, R_e, h, m,
    ⟨h0, he.le, by fun_prop, fun s _ _ => ?_, fun s hs => ?_, fun _ _ => by norm_num, by rw [hRb, F.surface]; exact he.le⟩, ?_, hRb, F.surface,
    by ring, rfl, ?_⟩
  · exact (((hasDerivAt_id' s).sub_const R_b).const_sub u_b)
  · obtain ⟨h4, h5, h6, -⟩ := F.inside s hs.2
    rw [massIn, h5, h6]; ring
  · rw [F.surface, ← h3]; exact o
  · have h4 := outer_lt hM.le h2 (C := M * R_e) (by positivity) T
    rw [h3, star] at h4
    linarith

end

end LCC27

#print axioms LCC27.Lit.falls
#print axioms LCC27.Lit.no_growth
#print axioms LCC27.far_time_lit
#print axioms LCC27.visible_end_lit
#print axioms LCC27.shell_going_out
