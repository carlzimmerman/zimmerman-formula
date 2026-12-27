import LCC15_NearFacts1
/-! SLOWER THAN THE TIME ITSELF. Two functions of time and height that agree at the time t, and so do their slopes in time there, differ near t by less than any given share of the time gone by, alike at all heights; and the way back. Nothing of physics in here. -/
open MeasureTheory Set Filter Topology
namespace LCC19.Slow
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (Glued)
open LCC15.NearF (unif_ev)
open LCC15.Rate (d_t)
variable {J : Set ℝ} {A t : ℝ}

/-- alike at all heights with P -/
theorem slow (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) {f f' : Event → ℝ} (c : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (c' : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f' e) (g : Glued A f) (g' : Glued A f') {P : ℝ → Prop}
    (z : ∀ x, P x → f' (pt t x) = f (pt t x)) {r : ℝ → ℝ} (d : ∀ x, P x → HasDerivAt (fun s => f (pt s x)) (r x) t) (d' : ∀ x, P x → HasDerivAt (fun s => f' (pt s x)) (r x) t) (ε : ℝ) (hε : 0 < ε) :
    ∀ᶠ s in 𝓝 t, ∀ x, P x → |f' (pt s x) - f (pt s x)| ≤ ε * |s - t| := by
  have J' : ∀ {e : Event}, e 0 = t → e 0 ∈ J := fun h => by rwa [h]
  have u := unif_ev (t := t) (f := fun e => D 0 f' e - D 0 f e) hA (fun e he => (D_ca (c' e (J' he)) 0).sub (D_ca (c e (J' he)) 0)) ((g'.D 0).pair (g.D 0) fun a b => a - b) ε hε
  obtain ⟨δ, δ0, h⟩ := Metric.eventually_nhds_iff_ball.1 (u.and (oJ.mem_nhds ht))
  filter_upwards [Metric.ball_mem_nhds t δ0] with s hs x px
  have dd : ∀ y ∈ Metric.ball t δ, HasDerivAt (fun y => f' (pt y x) - f (pt y x)) (D 0 f' (pt y x) - D 0 f (pt y x)) y := fun y hy =>
    (d_t ((c' (pt y x) (h y hy).2).differentiableAt (by simp))).sub (d_t ((c (pt y x) (h y hy).2).differentiableAt (by simp)))
  have e0 : D 0 f' (pt t x) - D 0 f (pt t x) = 0 := by
    rw [(d_t ((c' (pt t x) ht).differentiableAt (by simp))).unique (d' x px), (d_t ((c (pt t x) ht).differentiableAt (by simp))).unique (d x px), sub_self]
  have b := (convex_ball t δ).norm_image_sub_le_of_norm_hasDerivWithin_le (f := fun y => f' (pt y x) - f (pt y x)) (C := ε) (fun y hy => (dd y hy).hasDerivWithinAt)
    (fun y hy => by have := (h y hy).1 x; simp only [e0, sub_zero] at this; exact this) (Metric.mem_ball_self δ0) hs
  simp only [z x px, sub_self, sub_zero, Real.norm_eq_abs] at b
  exact b

/-- the same for a number -/
theorem slow_num {f f' : ℝ → ℝ} {r : ℝ} (z : f' t = f t) (d : HasDerivAt f r t) (d' : HasDerivAt f' r t) (ε : ℝ) (hε : 0 < ε) : ∀ᶠ s in 𝓝 t, |f' s - f s| ≤ ε * |s - t| := by
  have a := (hasDerivAt_iff_isLittleO.1 (d'.sub d)).def hε
  filter_upwards [a] with s h
  simpa [z] using h

/-- and back: what stays below every share of the time gone by has the same slope there -/
theorem slope_same {f f' : ℝ → ℝ} {r r' : ℝ} (d : HasDerivAt f r t) (d' : HasDerivAt f' r' t) (z : f' t = f t) (h : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝 t, |f' s - f s| ≤ ε * |s - t|) : r' = r := by
  have a : HasDerivAt (fun s => f' s - f s) 0 t := hasDerivAt_iff_isLittleO.2 (Asymptotics.isLittleO_iff.2 fun ε hε => by
    filter_upwards [h ε hε] with s hs; simpa [z] using hs)
  exact sub_eq_zero.1 ((d'.sub d).unique a)
end LCC19.Slow
