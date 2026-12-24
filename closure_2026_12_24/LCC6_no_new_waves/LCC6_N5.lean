import LCC6_N3
import LCC6_Line
/-! N5 (b): in still empty space every allowed ripple rings at light's own frequency. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

/-- the swing of a spring is given by its place and speed at the time 0 -/
lemma spring {f f' : ℝ → ℝ} {p : ℝ} (hp : 0 < p) (h1 : ∀ t, HasDerivAt f (f' t) t) (h2 : ∀ t, HasDerivAt f' (-(p ^ 2 * f t)) t) (t : ℝ) : f t = f 0 * Real.cos (p * t) + f' 0 * (Real.sin (p * t) / p) := by
  have c : ∀ t, HasDerivAt (fun t => Real.cos (p * t)) (-Real.sin (p * t) * p) t := fun t => by
    have := ((hasDerivAt_id' t).const_mul p).cos; simpa using this
  have s : ∀ t, HasDerivAt (fun t => Real.sin (p * t)) (Real.cos (p * t) * p) t := fun t => by
    have := ((hasDerivAt_id' t).const_mul p).sin; simpa using this
  -- two numbers that do not change
  have e1 : ∀ t, HasDerivAt (fun t => f t * Real.cos (p * t) - f' t * (Real.sin (p * t) / p)) 0 t := fun t =>
    (((h1 t).mul (c t)).sub ((h2 t).mul ((s t).div_const p))).congr_deriv (by field_simp; ring)
  have e2 : ∀ t, HasDerivAt (fun t => f t * (p * Real.sin (p * t)) + f' t * Real.cos (p * t)) 0 t := fun t =>
    (((h1 t).mul ((s t).const_mul p)).add ((h2 t).mul (c t))).congr_deriv (by ring)
  have k1 := is_const_of_deriv_eq_zero (fun t => (e1 t).differentiableAt) (fun t => (e1 t).deriv) t 0
  have k2 := is_const_of_deriv_eq_zero (fun t => (e2 t).differentiableAt) (fun t => (e2 t).deriv) t 0
  simp only [mul_zero, Real.cos_zero, Real.sin_zero, mul_one, zero_div, sub_zero, zero_add] at k1 k2
  have r := Real.sin_sq_add_cos_sq (p * t)
  have q := hp.ne'
  field_simp at k1 k2 ⊢
  linear_combination Real.cos (p * t) * k1 + Real.sin (p * t) * k2 - p * f t * r

theorem n5 : N5 := by
  refine ⟨n5a, fun w M m f q R hh hK hq hR h1 A => ?_⟩
  obtain ⟨xi, ze, gam, hF, hC, W, b, l, O⟩ := (n3 w M m f univ _ _ _ q R hh hK hq hR h1).1 A
  refine ⟨xi, ze, gam, hF, hC, fun h e => l h e (mem_univ _), O, fun e i j => ?_⟩
  have hp : 0 < ‖q‖ := norm_pos_iff.2 hq
  have n2 : qq q = ‖q‖ ^ 2 := by rw [EuclideanSpace.norm_sq_eq]; unfold qq; exact Finset.sum_congr rfl fun i _ => by rw [Real.norm_eq_abs, sq_abs]
  let T : Opens ℝ := ⊤
  have sm : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => gam z i j) e := fun e _ => hC.smooth i j e (mem_univ _)
  let F : S T := mk (fun z => gam z i j) sm
  have bF : Bt q F := (bs_mk sm (b i j)).bt
  have mem : ∀ t : ℝ, t ∈ T := fun t => trivial
  have dd : ∀ t, HasDerivAt (fun s => fill F.1 (spotAt s e)) (fill (d 0 F).1 (spotAt t e)) t := fun t => line F e (mem t)
  have dd2 : ∀ t, HasDerivAt (fun s => fill (d 0 F).1 (spotAt s e)) (-(‖q‖ ^ 2 * fill F.1 (spotAt t e))) t := fun t => by
    refine (line (d 0 F) e (mem t)).congr_deriv ?_
    have ht : spotAt t e 0 ∈ T := mem t
    rw [← ev_fill _ ht, ← ev_fill _ ht]
    have w0 := W (spotAt t e) (mem_univ _) i j
    have a1 : ev (spotAt t e) ht (d 0 (d 0 F)) = D 0 (D 0 fun z => gam z i j) (spotAt t e) := ev_slope (G := D 0 fun z => gam z i j) (ev_slope (G := fun z => gam z i j) (fun _ _ => rfl) 0) 0 _ ht
    have a2 : ev (spotAt t e) ht (lp' F) = lap (fun z => gam z i j) (spotAt t e) := ev_lap (G := fun z => gam z i j) (fun _ _ => rfl) _ ht
    rw [bF.lp, map_neg, map_smul, smul_eq_mul, n2] at a2
    have hb : hub (fun _ : ℝ => (1 : ℝ)) (spotAt t e 0) = 0 := by simp [hub]
    rw [hb] at w0
    rw [a1, a2]; simpa using w0
  have z := spring hp dd dd2 (e 0)
  have v : ∀ t (G : Event → ℝ) (hG : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ G e), fill (mk G hG).1 (spotAt t e) = G (spotAt t e) := fun t G hG => by rw [← ev_fill (mk G hG) (e := spotAt t e) (mem t)]; rfl
  have v2 : fill (d 0 F).1 (spotAt 0 e) = D 0 (fun z => gam z i j) (spotAt 0 e) := by
    rw [← ev_fill (d 0 F) (e := spotAt 0 e) (mem 0)]; exact ev_slope (G := fun z => gam z i j) (fun _ _ => rfl) 0 _ (mem 0)
  simp only [v2] at z
  rw [v _ _ sm, v _ _ sm, spotAt_self] at z
  exact z
end LCC6
