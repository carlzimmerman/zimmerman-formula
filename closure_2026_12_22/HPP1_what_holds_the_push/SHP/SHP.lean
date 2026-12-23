import Mathlib

/-! HPP1 SHP: form B's shape from pieces whose gaps are spread as D/(1 + D^2)^(3/2), and the edge condition without the density. -/

namespace SHP
open Real MeasureTheory Set Filter Topology

/-- spread of the gaps, in units of its width -/
noncomputable def p (D : ℝ) : ℝ := D / ((1 + D ^ 2) * √(1 + D ^ 2))
/-- answer of one piece with gap D to a pull X -/
noncomputable def r (X D : ℝ) : ℝ := X / √(X ^ 2 + D ^ 2)
/-- an antiderivative of r p -/
noncomputable def F (X D : ℝ) : ℝ := -X / (√(1 + D ^ 2) * (√(1 + D ^ 2) + √(X ^ 2 + D ^ 2)))

theorem alg {s t X D : ℝ} (hs : 0 < s) (ht : 0 < t) :
    (0 * (s * (s + t)) - -X * (2 * D / (2 * s) * (s + t) + s * (2 * D / (2 * s) + 2 * D / (2 * t)))) / (s * (s + t)) ^ 2 =
      X / t * (D / (s ^ 2 * s)) := by
  field_simp; ring

theorem deriv_F {X D : ℝ} (hX : 0 < X) : HasDerivAt (F X) (r X D * p D) D := by
  have h1 : 0 < 1 + D ^ 2 := by positivity
  have h2 : 0 < X ^ 2 + D ^ 2 := by positivity
  have hs : 0 < √(1 + D ^ 2) := sqrt_pos.mpr h1
  have ht : 0 < √(X ^ 2 + D ^ 2) := sqrt_pos.mpr h2
  have ds : HasDerivAt (fun D : ℝ => √(1 + D ^ 2)) (2 * D / (2 * √(1 + D ^ 2))) D := by
    have := ((hasDerivAt_pow 2 D).const_add 1).sqrt h1.ne'
    simpa using this
  have dt : HasDerivAt (fun D : ℝ => √(X ^ 2 + D ^ 2)) (2 * D / (2 * √(X ^ 2 + D ^ 2))) D := by
    have := ((hasDerivAt_pow 2 D).const_add (X ^ 2)).sqrt h2.ne'
    simpa using this
  have hne : √(1 + D ^ 2) * (√(1 + D ^ 2) + √(X ^ 2 + D ^ 2)) ≠ 0 := by positivity
  have key := (hasDerivAt_const D (-X)).div (ds.mul (ds.add dt)) hne
  refine key.congr_deriv ?_
  have es : (1 + D ^ 2) * √(1 + D ^ 2) = √(1 + D ^ 2) ^ 2 * √(1 + D ^ 2) := by rw [sq_sqrt h1.le]
  unfold r p
  rw [es]
  exact alg hs ht

theorem F_to_zero {X : ℝ} (hX : 0 < X) : Tendsto (F X) atTop (𝓝 0) := by
  have hb : Tendsto (fun D : ℝ => X / D) atTop (𝓝 0) := tendsto_const_nhds.div_atTop tendsto_id
  refine squeeze_zero_norm' ?_ hb
  filter_upwards [eventually_ge_atTop (1 : ℝ)] with D hD
  have hD0 : 0 < D := by linarith
  have hs : D ≤ √(1 + D ^ 2) := by
    apply le_sqrt_of_sq_le; linarith
  have hs1 : 1 ≤ √(1 + D ^ 2) := hD.trans hs
  have ht : 0 ≤ √(X ^ 2 + D ^ 2) := sqrt_nonneg _
  have hden : D ≤ √(1 + D ^ 2) * (√(1 + D ^ 2) + √(X ^ 2 + D ^ 2)) := by nlinarith
  unfold F
  rw [norm_eq_abs, abs_div, abs_neg, abs_of_pos hX, abs_of_pos (hD0.trans_le hden)]
  exact div_le_div_of_nonneg_left hX.le hD0 hden

/-- **The mean answer over the spread is X/(1 + X)**, at every pull: form B's extra term. -/
theorem mean_answer {X : ℝ} (hX : 0 < X) : ∫ D in Ioi (0 : ℝ), r X D * p D = X / (1 + X) := by
  have hc : ContinuousWithinAt (F X) (Ici 0) 0 := (deriv_F hX).continuousAt.continuousWithinAt
  have h := integral_Ioi_of_hasDerivAt_of_nonneg hc (fun D _ => deriv_F hX)
    (fun D hD => by have : 0 < D := hD; unfold r p; positivity) (F_to_zero hX)
  rw [h]
  have : √(X ^ 2) = X := sqrt_sq hX.le
  simp [F, this]
  field_simp

/-- With the edge condition the law is form B. -/
theorem form_b {g a0 : ℝ} (hg : 0 < g) (ha : 0 < a0) : g - a0 * ((g / a0) / (1 + g / a0)) = g ^ 2 / (g + a0) := by
  field_simp; ring

/-- The edge number: largest answer 4 pi G n q d over width (4 pi/3) n A/d. The number n of pieces per volume drops out. -/
theorem density_drops_out {G n q d A : ℝ} (hn : n ≠ 0) (hd : d ≠ 0) (hA : A ≠ 0) :
    4 * π * G * n * q * d / (4 * π / 3 * n * A / d) = 3 * q * G * d ^ 2 / A := by
  have := pi_ne_zero; field_simp

/-- Off the edge (e below 1) the weakest pulls are Newton's, with G larger by 1/(1 - e): b lies above (1 - e) g. -/
theorem off_edge {y e : ℝ} (hy : 0 < y) (he : 0 ≤ e) : (1 - e) * y ≤ y - e * y / (1 + y) := by
  have h : e * y / (1 + y) ≤ e * y := div_le_self (by positivity) (by linarith)
  linarith

/-- Point pieces feel x = g - (4 pi G/3) P. Then b = x - (2e/3) w x/(x + w), and the edge is e = 3/2, not 1: b is then x^2/(x + w) in the LOCAL pull. -/
theorem point_pieces {x w e : ℝ} (hx : 0 < x) (hw : 0 < w) :
    x - 2 * e / 3 * (w * x / (x + w)) = x ^ 2 / (x + w) ↔ e = 3 / 2 := by
  have h1 : x + w ≠ 0 := by positivity
  constructor
  · intro h
    field_simp at h
    have h2 : w * x * (e - 3 / 2) = 0 := by nlinarith
    rcases mul_eq_zero.mp h2 with h3 | h3
    · exact absurd h3 (by positivity)
    · linarith
  · rintro rfl
    field_simp; ring

end SHP
#print axioms SHP.mean_answer
#print axioms SHP.form_b
#print axioms SHP.density_drops_out
#print axioms SHP.off_edge
#print axioms SHP.point_pieces
