import LCC15_Window
import LCC15_Gap
/-! Two slices: a part of the flux's difference that is the same at every height cannot hide, unless nothing is pulled at all. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
variable {A : ℝ}
/-- T0: the flux's difference is at least T0 - (small) everywhere; it is told by the differences of thresholds and weights, or both pulls are zero everywhere -/
lemma push_one (hA : 0 < A) (c : Par) {d1 d2 : ℝ} (h1 : 0 < d1) (h2 : 0 < d2) {p1 p2 m1 m2 : ℝ → ℝ} {L T m0 w Bb D D' T0 : ℝ}
    (c1 : Continuous p1) (c2 : Continuous p2) (e1 : Continuous m1) (e2 : Continuous m2) (q1 : Function.Periodic p1 A) (q2 : Function.Periodic p2 A) (f1 : Function.Periodic m1 A) (f2 : Function.Periodic m2 A)
    (hL : 0 < L) (l1 : ∀ x y, |gs c d1 (p1 x) - gs c d1 (p1 y)| ≤ L * |x - y|) (l2 : ∀ x y, |gs c d2 (p2 x) - gs c d2 (p2 y)| ≤ L * |x - y|) (hm : 0 < m0) (k1 : ∀ x, m0 ≤ m1 x) (k2 : ∀ x, m0 ≤ m2 x)
    (hw : ∀ x, |m2 x - m1 x| ≤ w) (z1 : Rd A (fun x => m1 x * gs c d1 (p1 x)) = 0) (z2 : Rd A (fun x => m2 x * gs c d2 (p2 x)) = 0) (hT : 0 ≤ T) (b1 : ∀ x, |gs c d1 (p1 x)| ≤ T) (b2 : ∀ x, |gs c d2 (p2 x)| ≤ T)
    (hB : 0 < Bb) (hD : 0 ≤ D) (near : 0 < T0 → ∀ x, T0 / Bb - D ≤ p2 x - p1 x) (hd : c.a0 * |d2 - d1| ≤ D') :
    (∀ x, gs c d1 (p1 x) = 0 ∧ gs c d2 (p2 x) = 0) ∨ T0 ≤ 2 * Bb * D + Bb / (Real.pi * c.G) * D' + 2 * (L + T / A) * A * (1 + c.eps) * Bb / (Real.pi * c.G * m0) * w := by
  have G := c.hG; have ee := c.he; have pi := Real.pi_pos
  have D0' : 0 ≤ D' := (mul_nonneg c.ha.le (abs_nonneg _)).trans hd
  have w0 : 0 ≤ w := (abs_nonneg _).trans (hw 0)
  have r1 : 0 ≤ 2 * Bb * D := by positivity
  have r2 : 0 ≤ Bb / (Real.pi * c.G) * D' := by positivity
  have r3 : 0 ≤ 2 * (L + T / A) * A * (1 + c.eps) * Bb / (Real.pi * c.G * m0) * w := by positivity
  by_cases t0 : T0 ≤ 2 * Bb * D
  · exact .inr (by linarith)
  push Not at t0
  by_cases t1 : T0 ≤ Bb / (Real.pi * c.G) * D'
  · exact .inr (by linarith)
  push Not at t1
  have T00 : 0 < T0 := r1.trans_lt t0
  have s0 : 0 < T0 / (2 * Bb) := by positivity
  have sD : D ≤ T0 / (2 * Bb) := by rw [le_div_iff₀ (by positivity)]; linarith
  have e : T0 / Bb = 2 * (T0 / (2 * Bb)) := by field_simp
  have gp := fun x => gap c (p1 := p1 x) (p2 := p2 x) h1 h2 s0 (by have := near T00 x; rw [e] at this; linarith) (by
    refine hd.trans ?_
    have : Bb / (Real.pi * c.G) * D' * (Real.pi * c.G) ≤ T0 * (Real.pi * c.G) := mul_le_mul_of_nonneg_right t1.le (by positivity)
    rw [show Bb / (Real.pi * c.G) * D' * (Real.pi * c.G) = Bb * D' by field_simp] at this
    rw [show 2 * Real.pi * c.G * (T0 / (2 * Bb)) = T0 * (Real.pi * c.G) / Bb by field_simp, le_div_iff₀ hB]; linarith)
  have k : 0 < 2 * Real.pi * c.G / (1 + c.eps) := by positivity
  rcases window hA ((gs_cont c h1).comp c1) ((gs_cont c h2).comp c2) e1 e2 (fun x => by simp only [Function.comp, q1 x]) (fun x => by simp only [Function.comp, q2 x]) f1 f2 hL (fun x y _ => l1 x y) (fun x y _ => l2 x y) hm k1 k2 hw z1 z2
    (fun x => (gp x).1) (mul_pos k s0) (fun x => (gp x).2.1) (fun x => (gp x).2.2) hT b1 b2 with z | z
  · exact .inl z
  · refine .inr ?_
    have : T0 ≤ 2 * (L + T / A) * A * (1 + c.eps) * Bb / (Real.pi * c.G * m0) * w := by
      rw [show 2 * (L + T / A) * A * (1 + c.eps) * Bb / (Real.pi * c.G * m0) * w = 2 * (L + T / A) * A * w * ((1 + c.eps) * Bb / (Real.pi * c.G * m0)) by ring]
      rw [show m0 * (2 * Real.pi * c.G / (1 + c.eps) * (T0 / (2 * Bb))) = T0 / ((1 + c.eps) * Bb / (Real.pi * c.G * m0)) by field_simp] at z
      rwa [div_le_iff₀ (by positivity)] at z
    linarith
end LCC15
