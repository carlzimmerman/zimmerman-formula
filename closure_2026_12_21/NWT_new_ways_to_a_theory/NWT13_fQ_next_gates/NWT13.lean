/- NWT13: algebra that carries the word. f(Q) with F = f'(Q) = mu(u) = u/(1+u). Lean certifies that the conclusions follow from the
   premises (the equations printed by nwt13.py), not the premises. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED. -/
import Mathlib

namespace NWT13

/-- Gate 1a: r F' (b - c) = 0 forces isotropy wherever F' is not zero. -/
theorem isotropic (r F1 D : ℝ) (hr : 0 < r) (hF : F1 ≠ 0) (h : 4 * r * D * F1 = 0) : D = 0 := by
  have h2 : (4 * r * F1) * D = 0 := by linarith
  rcases mul_eq_zero.mp h2 with h3 | h3
  · exact absurd h3 (mul_ne_zero (by positivity) hF)
  · exact h3

/-- Gate 2b: the four conditions (names: A = G^t_tr, B = G^r_tt, C = G^r_thth, D = G^t_tt, E = G^r_tr, b = R'/R, v = Rdot/R). -/
theorem four_conditions (r A B C D E b v : ℝ) (hr : 0 < r)
    (htt : A * r ^ 2 - B * r ^ 2 - 2 * C + 2 * b * r ^ 2 - 4 * r = 0)
    (htr : D - E + 2 * v = 0)
    (hrr : A * r ^ 2 - B * r ^ 2 + 2 * C + 2 * b * r ^ 2 = 0)
    (han : A * r + B * r + 2 * b * r - 2 = 0) :
    C = -r ∧ B = 0 ∧ A = 2 / r - 2 * b ∧ D = E - 2 * v := by
  have hC : C = -r := by linarith
  have h1 : r * (A * r - B * r + 2 * b * r - 2) = 0 := by rw [hC] at hrr; linarith
  have h2 : A * r - B * r + 2 * b * r - 2 = 0 := (mul_eq_zero.mp h1).resolve_left hr.ne'
  have h3 : r * B = 0 := by linarith
  have hB : B = 0 := (mul_eq_zero.mp h3).resolve_left hr.ne'
  refine ⟨hC, hB, ?_, by linarith⟩
  rw [hB] at h2
  field_simp
  linarith

/-- mu is increasing. -/
theorem mu_mono (a b : ℝ) (ha : 0 ≤ a) (hab : a ≤ b) : a / (1 + a) ≤ b / (1 + b) := by
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith

/-- Ceiling: if |Q| inside is at least its cosmic value (u^2 >= uF^2), the boost 1/F is at most 1/mu(uF). -/
theorem ceiling (u uF : ℝ) (hF : 0 < uF) (hu : 0 ≤ u) (h : uF ^ 2 ≤ u ^ 2) :
    1 / (u / (1 + u)) ≤ 1 / (uF / (1 + uF)) := by
  have h1 : uF ≤ u := by nlinarith
  exact one_div_le_one_div_of_le (by positivity) (mu_mono uF u hF.le h1)

/-- Canonical: with uF >= 12 the boost is at most 13/12. -/
theorem canonical_ceiling (u : ℝ) (hu : 12 ≤ u) : 1 / (u / (1 + u)) ≤ 13 / 12 := by
  have h := ceiling u 12 (by norm_num) (by linarith) (by nlinarith)
  norm_num at h ⊢
  linarith

/-- Alt: with uF >= 10 the boost is at most 11/10. -/
theorem alt_ceiling (u : ℝ) (hu : 10 ≤ u) : 1 / (u / (1 + u)) ≤ 11 / 10 := by
  have h := ceiling u 10 (by norm_num) (by linarith) (by nlinarith)
  norm_num at h ⊢
  linarith

/-- The law asks for more than 3.7 at y = 1/10: the root of n (n - 1) = 1/y = 10 exceeds 3.7. -/
theorem law_boost (n : ℝ) (hn : 0 < n) (h : n * (n - 1) = 10) : 37 / 10 < n := by nlinarith

#print axioms isotropic
#print axioms four_conditions
#print axioms ceiling
#print axioms canonical_ceiling
#print axioms alt_ceiling
#print axioms law_boost
end NWT13
