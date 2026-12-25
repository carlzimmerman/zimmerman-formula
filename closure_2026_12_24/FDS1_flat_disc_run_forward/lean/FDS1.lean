import Mathlib

/-! FDS1: the exact algebra used by the flat-galaxy runs. It certifies algebra, not physics, and no number or word.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled. -/

namespace FDS1

/-- The state at rest. The push's response is D(E) = E/(1+E) + eps E (in units of a0). Where the push balances gravity (E = g),
what ordinary matter must supply is g - D(g) = g (g/(1+g) - eps): the galaxy law. -/
theorem rest_is_the_law (g eps : ℝ) (hg : 0 ≤ g) : g - (g / (1 + g) + eps * g) = g * (g / (1 + g) - eps) := by
  have h : (1 + g) ≠ 0 := by positivity
  field_simp
  ring

/-- With eps = 0 and gN the pull of ordinary matter, the pull is (gN + sqrt(gN^2 + 4 gN))/2. -/
theorem law_solved (g gN : ℝ) (hg : 0 < g) (h : g * (g / (1 + g)) = gN) : g = (gN + Real.sqrt (gN ^ 2 + 4 * gN)) / 2 := by
  have h1 : (1 + g) ≠ 0 := by positivity
  have h2 : g ^ 2 = gN * (1 + g) := by
    rw [← h]; field_simp
  have h3 : gN ^ 2 + 4 * gN = (2 * g - gN) ^ 2 := by nlinarith
  have h4 : 0 ≤ 2 * g - gN := by
    have : gN ≤ g := by
      rw [← h]
      have : g / (1 + g) ≤ 1 := by rw [div_le_one (by positivity)]; linarith
      nlinarith
    linarith
  rw [h3, Real.sqrt_sq h4]; ring

/-- The two numbers read from a run are unique: pulls made as a((1-s) round + s flat) at two places where the two shapes are not
proportional give back the strength a and the share s. -/
theorem share_unique (r1 r2 f1 f2 a s b t : ℝ) (hd : r1 * f2 - r2 * f1 ≠ 0) (ha : a ≠ 0)
    (h1 : a * ((1 - s) * r1 + s * f1) = b * ((1 - t) * r1 + t * f1))
    (h2 : a * ((1 - s) * r2 + s * f2) = b * ((1 - t) * r2 + t * f2)) : a = b ∧ s = t := by
  have e1 : (a * (1 - s) - b * (1 - t)) * (r1 * f2 - r2 * f1) = 0 := by linear_combination f2 * h1 - f1 * h2
  have e2 : (a * s - b * t) * (r1 * f2 - r2 * f1) = 0 := by linear_combination r1 * h2 - r2 * h1
  have g1 := (mul_eq_zero.mp e1).resolve_right hd
  have g2 := (mul_eq_zero.mp e2).resolve_right hd
  have hab : a = b := by linarith
  subst hab
  exact ⟨rfl, mul_left_cancel₀ ha (by linarith)⟩

/-- Why the step had to be halved. For a swing of frequency w stepped by dt, the leapfrog step's matrix has determinant 1 and trace
2 - (w dt)^2; it keeps the swing bounded only while the trace is above -2, that is while w dt < 2. -/
theorem step_limit (w dt : ℝ) (hw : 0 < w) (hdt : 0 < dt) : -2 < 2 - (w * dt) ^ 2 ↔ w * dt < 2 := by
  have h : 0 < w * dt := mul_pos hw hdt
  constructor
  · intro H; nlinarith
  · intro H; nlinarith

/-- A meeting keeps momentum and pays warmth q(2-q)/4 w^2 for two bits of unit mass; for 0 < q ≤ 1 it never adds motion. -/
theorem meeting_keeps_momentum (u v q : ℝ) : (u - q / 2 * (u - v)) + (v + q / 2 * (u - v)) = u + v := by ring

theorem meeting_warmth (u v q : ℝ) : (u ^ 2 + v ^ 2) / 2 - ((u - q / 2 * (u - v)) ^ 2 + (v + q / 2 * (u - v)) ^ 2) / 2 = q * (2 - q) / 4 * (u - v) ^ 2 := by ring

theorem meeting_never_adds (u v q : ℝ) (h0 : 0 ≤ q) (h1 : q ≤ 2) : ((u - q / 2 * (u - v)) ^ 2 + (v + q / 2 * (u - v)) ^ 2) / 2 ≤ (u ^ 2 + v ^ 2) / 2 := by
  have := meeting_warmth u v q
  have : 0 ≤ q * (2 - q) / 4 * (u - v) ^ 2 := by have := sub_nonneg.mpr h1; positivity
  linarith

end FDS1

#print axioms FDS1.rest_is_the_law
#print axioms FDS1.law_solved
#print axioms FDS1.share_unique
#print axioms FDS1.step_limit
#print axioms FDS1.meeting_keeps_momentum
#print axioms FDS1.meeting_warmth
#print axioms FDS1.meeting_never_adds
