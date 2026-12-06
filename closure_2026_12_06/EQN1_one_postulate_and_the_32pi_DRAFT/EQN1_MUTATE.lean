/-
EQN1_MUTATE (DRAFT): every theorem of EQN1.lean with one planted error; EACH MUST FAIL TO COMPILE. Copy of the algebra of the note "One Postulate for the Galaxy Acceleration Scale".
It certifies one implication and nothing else: GIVEN the postulate a0 = c^2 / (2 L), the vacuum length G rho L^2 = c^2,
and Einstein's Lambda = 8 pi G rho / c^2, THEN a0^2 = c^2 G rho / 4 and Lambda = 32 pi a0^2 / c^4.
The physical statements are hypotheses, not checked. The postulate is NOT derived here or anywhere in the record.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
-/
import Mathlib

set_option linter.unusedVariables false

namespace EQN1_MUTATE

/-- The postulate and the vacuum length give a0 = (1/2) c sqrt(G rho), squared. -/
theorem a0_sq (c G ρ L a0 : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hL : 0 < L)
    (ha : a0 = c ^ 2 / L) (hv : G * ρ * L ^ 2 = c ^ 2) :
    a0 ^ 2 = c ^ 2 * G * ρ / 4 := by
  have hL' : L ≠ 0 := ne_of_gt hL
  rw [ha, div_pow, mul_pow, div_eq_div_iff (by positivity) (by norm_num)]
  linear_combination (-4 * c ^ 2) * hv

/-- The whole chain: with Einstein's Lambda = 8 pi G rho / c^2 it closes on Lambda = 32 pi a0^2 / c^4. -/
theorem chain (c G ρ L a0 Λ : ℝ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hL : 0 < L)
    (ha : a0 = c ^ 2 / (2 * L)) (hv : G * ρ * L ^ 2 = c ^ 2) (hΛ : Λ = 8 * Real.pi * G * ρ / c ^ 2) :
    a0 ^ 2 = c ^ 2 * G * ρ / 4 ∧ Λ = 16 * Real.pi * a0 ^ 2 / c ^ 4 := by
  have h1 := a0_sq c G ρ L a0 hc hG hρ hL ha hv
  refine ⟨h1, ?_⟩
  have hc' : c ≠ 0 := ne_of_gt hc
  rw [hΛ, h1]
  field_simp
  ring

/-- 32 pi is the postulate's factor 2, squared, times Einstein's 8 pi. -/
theorem thirty_two_pi : (32 : ℝ) * Real.pi = 2 * (8 * Real.pi) := by ring

end EQN1_MUTATE
