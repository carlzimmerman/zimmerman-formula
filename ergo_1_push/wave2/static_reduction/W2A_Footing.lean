import Mathlib

/-!
# W2A — the explicit canonical / alternative footing identity

`a0 = kappa c sqrt(G rho)` with `kappa = 1/2`. Under the flat-Friedmann premise
`rho_crit = 3 H^2 / (8 pi G)`:

* canonical footing `rho = rho_Lambda = Omega_Lambda rho_crit`:
  `a0 = sqrt(Omega_Lambda) c H / Z`;
* alternative footing `rho = rho_crit`:
  `a0 = c H / Z`;

with `Z = sqrt(32 pi/3) = 4 sqrt(2 pi/3) = 2 sqrt(8 pi/3)`. The two footings differ by
exactly `sqrt(Omega_Lambda)` and are never pooled. This is an algebraic identity under
the stated premise; it does not derive `kappa = 1/2`, `Omega_Lambda` or `H`.
-/

namespace W2A

open Real

noncomputable section

/-- `Z = 4 sqrt(2 pi / 3) = 2 sqrt(8 pi / 3)` -/
def Z : ℝ := 2 * Real.sqrt (8 * Real.pi / 3)

lemma Z_pos : 0 < Z := by unfold Z; positivity

lemma Z_sq : Z ^ 2 = 32 * Real.pi / 3 := by
  unfold Z
  rw [mul_pow, Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)]
  ring

/-- flat-Friedmann critical density `3 H^2/(8 pi G)` -/
def rhoCrit (G H : ℝ) : ℝ := 3 * H ^ 2 / (8 * Real.pi * G)

/-- canonical (dark-energy) density `Omega_Lambda rho_crit` -/
def rhoLambda (G H Om : ℝ) : ℝ := Om * rhoCrit G H

/-- CANONICAL FOOTING: `a0 = (1/2) c sqrt(G rho_Lambda)` implies
`a0 = sqrt(Omega_Lambda) c H / Z`. -/
theorem a0_canonical {c G H Om a0 : ℝ} (hc : 0 < c) (hG : 0 < G) (hH : 0 < H)
    (hOm : 0 < Om) (ha0 : a0 = c * Real.sqrt (G * rhoLambda G H Om) / 2) :
    a0 = Real.sqrt Om * c * H / Z := by
  have hrho : 0 < rhoLambda G H Om := by unfold rhoLambda rhoCrit; positivity
  have hs2 : Real.sqrt (G * rhoLambda G H Om) ^ 2 = G * rhoLambda G H Om :=
    Real.sq_sqrt (by positivity)
  have ha0sq : a0 ^ 2 = c ^ 2 * (G * rhoLambda G H Om) / 4 := by
    rw [ha0, div_pow, mul_pow, hs2]; ring
  have hright : (Real.sqrt Om * c * H / Z) ^ 2 = c ^ 2 * (G * rhoLambda G H Om) / 4 := by
    rw [div_pow, Z_sq, mul_pow, mul_pow, Real.sq_sqrt hOm.le]
    unfold rhoLambda rhoCrit
    field_simp [Real.pi_pos.ne', hG.ne', hH.ne']
    ring
  have hsq : a0 ^ 2 = (Real.sqrt Om * c * H / Z) ^ 2 := ha0sq.trans hright.symm
  have ha0pos : 0 < a0 := by rw [ha0]; positivity
  have hzpos : 0 < Real.sqrt Om * c * H / Z := by
    apply div_pos
    · positivity
    · exact Z_pos
  have hz : (a0 - Real.sqrt Om * c * H / Z) * (a0 + Real.sqrt Om * c * H / Z) = 0 := by
    nlinarith
  rcases mul_eq_zero.mp hz with h | h
  · linarith
  · have : 0 < a0 + Real.sqrt Om * c * H / Z := by linarith
    linarith

/-- ALTERNATIVE FOOTING: `a0 = (1/2) c sqrt(G rho_crit)` implies `a0 = c H / Z`. -/
theorem a0_alternative {c G H a0 : ℝ} (hc : 0 < c) (hG : 0 < G) (hH : 0 < H)
    (ha0 : a0 = c * Real.sqrt (G * rhoCrit G H) / 2) :
    a0 = c * H / Z := by
  have h : a0 = c * Real.sqrt (G * rhoLambda G H 1) / 2 := by
    rw [ha0]
    simp [rhoLambda]
  simpa using a0_canonical (Om := 1) hc hG hH (by norm_num : (0 : ℝ) < 1) h

/-- the two footings differ by exactly `sqrt(Omega_Lambda)` -/
theorem footing_ratio {c G H Om a0can a0alt : ℝ} (hc : 0 < c) (hG : 0 < G) (hH : 0 < H)
    (hOm : 0 < Om)
    (hcan : a0can = c * Real.sqrt (G * rhoLambda G H Om) / 2)
    (halt : a0alt = c * Real.sqrt (G * rhoCrit G H) / 2) :
    a0can = Real.sqrt Om * a0alt := by
  rw [a0_canonical hc hG hH hOm hcan, a0_alternative hc hG hH halt]
  field_simp [Z_pos.ne']

/-- the canonical footing in terms of `Lambda`, where `rho_Lambda = Lambda/(8 pi G)`:
`a0^2 = c^2 Lambda/(32 pi)`. -/
theorem a0_canonical_Lambda {c G Λ a0 : ℝ} (hc : 0 < c) (hG : 0 < G) (hΛ : 0 < Λ)
    (ha0 : a0 = c * Real.sqrt (G * (Λ / (8 * Real.pi * G))) / 2) :
    a0 ^ 2 = c ^ 2 * Λ / (32 * Real.pi) := by
  have hs2 : Real.sqrt (G * (Λ / (8 * Real.pi * G))) ^ 2 = G * (Λ / (8 * Real.pi * G)) :=
    Real.sq_sqrt (by positivity)
  rw [ha0, div_pow, mul_pow, hs2]
  field_simp [hG.ne', Real.pi_pos.ne']
  ring

end

end W2A
