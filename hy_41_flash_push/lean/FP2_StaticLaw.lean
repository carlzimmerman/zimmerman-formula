-- FP2_StaticLaw.lean : from the cubic free-energy stationarity to the exact galaxy law.
import FP1_Principles
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

namespace FirstPrinciples

/-- Exact algebraic identity behind the variational principle:
    `6 (Phi(x) - Phi(c)) = (x - c)^2 (2x + 4c + 3 gN)` whenever c is stationary. -/
lemma cubic_free_energy_gap (a0 gN c x : ℝ)
    (hstat : c ^ 2 + gN * c = a0 * gN) :
    6 * (cubicFreeEnergy a0 gN x - cubicFreeEnergy a0 gN c)
      = (x - c) ^ 2 * (2 * x + 4 * c + 3 * gN) := by
  unfold cubicFreeEnergy
  rw [← hstat]
  ring

/-- P1 consequence: the stationary point is the UNIQUE global minimizer of the
    cubic free energy on the physical half-line `x >= 0`. -/
theorem calm_stationarity_unique_minimizer {a0 gN gc : ℝ}
    (h : CalmStationarity a0 gN gc) :
    (∀ x ≥ 0, cubicFreeEnergy a0 gN gc ≤ cubicFreeEnergy a0 gN x) ∧
    (∀ x ≥ 0, CalmStationarity a0 gN x → x = gc) := by
  rcases h with ⟨hb, hc, hstat⟩
  constructor
  · intro x hx
    have hgap := cubic_free_energy_gap a0 gN gc x hstat
    have hfac : 0 ≤ (x - gc) ^ 2 * (2 * x + 4 * gc + 3 * gN) := by
      have : 0 ≤ 2 * x + 4 * gc + 3 * gN := by nlinarith
      positivity
    nlinarith
  · intro x hx hxstat
    rcases hxstat with ⟨_, hxeq⟩
    have hdiff : (x - gc) * (x + gc + gN) = 0 := by nlinarith
    rcases mul_eq_zero.mp hdiff with h0 | hsum
    · linarith
    · have hpos : 0 < x + gc + gN + 1 := by nlinarith
      nlinarith

/-- The total inward pull `g = g_N + g_c`. -/
def totalFrom (gN gc : ℝ) : ℝ := gN + gc

/-- MAIN THEOREM 1 (exact galaxy law, no weak-field expansion):
    `g_N = g^2 / (a0 + g)` where `g = g_N + g_c`. -/
theorem law_from_calm_stationarity {a0 gN gc : ℝ}
    (ha : 0 < a0) (h : CalmStationarity a0 gN gc) :
    gN = totalFrom gN gc ^ 2 / (a0 + totalFrom gN gc) := by
  rcases h with ⟨hb, hc, hstat⟩
  unfold totalFrom
  have hden : a0 + (gN + gc) ≠ 0 := by nlinarith
  field_simp [hden]
  nlinarith

/-- Equivalent form without division: `g^2 = g_N (a0 + g)`. -/
theorem law_cross_multiplied {a0 gN gc : ℝ}
    (ha : 0 < a0) (h : CalmStationarity a0 gN gc) :
    totalFrom gN gc ^ 2 = gN * (a0 + totalFrom gN gc) := by
  rcases h with ⟨hb, hc, hstat⟩
  unfold totalFrom
  nlinarith

/-- Explicit closed form: `g_c = (sqrt(g_N^2 + 4 a0 g_N) - g_N)/2`. -/
theorem calm_pull_closed_form {a0 gN gc : ℝ}
    (ha : 0 < a0) (h : CalmStationarity a0 gN gc) :
    gc = (Real.sqrt (gN ^ 2 + 4 * a0 * gN) - gN) / 2 := by
  rcases h with ⟨hb, hc, hstat⟩
  set R := Real.sqrt (gN ^ 2 + 4 * a0 * gN)
  have hquad : (2 * gc + gN) ^ 2 = gN ^ 2 + 4 * a0 * gN := by
    nlinarith
  have hnonneg : 0 ≤ 2 * gc + gN := by nlinarith
  have hsqrt : Real.sqrt (gN ^ 2 + 4 * a0 * gN) = 2 * gc + gN := by
    rw [← hquad, Real.sqrt_sq_eq_abs, abs_of_nonneg hnonneg]
  linarith

/-- MAIN THEOREM 2 (exact BTFR with correction term):
    for a circular orbit in spherical ordinary gravity, `g_N = G M / r^2`,
    `v^2 = r g`, so `v^4 = G M (a0 + g)` EXACTLY. In the weak-field limit
    `g << a0` this gives Milgrom's `v^4 = G M a0`, with relative correction `g/a0`. -/
theorem btfr_exact {a0 gN gc G M r v : ℝ}
    (ha : 0 < a0) (hr : 0 < r) (h : CalmStationarity a0 gN gc)
    (hnewton : gN = G * M / r ^ 2) (horbit : v ^ 2 = r * totalFrom gN gc) :
    v ^ 4 = G * M * (a0 + totalFrom gN gc) := by
  have hcross := law_cross_multiplied ha h
  have hr2 : r ^ 2 ≠ 0 := by positivity
  unfold totalFrom at hcross horbit ⊢
  have hgm : r ^ 2 * gN = G * M := by
    rw [hnewton]
    field_simp [hr2]
  have hv4 : v ^ 4 = r ^ 2 * (gN + gc) ^ 2 := by nlinarith
  have hv4' : v ^ 4 = r ^ 2 * gN * (a0 + (gN + gc)) := by nlinarith
  rw [hgm] at hv4'
  linarith

/-- Weak-field bound: `v^4 / (G M a0) = 1 + g/a0`
    for positive ordinary mass and positive total pull. -/
theorem btfr_relative_correction {a0 gN gc G M r v : ℝ}
    (ha : 0 < a0) (hr : 0 < r)
    (h : CalmStationarity a0 gN gc)
    (hnewton : gN = G * M / r ^ 2) (horbit : v ^ 2 = r * totalFrom gN gc) :
    v ^ 4 = G * M * a0 * (1 + totalFrom gN gc / a0) := by
  have h1 := btfr_exact ha hr h hnewton horbit
  have ha0 : a0 ≠ 0 := ne_of_gt ha
  field_simp [ha0]
  nlinarith

end FirstPrinciples

#print axioms FirstPrinciples.cubic_free_energy_gap
#print axioms FirstPrinciples.calm_stationarity_unique_minimizer
#print axioms FirstPrinciples.law_from_calm_stationarity
#print axioms FirstPrinciples.law_cross_multiplied
#print axioms FirstPrinciples.calm_pull_closed_form
#print axioms FirstPrinciples.btfr_exact
#print axioms FirstPrinciples.btfr_relative_correction
