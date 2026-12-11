import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# BHR1 — closed-form black-hole scalings in form B (real-field algebra)

Lane BHR1 (criteria FROZEN_CRITERIA.md). Carl's decision (2026-12-10). Information only; adopts nothing; changes no
gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. No footing is chosen here (a0 is a positive parameter).

Certified:
* `weight_formB`      : the King shell weight in form B's law is W_King * g/(a0 + g).
* `weight_formB_R`    : the same as W_King / (1 + a0 R/(2 sigma^2)).
* `weight_newton`     : a0 = 0 returns King's weight (control K0).
* `M_sigma_of_balance`: Eddington momentum = W_King gives M = f kappa_es sigma^4/(pi G^2).
* `rinfl_over_rM_sq`  : on that M, (r_infl/r_M)^2 = f kappa_es a0/(pi G), sigma-independent.
* `Q_eq`              : (r_M/r_infl)^2 = sigma^4/(G M a0).
* `deep_fraction`     : deep virial sigma^4 = (4/81) G M_b a0 and M_BH = eps M_b give M_BH = eps (81/4) sigma^4/(G a0).
* `TH_at_a0`          : surface gravity c^4/(4 G M) at M_a0 = c^4/(4 G a0) equals a0, and T_H = hbar a0/(2 pi c k_B).
* `dS_over_U`         : with a0 = kappa c sqrt(G rho), rho = 3 H^2/(8 pi G): T_dS/T_U = 1/(kappa sqrt(3/(8 pi))).
-/

namespace BHR1

open Real

/-- King's shell weight in an isothermal tracer: 4 f sigma^4 / G. -/
noncomputable def WKing (f σ G : ℝ) : ℝ := 4 * f * σ ^ 4 / G

/-- Form B: g = 2 sigma^2/R, the law g_N = g^2/(a0 + g), M_b = R^2 g_N / G; the shell weight f M_b g. -/
theorem weight_formB (f σ G R a0 : ℝ) (hσ : 0 < σ) (hG : 0 < G) (hR : 0 < R) (ha : 0 ≤ a0) :
    let g := 2 * σ ^ 2 / R
    let gN := g ^ 2 / (a0 + g)
    let Mb := R ^ 2 * gN / G
    f * Mb * g = WKing f σ G * (g / (a0 + g)) := by
  intro g gN Mb
  have hg : 0 < g := by positivity
  have hag : 0 < a0 + g := by linarith
  simp only [Mb, gN, g, WKing] at *
  field_simp
  ring

theorem weight_formB_R (f σ G R a0 : ℝ) (hσ : 0 < σ) (_hG : 0 < G) (hR : 0 < R) (ha : 0 ≤ a0) :
    let g := 2 * σ ^ 2 / R
    WKing f σ G * (g / (a0 + g)) = WKing f σ G / (1 + a0 * R / (2 * σ ^ 2)) := by
  intro g
  have hg : 0 < g := by positivity
  have h1 : 0 < 1 + a0 * R / (2 * σ ^ 2) := by positivity
  have hag : 0 < a0 + g := by linarith
  simp only [g]
  field_simp
  ring

theorem weight_newton (f σ G R : ℝ) (hσ : 0 < σ) (hR : 0 < R) :
    let g := 2 * σ ^ 2 / R
    WKing f σ G * (g / (0 + g)) = WKing f σ G := by
  intro g
  have hg : 0 < g := by positivity
  rw [zero_add, div_self hg.ne', mul_one]

/-- Eddington momentum L_Edd/c = 4 pi G M / k balancing King's weight. -/
theorem M_sigma_of_balance (f k σ G M : ℝ) (hk : 0 < k) (hG : 0 < G)
    (hbal : 4 * π * G * M / k = WKing f σ G) : M = f * k * σ ^ 4 / (π * G ^ 2) := by
  unfold WKing at hbal
  have hpi : 0 < π := pi_pos
  field_simp at hbal ⊢
  nlinarith [hbal]

theorem rinfl_over_rM_sq (f k σ G a0 : ℝ) (hf : 0 < f) (hk : 0 < k) (hσ : 0 < σ) (hG : 0 < G) (ha : 0 < a0) :
    let M := f * k * σ ^ 4 / (π * G ^ 2)
    (G * M / σ ^ 2) ^ 2 / (G * M / a0) = f * k * a0 / (π * G) := by
  intro M
  have hpi : 0 < π := pi_pos
  have hM : 0 < M := by positivity
  simp only [M]
  field_simp

theorem Q_eq (σ G M a0 : ℝ) (hσ : 0 < σ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) :
    (G * M / a0) / (G * M / σ ^ 2) ^ 2 = σ ^ 4 / (G * M * a0) := by
  field_simp

theorem deep_fraction (ε σ G Mb a0 : ℝ) (hG : 0 < G) (ha : 0 < a0)
    (hvir : σ ^ 4 = 4 / 81 * G * Mb * a0) : ε * Mb = ε * (81 / 4) * σ ^ 4 / (G * a0) := by
  rw [hvir]
  field_simp

/-- Schwarzschild surface gravity as an acceleration. -/
noncomputable def kappaS (c G M : ℝ) : ℝ := c ^ 4 / (4 * G * M)

theorem TH_at_a0 (c G a0 hbar kB : ℝ) (hc : 0 < c) (hG : 0 < G) (ha : 0 < a0) :
    kappaS c G (c ^ 4 / (4 * G * a0)) = a0 ∧
    hbar * kappaS c G (c ^ 4 / (4 * G * a0)) / (2 * π * c * kB) = hbar * a0 / (2 * π * c * kB) := by
  have h : kappaS c G (c ^ 4 / (4 * G * a0)) = a0 := by
    unfold kappaS
    field_simp
  exact ⟨h, by rw [h]⟩

theorem sqrt_tie (κ c G H : ℝ) (hG : 0 < G) (hH : 0 < H) :
    κ * c * Real.sqrt (G * (3 * H ^ 2 / (8 * π * G))) = κ * Real.sqrt (3 / (8 * π)) * c * H := by
  have hpi : 0 < π := pi_pos
  have e : G * (3 * H ^ 2 / (8 * π * G)) = 3 / (8 * π) * H ^ 2 := by field_simp
  rw [e, Real.sqrt_mul (by positivity), Real.sqrt_sq hH.le]
  ring

theorem dS_over_U (κ c G H hbar kB : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hH : 0 < H)
    (hh : 0 < hbar) (hk : 0 < kB) :
    let a0 := κ * c * Real.sqrt (G * (3 * H ^ 2 / (8 * π * G)))
    (hbar * H / (2 * π * kB)) / (hbar * a0 / (2 * π * c * kB)) = 1 / (κ * Real.sqrt (3 / (8 * π))) := by
  intro a0
  have hpi : 0 < π := pi_pos
  have hs : 0 < Real.sqrt (3 / (8 * π)) := Real.sqrt_pos.mpr (by positivity)
  simp only [a0]
  rw [sqrt_tie κ c G H hG hH]
  field_simp

end BHR1

#print axioms BHR1.weight_formB
#print axioms BHR1.weight_formB_R
#print axioms BHR1.weight_newton
#print axioms BHR1.M_sigma_of_balance
#print axioms BHR1.rinfl_over_rM_sq
#print axioms BHR1.Q_eq
#print axioms BHR1.deep_fraction
#print axioms BHR1.TH_at_a0
#print axioms BHR1.dS_over_U
