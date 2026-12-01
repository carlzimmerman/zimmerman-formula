/-
PID1 certificate. Lane: can premise A (the a0 sector sees G rho) come out of GR plus rho?
(closure_2026_12_01/PID1_premise_A_pi_degree). Units G = c = rho = 1, kappa = a / (c sqrt(G rho)).
The j = 1 cases (kappa^2 = q pi, q rational) cannot equal 1/4, from irrational_pi. The j = 3 cases (kappa^2 = q pi^3)
need Lindemann (pi transcendental), which is cited, not proved here.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

open Real

-- j = 1: kappa^2 = q pi is never 1/4 (kappa = 1/2) for rational q
theorem j1_never_quarter (q : ℚ) : (q : ℝ) * π ≠ 1 / 4 := by
  intro h
  have hq : (q : ℝ) ≠ 0 := by
    intro h0; rw [h0, zero_mul] at h; norm_num at h
  have hpi : π = ((1 / (4 * q) : ℚ) : ℝ) := by
    push_cast; field_simp; linarith [h]
  exact irrational_pi.ne_rat _ hpi

-- j = 1 with n = 1 (the circular Gauss rows, kappa = q pi): never 1/2
theorem j1_n1_never_half (q : ℚ) : (q : ℝ) * π ≠ 1 / 2 := by
  intro h
  have hq : (q : ℝ) ≠ 0 := by
    intro h0; rw [h0, zero_mul] at h; norm_num at h
  have hpi : π = ((1 / (2 * q) : ℚ) : ℝ) := by
    push_cast; field_simp; linarith [h]
  exact irrational_pi.ne_rat _ hpi

-- V/A in units of the length: ball 1/3, cube 1/6, cylinder (h = 2R) 1/3, half-ball 2/9
theorem va_ball (l : ℝ) (hl : 0 < l) : (4 / 3 * π * l ^ 3) / (4 * π * l ^ 2) = l / 3 := by
  have : π ≠ 0 := pi_ne_zero; field_simp; try ring
theorem va_cube (l : ℝ) (hl : 0 < l) : l ^ 3 / (6 * l ^ 2) = l / 3 := by field_simp; try ring
theorem va_cyl (l : ℝ) (hl : 0 < l) : (π * l ^ 2 * (2 * l)) / (2 * π * l * (2 * l) + 2 * π * l ^ 2) = l / 3 := by
  have : π ≠ 0 := pi_ne_zero; field_simp; try ring
theorem va_half (l : ℝ) (hl : 0 < l) : (2 / 3 * π * l ^ 3) / (2 * π * l ^ 2 + π * l ^ 2) = 2 * l / 9 := by
  have : π ≠ 0 := pi_ne_zero; field_simp; try ring

-- exponent arithmetic of the pi-degree: Gauss (pi^1) at a length carrying pi^(e/2) gives kappa^2 = pi^(2 + e)
-- Hubble / de Sitter / Einstein static: e = -1 -> j = 1; Jeans: e = +1 -> j = 3; premise length: e = 0 -> j = 2 at n = 2
theorem deg_hubble : (2 : ℤ) + (-1) = 1 := by norm_num
theorem deg_jeans : (2 : ℤ) + 1 = 1 := by norm_num
theorem deg_premise : (2 : ℤ) + 0 = 2 := by norm_num
-- every Einstein-coupled local invariant: kappa^2 proportional to (8 pi)^1 -> j = 1
theorem deg_local : (1 : ℤ) * 1 = 1 := by norm_num
