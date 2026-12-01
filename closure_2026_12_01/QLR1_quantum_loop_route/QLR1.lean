/-
QLR1 certificate. Lane: can a quantum loop factor cancel GR's odd pi and give kappa = 1/2?
(closure_2026_12_01/QLR1_quantum_loop_route).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

open Real

-- Part 1: (hbar, G, rho, c) = (1, 2, 1, -5) solves the M, L, T dimension equations
-- hbar = M L^2 T^-1, G = M^-1 L^3 T^-2, rho = M L^-3, c = L T^-1
theorem dim_M : (1 : ℤ) * 1 + 2 * (-1) + 1 * 1 + (-5) * 0 = 0 := by norm_num
theorem dim_L : (1 : ℤ) * 2 + 2 * 3 + 1 * (-3) + (-5) * 1 = 0 := by norm_num
theorem dim_T : (1 : ℤ) * (-1) + 2 * (-2) + 1 * 0 + (-5) * (-1) = 0 := by norm_num

-- S_dS of rho's de Sitter space: pi R^2 c^3/(hbar G) with R^2 = 3 c^2/(8 pi G rho) is (3/8)/Pi; pi cancels
theorem sds_coeff : π * (3 / (8 * π)) = 3 / 8 := by
  have : π ≠ 0 := pi_ne_zero; field_simp

-- parity: a vacuum energy ~ m^D carries the loop factor (4 pi)^(-D/2); in kappa^2 (kappa ~ m) it is (4 pi)^(-1)
-- for every D: the pi exponent in kappa^2 is -(D/2) * (2/D) = -1, odd
theorem loop_parity_D (D : ℚ) (h : D ≠ 0) : -(D / 2) * (2 / D) = -1 := by field_simp
-- in D = 4: 1/(16 pi^2) = (4 pi)^-2 enters kappa^4, hence pi^-1 in kappa^2
theorem loop_parity_4 : (-2 : ℤ) = 2 * (-1) := by norm_num

-- an odd pi-power in kappa^2 with rational coefficient can never give kappa^2 = 1/4 (j = 1 case)
theorem odd_never_quarter (q : ℚ) : (q : ℝ) * π ≠ 1 / 4 := by
  intro h
  have hq : (q : ℝ) ≠ 0 := by
    intro h0; rw [h0, zero_mul] at h; norm_num at h
  have hpi : π = ((1 / (4 * q) : ℚ) : ℝ) := by
    push_cast; field_simp; linarith [h]
  exact irrational_pi.ne_rat _ hpi
-- j = -1 case: kappa^2 = q / pi
theorem odd_inv_never_quarter (q : ℚ) : (q : ℝ) / π ≠ 1 / 4 := by
  intro h
  have hp : π ≠ 0 := pi_ne_zero
  have hpi : π = ((4 * q : ℚ) : ℝ) := by
    push_cast; field_simp at h; linarith [h]
  exact irrational_pi.ne_rat _ hpi
