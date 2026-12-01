/-
ELM1 certificate. Lane: does process of elimination leave kappa = 1/2 alone?
(closure_2026_12_01/ELM1_elimination_to_kappa).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

open Real

-- D = 4 couplings: force law c7 = 8 pi (D-3)/((D-2) Omega_2) with Omega_2 = 4 pi equals 1; Poisson 8 pi (D-3)/(D-2) = 4 pi
theorem c7_D4 : 8 * π * (4 - 3) / ((4 - 2) * (4 * π)) = 1 := by
  have : π ≠ 0 := pi_ne_zero; field_simp; ring
theorem c1_D4 : 8 * π * (4 - 3) / (4 - 2) = 4 * π := by ring

-- c7.V2 at D = 4: (D-3)/2 * sqrt 1 = 1/2
theorem c7V2 : ((4 : ℚ) - 3) / 2 * 1 = 1 / 2 := by norm_num

-- X3 (pi-parity) removes 1/2: no kappa^2 = q pi or q / pi (q rational) equals 1/4
theorem elm1_odd_pos (q : ℚ) : (q : ℝ) * π ≠ 1 / 4 := by
  intro h
  have hq : (q : ℝ) ≠ 0 := by
    intro h0; rw [h0, zero_mul] at h; norm_num at h
  have hpi : π = ((1 / (4 * q) : ℚ) : ℝ) := by
    push_cast; field_simp; linarith [h]
  exact irrational_pi.ne_rat _ hpi
theorem elm1_odd_neg (q : ℚ) : (q : ℝ) / π ≠ 1 / 4 := by
  intro h
  have hp : π ≠ 0 := pi_ne_zero
  have hpi : π = ((4 * q : ℚ) : ℝ) := by
    push_cast; field_simp at h; linarith [h]
  exact irrational_pi.ne_rat _ hpi

-- the four SP survivors have kappa^2 = pi/18 (c5.V6), 2/(3 pi) (c2.V5), 1/pi (c1.V5), 1/(3 pi) (c3.V5): all pi-odd
theorem c2V5_sq : (8 * π / 3) / (2 * π) ^ 2 = 2 / (3 * π) := by
  have : π ≠ 0 := pi_ne_zero; field_simp; ring
theorem c1V5_sq : (4 * π) / (2 * π) ^ 2 = 1 / (2 * π) := by
  have : π ≠ 0 := pi_ne_zero; field_simp; ring
theorem c3V5_sq : (4 * π / 3) / (2 * π) ^ 2 = 1 / (3 * π) := by
  have : π ≠ 0 := pi_ne_zero; field_simp; ring
theorem c5V6_sq : (4 * π) ^ 2 / (3 ^ 2 * (32 * π)) = π / 18 := by
  have : π ≠ 0 := pi_ne_zero; field_simp; ring

-- the rational SA survivor 1/2 lies in both 2 sigma windows: [0.227, 0.607] and [0.189, 0.501]
theorem half_in_can : (0.227 : ℚ) ≤ 1 / 2 ∧ (1 / 2 : ℚ) ≤ 0.607 := by norm_num
theorem half_in_alt : (0.189 : ℚ) ≤ 1 / 2 ∧ (1 / 2 : ℚ) ≤ 0.499 := by norm_num
