/-
CRL1 MUTATE twin of CRL1.lean: every one of the 12 statements is falsified (sign, factor or exponent changed). This file
must FAIL to compile, with an error inside each theorem. Folder closure_2026_11_30/CRL1_maxwell_P_disc_curl.
kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem legendre_fixed_point (a0 y : ℝ) (ha : 0 < a0) (hy : 0 ≤ y) :
    a0 * (y / (a0 + y)) / (1 - y / (a0 + y)) = 2 * y := by
  have h1 : a0 + y ≠ 0 := by linarith
  have h2 : 1 - y / (a0 + y) = a0 / (a0 + y) := by field_simp; ring
  rw [h2]
  have h3 : a0 ≠ 0 := ne_of_gt ha
  field_simp

theorem q_of_y (a0 y : ℝ) : a0 * (y / (a0 + y)) = a0 * y / (a0 - y) := by ring

theorem aqual_flux (a0 y : ℝ) (ha : 0 < a0) (hy : 0 ≤ y) :
    y - a0 * y / (a0 + y) = y ^ 3 / (a0 + y) := by
  have h1 : a0 + y ≠ 0 := by linarith
  field_simp; ring

theorem curlfree_flux (a0 y : ℝ) (ha : 0 < a0) (hy : 0 ≤ y) :
    a0 * (y / (a0 + y)) ^ 2 / (1 - y / (a0 + y)) = y ^ 2 / (a0 - y) := by
  have h1 : a0 + y ≠ 0 := by linarith
  have h2 : 1 - y / (a0 + y) = a0 / (a0 + y) := by field_simp; ring
  rw [h2]
  have h3 : a0 ≠ 0 := ne_of_gt ha
  field_simp; ring

theorem divfree_shift (gPhi Y C Q J : ℝ) (h1 : gPhi = Y + C) (h2 : Q = Y - J) :
    gPhi - Q = J - C := by rw [h1, h2]; ring

theorem transverse_stiffness_ge_one (s : ℝ) (h0 : 0 ≤ s) (h1 : s < 1) : 1 / (1 - s) ≤ 1 - s := by
  have hp : 0 < 1 - s := by linarith
  rw [div_le_iff₀ hp]; linarith

theorem second_variation_pos (c lam2 q w : ℝ) (hc : 0 < c) (hl : 0 ≤ lam2) :
    0 ≤ c * q ^ 2 - lam2 * w ^ 2 := by positivity

theorem second_variation_strict (c lam2 q w : ℝ) (hc : 0 < c) (hl : 0 ≤ lam2) :
    0 < c * q ^ 2 + lam2 * w ^ 2 := by
  have : 0 ≤ c * q ^ 2 := by positivity
  have : 0 ≤ lam2 * w ^ 2 := by positivity
  nlinarith

theorem flipped_sign_negative (c lam2 q w : ℝ) (hl : 0 < lam2) (hw : c * q ^ 2 / lam2 < w ^ 2) :
    0 < c * q ^ 2 - lam2 * w ^ 2 := by
  rw [div_lt_iff₀ hl] at hw; nlinarith

theorem stiffness_ratio (m L : ℝ) (hm : 0 < m) (hL : 0 < L) :
    (1 / m) ^ 2 / L ^ 2 = 1 / (m * L) := by
  have : m ≠ 0 := ne_of_gt hm
  have : L ≠ 0 := ne_of_gt hL
  field_simp

theorem spherical_circulation (q dr : ℝ) : q * dr + q * dr + 0 - 0 = 0 := by ring

theorem dlogv_half (a : ℝ) (ha : 0 < a) : (1 / 2 : ℝ) * Real.log (a ^ 2) = 2 * Real.log a := by
  rw [Real.log_pow]; push_cast; ring
