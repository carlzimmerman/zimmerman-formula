/-
NEON09 algebra certificate. Lane: the open corners of NEON07 part B (the gauged clock), folder
neon_push/work/NEON09_gauged_clock_corners. Written by Claude (Opus) as a follow-up to NEON07 on an opening named in
round 3 to Gemini's Neon; not Neon's work. It certifies only algebraic steps the lane uses; not the physics, and no
number, label or verdict.
Q1
  periodic_mean_div_zero: on a periodic lattice the sum of a discrete divergence G(i+1) - G(i) is 0 (V4, every order).
  nonneg_zero_mean: nonnegative charges with zero sum are all zero (V4 with rule 3's positivity).
  gauss_hom_neutral: q J = div G with div G = 0 and q /= 0 gives J = 0 (V0 on a homogeneous slice).
  proca_detT, proca_detT_pos, proca_detT_massless: V1a's kinetic determinant A m^2/D, its sign, and its zero at m = 0.
  proca_energy: B_0 = q rho/m^2 gives (m^2/2) B_0^2 = q^2 rho^2/(2 m^2).
Q2
  q2_elim: eliminating e from (1/2) e^2 + alpha e y gives -(alpha^2/2) y^2 (the effective c14 shift).
  K0_frw_pos: 0 < delta < 2 gives 2 (2 - delta)/delta > 0 (the FRW pole lifted).
  K0_neg: C_eff < 0 gives 2 C_eff/(2 - C_eff) < 0 (the ghost in screened regions).
  transverse_det: det [[1, alpha], [alpha, c]] = c - alpha^2.
Q3
  m0_identity: (g - eta (g - n)) . g = (1 - eta)|g|^2 + eta n . g (two components shown; the identity is per component).
  aligned_positive: for g_ph = lambda g_b with lambda >= 0 and eta < 1, (1 + lambda)(1 + (1 - eta) lambda) > 0.
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

open Finset BigOperators

theorem periodic_mean_div_zero (n : ℕ) (G : ℕ → ℝ) (hper : G n = G 0) :
    ∑ i ∈ range n, (G (i + 1) - G i) = 0 := by
  rw [Finset.sum_range_sub]
  rw [hper]
  ring

theorem nonneg_zero_mean (n : ℕ) (rho : ℕ → ℝ) (h : ∀ i ∈ range n, 0 ≤ rho i)
    (hs : ∑ i ∈ range n, rho i = 0) : ∀ i ∈ range n, rho i = 0 :=
  (Finset.sum_eq_zero_iff_of_nonneg h).mp hs

theorem gauss_hom_neutral (q J divG : ℝ) (hq : q ≠ 0) (hdiv : divG = 0) (h : q * J = divG) : J = 0 := by
  rw [hdiv] at h
  rcases mul_eq_zero.mp h with h' | h'
  · exact absurd h' hq
  · exact h'

theorem proca_detT (A k q m : ℝ) (hD : k ^ 2 + A * q ^ 2 + m ^ 2 ≠ 0) :
    (1 - k ^ 2 / (k ^ 2 + A * q ^ 2 + m ^ 2)) * (A - A ^ 2 * q ^ 2 / (k ^ 2 + A * q ^ 2 + m ^ 2))
      - (k * A * q / (k ^ 2 + A * q ^ 2 + m ^ 2)) ^ 2 = A * m ^ 2 / (k ^ 2 + A * q ^ 2 + m ^ 2) := by
  field_simp
  ring

theorem proca_detT_pos (A k q m : ℝ) (hA : 0 < A) (hm : m ≠ 0) :
    0 < A * m ^ 2 / (k ^ 2 + A * q ^ 2 + m ^ 2) := by
  have hm2 : 0 < m ^ 2 := by positivity
  have hD : 0 < k ^ 2 + A * q ^ 2 + m ^ 2 := by
    have : 0 ≤ A * q ^ 2 := mul_nonneg hA.le (sq_nonneg q)
    nlinarith [sq_nonneg k]
  exact div_pos (mul_pos hA hm2) hD

theorem proca_detT_massless (A k q : ℝ) : A * (0 : ℝ) ^ 2 / (k ^ 2 + A * q ^ 2 + 0 ^ 2) = 0 := by
  simp

theorem proca_energy (m q rho B0 : ℝ) (hm : m ≠ 0) (hB : B0 = q * rho / m ^ 2) :
    m ^ 2 / 2 * B0 ^ 2 = q ^ 2 * rho ^ 2 / (2 * m ^ 2) := by
  rw [hB]
  field_simp

theorem q2_elim (alpha y : ℝ) :
    (1 / 2 : ℝ) * (-(alpha * y)) ^ 2 + alpha * (-(alpha * y)) * y = -(alpha ^ 2 / 2) * y ^ 2 := by
  ring

theorem K0_frw_pos (delta : ℝ) (h0 : 0 < delta) (h2 : delta < 2) : 0 < 2 * (2 - delta) / delta := by
  have : 0 < 2 * (2 - delta) := by linarith
  exact div_pos this h0

theorem K0_neg (C : ℝ) (hC : C < 0) : 2 * C / (2 - C) < 0 := by
  have hden : 0 < 2 - C := by linarith
  have hnum : 2 * C < 0 := by linarith
  exact div_neg_of_neg_of_pos hnum hden

theorem transverse_det (alpha c : ℝ) : 1 * c - alpha * alpha = c - alpha ^ 2 := by
  ring

theorem m0_identity (gx gy nx ny eta : ℝ) :
    (gx - eta * (gx - nx)) * gx + (gy - eta * (gy - ny)) * gy
      = (1 - eta) * (gx ^ 2 + gy ^ 2) + eta * (nx * gx + ny * gy) := by
  ring

theorem aligned_positive (lam eta : ℝ) (hl : 0 ≤ lam) (he : eta < 1) :
    0 < (1 + lam) * (1 + (1 - eta) * lam) := by
  have h1 : 0 < 1 + lam := by linarith
  have h2 : 0 < 1 + (1 - eta) * lam := by
    have : 0 ≤ (1 - eta) * lam := mul_nonneg (by linarith) hl
    linarith
  exact mul_pos h1 h2
