/-
TCN1 algebra certificate. Lane: Neon's no-go for theta-coupled khronon actions, folder
closure_2026_12_01/TCN1_theta_coupled_khronon_nogo. It certifies only algebraic steps the lane uses; not the
physics, no number of the lane, and no label.
  ext_high / ext_low: for mu_ext, h(x) = x^3 mu' - ∫ t^2 mu' equals 1/12 for x >= 1/2 and is <= 1/12 below.
  bookkeeping: 2 (x0/3 + (x0^2/3 + C/x0)/x0 - C/(2 x0^2)) = 4 x0/3 + C/x0^2 (the integral bound).
  floor_from_bound / floor_general: 1 <= 4 x0/3 + C/x0^2 at x0 = 1/2 gives C >= 1/12.
  monotone_condition: beta + 4 e^2 I - 4 e^2 x^3 m = beta - 4 e^2 (x^3 m - I) (ds/dx > 0 iff beta > 4 e^2 h).
  kinetic_corrected: with delta theta = k^2 pi - 3 Psidot and pi eliminated, 4 (y + 3p) p - (beta/2) y^2 - 6 p^2
    = (2 (4 + 3 beta)/beta) p^2 at y = 4p/beta.
  kinetic_neon: without -3 Psidot, 4 y p - (beta/2) y^2 - 6 p^2 = (2 (4 - 3 beta)/beta) p^2.
  tachyon_alpha2: beta k^2 ((2 - 2) k^2 - K)/((4 + 3 beta)(2 k^2 + K)) < 0 for beta, K, k > 0.
  bps_match: at K_2 = 0 the corrected omega^2 equals BPS (5.7) with lambda - 1 = beta/2.
  v3s_limit: the dispersion with the dust gradient term at alpha = 2, beta = 0 is -K^2 c k^2/((K + 2k^2)(2k^2 - 3Kc)).
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem ext_high (x : ℝ) (hx : 0 < x) : x ^ 3 * (1 / (4 * x ^ 2)) - (x / 4 - 1 / 12) = 1 / 12 := by
  field_simp
  ring

theorem ext_low (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1 / 2) : 2 * x ^ 3 / 3 ≤ 1 / 12 := by
  have : x ^ 3 ≤ (1 / 2) ^ 3 := pow_le_pow_left₀ h0 h1 3
  nlinarith

theorem bookkeeping (x0 C : ℝ) (hx : 0 < x0) :
    2 * (x0 / 3 + (x0 ^ 2 / 3 + C / x0) / x0 - C / (2 * x0 ^ 2)) = 4 * x0 / 3 + C / x0 ^ 2 := by
  field_simp
  ring

theorem floor_from_bound (C : ℝ) (h : 1 ≤ 4 * (1 / 2 : ℝ) / 3 + C / (1 / 2) ^ 2) : 1 / 12 ≤ C := by
  norm_num at h
  linarith

theorem floor_general (C : ℝ) (h : ∀ x0 : ℝ, 0 < x0 → 1 ≤ 4 * x0 / 3 + C / x0 ^ 2) : 1 / 12 ≤ C :=
  floor_from_bound C (h (1 / 2) (by norm_num))

theorem monotone_condition (β e I x m : ℝ) :
    β + 4 * e ^ 2 * I - 4 * e ^ 2 * x ^ 3 * m = β - 4 * e ^ 2 * (x ^ 3 * m - I) := by ring

theorem kinetic_corrected (β p : ℝ) (hb : β ≠ 0) :
    4 * (4 * p / β + 3 * p) * p - β / 2 * (4 * p / β) ^ 2 - 6 * p ^ 2 = 2 * (4 + 3 * β) / β * p ^ 2 := by
  field_simp
  ring

theorem kinetic_neon (β p : ℝ) (hb : β ≠ 0) :
    4 * (4 * p / β) * p - β / 2 * (4 * p / β) ^ 2 - 6 * p ^ 2 = 2 * (4 - 3 * β) / β * p ^ 2 := by
  field_simp
  ring

theorem tachyon_alpha2 (β K k : ℝ) (hb : 0 < β) (hK : 0 < K) (hk : 0 < k) :
    β * k ^ 2 * ((2 - 2) * k ^ 2 - K) / ((4 + 3 * β) * (2 * k ^ 2 + K)) < 0 := by
  apply div_neg_of_neg_of_pos
  · have : 0 < β * k ^ 2 := by positivity
    nlinarith
  · positivity

theorem bps_match (β α k : ℝ) (hb : 0 < β) (ha : α ≠ 0) (hk : k ≠ 0) :
    β * k ^ 2 * ((2 - α) * k ^ 2 - 0) / ((4 + 3 * β) * (α * k ^ 2 + 0))
      = (β / 2) / (3 * β / 2 + 2) * (2 / α - 1) * k ^ 2 := by
  have h1 : (4 + 3 * β) ≠ 0 := by positivity
  have h2 : (3 * β / 2 + 2) ≠ 0 := by positivity
  field_simp
  ring

theorem v3s_limit (K c k : ℝ) (h1 : K + 2 * k ^ 2 ≠ 0) (h2 : 2 * k ^ 2 - 3 * K * c ≠ 0) :
    -2 * k ^ 2 * (2 * K * c + 0 * k ^ 2) * (K + 2 * k ^ 2 - 2 * k ^ 2)
        / ((K + 2 * k ^ 2) * (3 * 0 + 4) * (-3 * K * c + 2 * k ^ 2))
      = -(K ^ 2 * c * k ^ 2) / ((K + 2 * k ^ 2) * (2 * k ^ 2 - 3 * K * c)) := by
  have h3 : -3 * K * c + 2 * k ^ 2 ≠ 0 := by intro h; apply h2; linarith
  field_simp
  ring
