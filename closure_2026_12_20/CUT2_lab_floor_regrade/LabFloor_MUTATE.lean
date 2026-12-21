/-
CUT2 false twin: four false statements; this file must FAIL to build.
(a) wrong sign of the response; (b) the denominator of the flipped lapse sign (it has a real zero at t = 1);
(c) wrong sign beyond t = 1/3; (d) the window closed upward.
-/
import Mathlib

theorem static_block_mut (k t n ζ ρ : ℝ)
    (h1 : k ^ 2 / 4 * (2 * t * n + 4 * ζ) = ρ) (h2 : 4 * n + 2 * (2 - 6 * t) * ζ = 0) :
    k ^ 2 * (1 - t / 2 + 3 * t ^ 2 / 2) * n = ρ * (1 - 3 * t) := by
  linear_combination (-(1 - 3 * t)) * h1 + (k ^ 2 / 4) * h2

theorem denominator_ge_mut (t : ℝ) : 23 / 24 ≤ 1 + t / 2 - 3 * t ^ 2 / 2 := by
  nlinarith [sq_nonneg (t - 1 / 6)]

theorem response_negative_mut (t : ℝ) (ht : 1 / 3 < t) : 0 < (1 - 3 * t) / (1 - t / 2 + 3 * t ^ 2 / 2) := by
  have hD : 0 < 1 - t / 2 + 3 * t ^ 2 / 2 := by nlinarith [sq_nonneg (t - 1 / 6)]
  exact div_pos (by linarith) hD

theorem window_closed_upward_mut (c L Λ1 Λ2 : ℝ) (hc : 0 < c) (h1 : 0 < Λ1) (h12 : Λ1 ≤ Λ2)
    (h : L < c / Λ1 ^ 2) : L < c / Λ2 ^ 2 := by
  have hsq : Λ1 ^ 2 ≤ Λ2 ^ 2 := by nlinarith
  have hle : c / Λ2 ^ 2 ≤ c / Λ1 ^ 2 := div_le_div_of_nonneg_left hc.le (by positivity) hsq
  linarith
