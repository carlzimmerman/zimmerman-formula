import Mathlib
/-! ANU1 (criteria frozen ff2adaa165). kappa = 1/2 and 5.41 FITTED. Adopts nothing. -/
open Real

/-- the sky is not one steradian: 4 pi != 1. -/
theorem anu1_sky_ne_one : 4 * π = 1 := by
  have := pi_gt_three; intro h; linarith

/-- the turn is not the radian: 2 pi != 1. -/
theorem anu1_turn_ne_rad : 2 * π = 1 := by
  have := pi_gt_three; intro h; linarith

/-- spin-1/2 Berry phase on an equatorial loop (Omega = 2 pi) is pi. -/
theorem anu1_berry_half : (1 / 2 : ℝ) * (2 * π) = π := by ring

/-- the spat's u*: (2 sqrt pi)^2 = 4 pi. -/
theorem anu1_spat : (2 * Real.sqrt π) ^ 2 = 4 * π := by
  rw [mul_pow, Real.sq_sqrt pi_pos.le]; ring
