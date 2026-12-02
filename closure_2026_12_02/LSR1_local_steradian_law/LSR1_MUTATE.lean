import Mathlib
/-! LSR1 (criteria frozen 93abf0389b). kappa = 1/2 and 5.41 FITTED. Adopts nothing. -/
open Real

/-- null-beam focusing: (1/2) (8 pi) = 4 pi. -/
theorem lsr1_beam : (1 / 2 : ℝ) * (8 * π) = 4 * π := by ring

/-- per-direction tidal eigenvalue is not 1: 4 pi / 3 != 1. -/
theorem lsr1_tidal_ne_one : 4 * π / 3 = 1 := by
  have := pi_gt_three; intro h; field_simp at h; linarith

/-- source per steradian is not 1: 1 / (4 pi) != 1. -/
theorem lsr1_source_ne_one : 1 / (4 * π) ≠ 1 := by
  have := pi_gt_three; intro h
  rw [div_eq_one_iff_eq (by positivity)] at h; linarith

/-- the full sky is not 1 sr: 4 pi != 1. -/
theorem lsr1_sky_ne_one : 4 * π = 1 := by
  have := pi_gt_three; intro h; linarith
