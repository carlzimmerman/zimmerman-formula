import Mathlib
/-! CUB1 (criteria frozen 519ec188b3). kappa = 1/2 and 5.41 FITTED. Adopts nothing. -/

/-- the cube's dihedral angle divides 360 degrees: 360 / 90 = 4. -/
theorem cub1_cube_tiles : (360 : ℚ) / 90 = 4 := by norm_num

/-- B6 with alpha = 1: kappa^2 = alpha^3 / 2 = 1/2, not 1/4. -/
theorem cub1_b6_alpha1 : ((1 : ℚ) ^ 3) / 2 = 1 / 2 := by norm_num
theorem cub1_b6_not_half : ((1 : ℚ) ^ 3) / 2 ≠ 1 / 4 := by norm_num

/-- P4: Weaire-Phelan 5.288 < Kelvin 5.315 < cube 6 (unit-volume wall areas, three decimals). -/
theorem cub1_kelvin_beats_cube : (5288 : ℚ) / 1000 < 5315 / 1000 ∧ (5315 : ℚ) / 1000 < 6 := by norm_num

/-- P5: R_i / chi_rec = (3.4971 / 2) / 3.1172 < 0.92. -/
theorem cub1_torus_excluded : ((34971 : ℚ) / 10000 / 2) / (31172 / 10000) < 92 / 100 := by norm_num
