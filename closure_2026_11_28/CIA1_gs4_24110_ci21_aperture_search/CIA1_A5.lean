/-
CIA1_A5: Lean statements for the arithmetic of amendment A5 (80708c006a): the third published stellar mass, and the
arithmetic done on earlier published results. They certify arithmetic, not the physics, not the data, not the look-ups,
and no label's meaning.

  stars_exceed            : at the third stellar mass the stars alone give 214.0 km/s, 8.0 above the measured 206.
  share_negative          : the share of V_c^2 they leave is between -0.09 and -0.07.
  every_row_floor         : every row asks for at most 206 km/s, so each is exceeded by 214.0.
  count_branches          : 6 readings x 3 gas shapes x 2 footings = 36; the counts printed are within 36.
  zeta_a_formula          : with g_N = g x / (1 + x) the fraction (g - g_N) / g is 1 / (1 + x).
  x_this_disc             : 1.861 / 1.2 lies between 1.55 and 1.56.
  milgrom_a_this_disc     : 1 / (1 + 1.55) lies between 0.39 and 0.40.
  milgrom_a_table         : 1 / (1 + 2.8) rounds to 0.26 and 1 / (1 + 10.8) to 0.08, his two extreme values of function a.
  log_gas_sed, log_gas_rj : 3.2e10 and 4.8e10 have logarithms in [10.50, 10.51] and [10.68, 10.69] (as 100th powers).
  inside_low_range        : both lie inside 10.24 to 10.69, and above 10.09, the top of the higher-mass range.
  scaling_mass            : 109 x 0.63 and 109 x 0.83 Gyr give 6.9e10 and 9.0e10 to rounding, with logarithms
                            in [10.83, 10.84] and [10.95, 10.96].

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace CIA1A5

theorem stars_exceed : (206 : ℝ) < 214.0 ∧ (214.0 : ℝ) - 206 = 8.0 := by constructor <;> norm_num

theorem share_negative : -0.09 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 214.0 ^ 2 ∧ (206 : ℝ) ^ 2 - 214.0 ^ 2 ≤ -0.07 * 206 ^ 2 := by
  constructor <;> norm_num

theorem every_row_floor : (175.1 : ℝ) ≤ 214.0 ∧ (171.1 : ℝ) ≤ 214.0 ∧ (130.6 : ℝ) ≤ 214.0 ∧ (133.5 : ℝ) ≤ 214.0
    ∧ (136.6 : ℝ) ≤ 214.0 ∧ (206.0 : ℝ) ≤ 214.0 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> norm_num

theorem count_branches : (6 * 3 * 2 = 36) ∧ (17 ≤ 36) ∧ (21 ≤ 36) ∧ (2 ≤ 36) := by norm_num

theorem zeta_a_formula (g x : ℝ) (hg : g ≠ 0) (hx : 1 + x ≠ 0) : (g - g * (x / (1 + x))) / g = 1 / (1 + x) := by
  field_simp
  ring

theorem x_this_disc : 1.55 * (1.2 : ℝ) ≤ 1.861 ∧ (1.861 : ℝ) ≤ 1.56 * 1.2 := by constructor <;> norm_num

theorem milgrom_a_this_disc : (0.39 : ℝ) * (1 + 1.55) ≤ 1 ∧ (1 : ℝ) ≤ 0.40 * (1 + 1.55) := by constructor <;> norm_num

theorem milgrom_a_table : (0.26 : ℝ) * (1 + 2.8) ≤ 1 ∧ (1 : ℝ) ≤ 0.27 * (1 + 2.8)
    ∧ (0.08 : ℝ) * (1 + 10.8) ≤ 1 ∧ (1 : ℝ) ≤ 0.09 * (1 + 10.8) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

theorem log_gas_sed : (10 : ℝ) ^ 50 ≤ 3.2 ^ 100 ∧ (3.2 : ℝ) ^ 100 ≤ 10 ^ 51 := by constructor <;> norm_num

theorem log_gas_rj : (10 : ℝ) ^ 68 ≤ 4.8 ^ 100 ∧ (4.8 : ℝ) ^ 100 ≤ 10 ^ 69 := by constructor <;> norm_num

theorem inside_low_range : (10.24 : ℝ) ≤ 10.50 ∧ (10.51 : ℝ) ≤ 10.69 ∧ (10.24 : ℝ) ≤ 10.68 ∧ (10.69 : ℝ) ≤ 10.69
    ∧ (10.09 : ℝ) < 10.50 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> norm_num

theorem scaling_mass : (109 : ℝ) * 0.63 ≤ 69 ∧ (69 : ℝ) ≤ 109 * 0.64 ∧ (109 : ℝ) * 0.82 ≤ 90 ∧ (90 : ℝ) ≤ 109 * 0.83
    ∧ (10 : ℝ) ^ 83 ≤ 6.9 ^ 100 ∧ (6.9 : ℝ) ^ 100 ≤ 10 ^ 84 ∧ (10 : ℝ) ^ 95 ≤ 9.0 ^ 100 ∧ (9.0 : ℝ) ^ 100 ≤ 10 ^ 96 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> norm_num

end CIA1A5
