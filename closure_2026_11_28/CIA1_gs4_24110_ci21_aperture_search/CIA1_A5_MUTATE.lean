/-
CIA1_A5_MUTATE: false variants of CIA1_A5.lean. Every theorem here must FAIL to compile (a bound, a count, an
inequality or a sign changed). If any compiles, the certificate does not bite.
-/
import Mathlib

namespace CIA1A5M

theorem m_stars_below : (214.0 : ℝ) < 206 := by norm_num

theorem m_share_positive : (0 : ℝ) ≤ 206 ^ 2 - 214.0 ^ 2 := by norm_num

theorem m_framework_not_floor : (214.0 : ℝ) < 175.1 := by norm_num

theorem m_count_branches : (6 * 3 * 2 = 35) := by norm_num

theorem m_zeta_a_formula (g x : ℝ) (hg : g ≠ 0) (hx : 1 + x ≠ 0) : (g - g * (x / (1 + x))) / g = x / (1 + x) := by
  field_simp <;> ring

theorem m_x_this_disc : (1.861 : ℝ) ≤ 1.55 * 1.2 := by norm_num

theorem m_milgrom_a_this_disc : (0.40 : ℝ) * (1 + 1.55) ≤ 1 := by norm_num

theorem m_milgrom_a_table : (0.27 : ℝ) * (1 + 2.8) ≤ 1 := by norm_num

theorem m_log_gas_sed : (10 : ℝ) ^ 51 ≤ 3.2 ^ 100 := by norm_num

theorem m_log_gas_rj : (10 : ℝ) ^ 69 ≤ 4.8 ^ 100 := by norm_num

theorem m_outside_low_range : (10.69 : ℝ) < 10.68 := by norm_num

theorem m_inside_high_range : (10.50 : ℝ) ≤ 10.09 := by norm_num

theorem m_scaling_mass : (10 : ℝ) ^ 84 ≤ 6.9 ^ 100 := by norm_num

end CIA1A5M
