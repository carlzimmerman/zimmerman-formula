/-
CIA1_A4_MUTATE: false variants of CIA1_A4.lean. Every theorem here must FAIL to compile (a bound, a count, an
inequality or a sign changed). If any compiles, the certificate does not bite.
-/
import Mathlib

namespace CIA1A4M

theorem m_share_fdesi : (206 : ℝ) ^ 2 - 175.1 ^ 2 ≤ 0.27 * 206 ^ 2 := by norm_num

theorem m_share_fflat : 0.36 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 165.1 ^ 2 := by norm_num

theorem m_share_lfb : (206 : ℝ) ^ 2 - 133.5 ^ 2 ≤ 0.57 * 206 ^ 2 := by norm_num

theorem m_share_lref : (206 : ℝ) ^ 2 - 136.6 ^ 2 ≤ 0.55 * 206 ^ 2 := by norm_num

theorem m_shares_overlap : (206 : ℝ) ^ 2 - 136.6 ^ 2 < 206 ^ 2 - 165.1 ^ 2 := by norm_num

theorem m_measured_share : (0.56 : ℝ) < 0.39 := by norm_num

theorem m_count : (34 + 38 = 71) := by norm_num

theorem m_cell_outside_low : (0.359 : ℝ) < 0.2186 := by norm_num

theorem m_wide_cell_inside : (0.3604 : ℝ) ≤ 0.359 := by norm_num

theorem m_published_beyond_error : (0.17 : ℝ) < 0.47 - 0.359 := by norm_num

theorem m_cell_inside_high : (0.2186 : ℝ) ≤ 0.090 := by norm_num

theorem m_published_within_two_high : (0.47 : ℝ) - 0.090 ≤ 2 * 0.17 := by norm_num

theorem m_factor_range : (0.359 : ℝ) * 1.774 ≤ 0.567 := by norm_num

end CIA1A4M
