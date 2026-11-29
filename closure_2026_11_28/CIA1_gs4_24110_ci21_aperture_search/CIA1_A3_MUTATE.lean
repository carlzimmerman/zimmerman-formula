/-
CIA1_A3_MUTATE: false variants of CIA1_A3.lean. Every theorem here must FAIL to compile (a factor, a count, an
inequality or a sign changed). If any compiles, the certificate does not bite.
-/
import Mathlib

namespace CIA1A3M

def tense (D s : ℝ) : Prop := 2 * s < |D|
def floor (vreq vstar : ℝ) : Prop := vreq ≤ vstar

theorem m_not_tense : ¬ tense 0.45 0.1 := by unfold tense; norm_num

theorem m_rival_not_floor : ¬ floor 130.6 144.7 := by unfold floor; norm_num

theorem m_framework_floor : floor 175.1 168.0 := by unfold floor; norm_num

theorem m_lref_speed : (136.7 : ℝ) ^ 2 ≤ (1 - 0.56) * 206 ^ 2 := by norm_num

theorem m_lref_asks_more (Vc2 : ℝ) (hc : 0 < Vc2) : Vc2 < (1 - 0.56) * Vc2 := by nlinarith

theorem m_dark_pos_of_overshoot (Vb2 Vc2 : ℝ) (hc : 0 < Vc2) (h : Vc2 < Vb2) : 0 < 1 - Vb2 / Vc2 := by
  have h1 : 1 < Vb2 / Vc2 := (one_lt_div hc).mpr h
  linarith

theorem m_geometry_check : (206 : ℝ) ^ 2 - 144.7 ^ 2 ≤ 0.50 * 206 ^ 2 := by norm_num

theorem m_count_fdesi : (0 + 0 + 0 + 0 + 1 + 5 = 7) := by norm_num

theorem m_count_rh : (8 + 7 + 10 + 8 + 11 + 12 = 57) := by norm_num

theorem m_count_lfb : (7 + 6 + 9 + 8 + 11 + 12 = 54) := by norm_num

theorem m_count_lref : (6 + 2 + 8 + 4 + 10 + 12 = 43) := by norm_num

theorem m_nearest_registered : (66 + 6 = 71) := by norm_num

theorem m_nearest_all : (53 + 13 + 6 = 73) := by norm_num

theorem m_dark_left : (0.56 : ℝ) < 0.39 := by norm_num

theorem m_mstar_needed : (10.76 : ℝ) < 10.57 := by norm_num

end CIA1A3M
