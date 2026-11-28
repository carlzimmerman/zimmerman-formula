/-
CIA1_CO76_MUTATE: false variants of CIA1_CO76.lean. Every theorem here must FAIL to compile (a factor, a count, an
inequality or a sign changed). If any compiles, the certificate does not bite.
-/
import Mathlib

namespace CIA1CO76M

def confirmed (sn1 sn2 : ℝ) : Prop := 3 ≤ sn1 ∧ 3 ≤ sn2
def pglobal (k N : ℚ) : ℚ := (1 + k) / (1 + N)

theorem m_confirmed_low : confirmed 12.78 2.41 := by unfold confirmed; constructor <;> norm_num

theorem m_cell_above_thirteen : 13 * 0.0377 ≤ (0.4759 : ℝ) := by norm_num

theorem m_halves_above_eleven : 11 * 0.0238 ≤ (0.2077 : ℝ) := by norm_num

theorem m_p_co76 : pglobal 0 980 = 1 / 980 := by unfold pglobal; norm_num

theorem m_ratio_cell : 2.18 * 0.2186 ≤ (0.4759 : ℝ) := by norm_num

theorem m_cell_share : 0.47 * 0.47 ≤ (0.2186 : ℝ) := by norm_num

theorem m_pub_ci_above_three : 3 * 0.17 ≤ (0.47 : ℝ) := by norm_num

theorem m_sides_total : (7 + 5 = 11) := by norm_num

theorem m_overshoot (a0 gobs Vc2 Vb2 : ℝ) (h : a0 * Vb2 = gobs * (Vc2 - Vb2)) (ha : a0 < 0) (hg : 0 < gobs)
    (hv : 0 < Vb2) : Vb2 < Vc2 := by
  by_contra hc
  rw [not_lt] at hc
  have h1 : a0 * Vb2 < 0 := mul_neg_of_neg_of_pos ha hv
  have h2 : 0 ≤ gobs * (Vc2 - Vb2) := mul_nonneg hg.le (by linarith)
  linarith

end CIA1CO76M
