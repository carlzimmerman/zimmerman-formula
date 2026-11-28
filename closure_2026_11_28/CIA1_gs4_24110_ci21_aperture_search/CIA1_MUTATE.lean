/-
CIA1_MUTATE: false variants of CIA1.lean. Every theorem here must FAIL to compile (a sign, a factor, a count or an
inequality changed). If any compiles, the certificate does not bite.
-/
import Mathlib

namespace CIA1M

def ul (S sig : ℝ) : ℝ := max S 0 + 3 * sig
def pglobal (k N : ℚ) : ℚ := (1 + k) / (1 + N)
def candidate (p : ℚ) : Prop := p ≤ 1 / 100
def strong (p : ℚ) (T : ℚ) : Prop := p ≤ 1 / 100 ∧ 5 ≤ T

theorem m_ul_primary : ul 0.2846 0.1183 = 0.3549 := by
  unfold ul; rw [max_eq_left (by norm_num)]; norm_num

theorem m_p_run2 : pglobal 0 196 = 1 / 196 := by unfold pglobal; norm_num

theorem m_run1_candidate : candidate (pglobal 16 196) := by unfold candidate pglobal; norm_num

theorem m_primary_strong : strong (pglobal 0 196) 2.41 := by unfold strong pglobal; constructor <;> norm_num

theorem m_primary_above_five : 5 * 0.1183 ≤ (0.2846 : ℝ) := by norm_num

theorem m_gbar_invariant (M R lam g : ℝ) (h : g * R ^ 2 = M) : g * (lam * R) ^ 2 = lam * M := by
  rw [← h]; ring

theorem m_gobs_scales (V R lam g g' : ℝ) (h : g * R = V ^ 2) (h2 : g' * lam = g) : g' * R = V ^ 2 := by
  rw [← h, ← h2]; ring

theorem m_implied_a0 (g gN a0 : ℝ) (h : gN * (g + a0) = g ^ 2) : a0 * gN = g * (g + gN) := by
  linear_combination h

end CIA1M
