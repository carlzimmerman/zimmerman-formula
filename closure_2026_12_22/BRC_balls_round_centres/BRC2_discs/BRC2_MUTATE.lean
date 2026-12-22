import Mathlib
/-! BRC2, altered statements. Every theorem here must fail to compile. 1: the sign of the (1 - f) part turned (as in quick_look/var2.py). 2: the push only has to be weaker. 3: outside the smallest ball. -/
namespace BRC2M

theorem centre_factor_rises {x a : ℝ} (hx : 0 < x) (ha : 0 < a) :
    0 < -((3/2 : ℝ) * (1 - x / (x + a)) / x) := by
  have hs : 0 < x + a := by linarith
  have : x / (x + a) < 1 := (div_lt_one hs).2 (by linarith)
  have h : 0 < (3/2 : ℝ) * (1 - x / (x + a)) / x := div_pos (mul_pos (by norm_num) (by linarith)) hx
  linarith

theorem push_left_over {K p target : ℝ} (hK : 0 ≤ K) (h : p < target) : K + p ≠ target := by
  intro e; linarith

noncomputable def extra (direct push : ℝ → ℝ) (L d : ℝ) : ℝ := (if L < d then direct d else 0) + push d

theorem cut_leaves_push (direct push : ℝ → ℝ) {L d : ℝ} (h : L < d) : extra direct push L d = push d := by
  simp [extra, h]

end BRC2M
