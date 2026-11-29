/-
NEON02 wrong twin: each theorem drops the premise it needs, so each must fail to compile.
  quad_upper_bad  without k > 0;  order_rev_bad  with the ordering reversed (g <= f);  zp_upper_bad  with N < 0 allowed.
-/
import Mathlib

theorem quad_upper_bad (k N h K : ℝ) (hK : k * h ^ 2 / 2 ≤ K) :
    N * h - K ≤ N ^ 2 / (2 * k) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (N - k * h)]

theorem order_rev_bad (f g : ℝ → ℝ) (N : ℝ) (hgf : ∀ h, g h ≤ f h)
    (hb : BddAbove (Set.range fun h => N * h - f h)) :
    (⨆ h, (N * h - g h)) ≤ ⨆ h, (N * h - f h) :=
  ciSup_le fun h => le_trans (by linarith [hgf h]) (le_ciSup hb h)

theorem zp_upper_bad (m N hs h : ℝ) (hm : 0 < m) :
    N * h - (if hs ≤ h then m * (h - hs) ^ 2 / 2 else 0) ≤ N * hs + N ^ 2 / (2 * m) := by
  have hq : 0 ≤ N ^ 2 / (2 * m) := by positivity
  split_ifs with hh
  · rw [← sub_nonneg]
    have : N * hs + N ^ 2 / (2 * m) - (N * h - m * (h - hs) ^ 2 / 2) = (N - m * (h - hs)) ^ 2 / (2 * m) := by
      field_simp; ring
    rw [this]; positivity
  · rw [not_le] at hh
    nlinarith [hh]
