/-
RGE2_MUTATE: the same statements on the wrong twin's printed numbers (old column restored: max move 0.20841 / 0.18404, flips 1,264 / 1,132); MUST FAIL (exit 1). RGE2: Lean certificate for lane RGE2_g7_bound_on_the_band (closure_2026_12_07; rge2_run.py, FROZEN_CRITERIA.md).
It checks the printed numbers of rge2_run.out against the frozen lines, as scaled integers, and one piece of algebra.
It certifies the arithmetic of the words, not the physics. Units: 1e-5 for moves and fractions, rounded AWAY from
the line (moves rounded up, dfrac hi rounded up). Footings never pooled. Adopts nothing.

  g7_line_canonical / g7_line_alt : max |move| (canonical 0.0028030 -> 281, alt 0.0019509 -> 196) <= 0.02 (2000).
  g7_flip_bound_*                 : independent bound: with fast flags kept, |move| <= flips / N_slow; the largest flips
                                    (17 of 6065; 12 of 6151) give <= 0.02 on their own.
  move_le_flips                   : the algebra: |(k_up - k_down) / n| <= (k_up + k_down) / n for n > 0, k >= 0.
  g7b_hi_*                        : LNJ1's NO SWITCH line dfrac_at1 hi < 0.10 at adopted / Mm / Mp
                                    (canonical 0.03252, 0.03184, 0.03334; alt -0.04470, -0.04519, -0.04422).
  g7b_counts                      : N(s >= 1) and N(s < 1) >= 20 (108 / 6065 canonical; 22 / 6151 alt).
kappa = 1/2 and 5.41 FITTED; not theory closed.
-/
import Mathlib

namespace RGE2_MUTATE

theorem g7_line_canonical : (20841 : ℕ) ≤ 2000 := by decide
theorem g7_line_alt : (18404 : ℕ) ≤ 2000 := by decide

theorem g7_flip_bound_canonical : (1264 : ℚ) / 6065 ≤ 1 / 50 := by norm_num
theorem g7_flip_bound_alt : (1132 : ℚ) / 6151 ≤ 1 / 50 := by norm_num

theorem move_le_flips (ku kd n : ℝ) (hu : 0 ≤ ku) (hd : 0 ≤ kd) (hn : 0 < n) :
    |(ku - kd) / n| ≤ (ku + kd) / n := by
  rw [abs_div, abs_of_pos hn]
  apply div_le_div_of_nonneg_right _ hn.le
  rw [abs_le]; constructor <;> linarith

theorem g7b_hi_canonical : (3252 : ℤ) < 10000 ∧ (3184 : ℤ) < 10000 ∧ (3334 : ℤ) < 10000 := by decide
theorem g7b_hi_alt : (-4470 : ℤ) < 10000 ∧ (-4519 : ℤ) < 10000 ∧ (-4422 : ℤ) < 10000 := by decide

theorem g7b_counts : (20 : ℕ) ≤ 108 ∧ 20 ≤ 6065 ∧ 20 ≤ 22 ∧ 20 ≤ 6151 := by decide

end RGE2_MUTATE
