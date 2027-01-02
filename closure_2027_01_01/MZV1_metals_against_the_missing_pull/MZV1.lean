/- MZV1: the effective yield of a closed box gives its yield back (check K2), and the words' sides.
   Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
import Mathlib

/-- a closed box: Z = y ln(1/f); its effective yield Z / ln(1/f) is y, for any gas share 0 < f < 1 -/
theorem closed_box_yield (y f : ℝ) (hf0 : 0 < f) (hf1 : f < 1) :
    (y * Real.log (1 / f)) / Real.log (1 / f) = y := by
  have h : 0 < Real.log (1 / f) := by
    apply Real.log_pos; rw [lt_div_iff₀ hf0]; linarith
  field_simp

/-- a lower effective yield at the same gas share means less oxygen -/
theorem lower_yield_less_oxygen (y1 y2 f : ℝ) (hf0 : 0 < f) (hf1 : f < 1) (h : y1 < y2) :
    y1 * Real.log (1 / f) < y2 * Real.log (1 / f) := by
  have hl : 0 < Real.log (1 / f) := by
    apply Real.log_pos; rw [lt_div_iff₀ hf0]; linarith
  exact mul_lt_mul_of_pos_right h hl
