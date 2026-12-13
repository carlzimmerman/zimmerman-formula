/-
T2 (twin — must FAIL on content).  The planted claim of criteria family F3 read backwards: that a matching matrix
with two identical rows is non-singular, i.e. that a dependent matching-condition set still forces J.  It is false
(Lean `QW5J.dup_rows_singular`).  This file must not compile.
-/
import QW5_J_Derive
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

open Matrix

namespace QW5J_T2

/-- PLANTED (false): two equal rows give a non-zero determinant. -/
theorem planted_dup_det_ne_zero : (!![(1 : ℚ), 2; 1, 2] : Matrix (Fin 2) (Fin 2) ℚ).det ≠ 0 := by
  rw [Matrix.det_fin_two]
  simp
  norm_num

end QW5J_T2
