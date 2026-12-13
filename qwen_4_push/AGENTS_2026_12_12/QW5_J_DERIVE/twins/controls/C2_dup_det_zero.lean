/-
C2 (control — must COMPILE).  T2 with the mutation undone: two equal rows give determinant zero.  Must compile.
-/
import QW5_J_Derive
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

open Matrix

namespace QW5J_C2

/-- Two equal rows give a singular matrix. -/
theorem dup_det_zero : (!![(1 : ℚ), 2; 1, 2] : Matrix (Fin 2) (Fin 2) ℚ).det = 0 :=
  QW5J.dup_rows_singular 1 2

end QW5J_C2
