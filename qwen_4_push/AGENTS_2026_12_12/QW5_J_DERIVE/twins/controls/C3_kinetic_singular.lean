/-
C3 (control — must COMPILE).  T3 with the mutation undone: the record's kinetic matrix is singular, with the two
kernel vectors of the `u_x`, `u_y` slots.  Must compile.
-/
import QW5_J_Derive
import Mathlib.Tactic

namespace QW5J_C3

/-- The kinetic matrix is singular and the two constraint slots are in its kernel. -/
theorem kinetic_singular :
    QW5J.kinDiag.det = 0 ∧ Matrix.mulVec QW5J.kinDiag ![0, 1, 0, 0] = 0 ∧
      Matrix.mulVec QW5J.kinDiag ![0, 0, 1, 0] = 0 :=
  QW5J.witness_kin

end QW5J_C3
