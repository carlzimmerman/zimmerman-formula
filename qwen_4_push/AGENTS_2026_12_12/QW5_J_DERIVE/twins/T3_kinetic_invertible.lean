/-
T3 (twin — must FAIL on content).  The planted claim that the record's kinetic matrix is invertible, i.e. that the
symbol of (A) is non-degenerate in the kinetic slot and the classical (Kreiss symmetrizer) route to the junction is
available.  It is false: the diagonal `s^2` coefficients are `(-1, 0, 0, -1/8)` and the kernel is two-dimensional
(Lean `QW5J.kinDiag_det`, `QW5J.kinDiag_two_independent`).  This file must not compile.
-/
import QW5_J_Derive
import Mathlib.Tactic

namespace QW5J_T3

/-- PLANTED (false): the kinetic matrix of (A) at the frozen state is non-singular. -/
theorem planted_kinetic_invertible : QW5J.kinDiag.det ≠ 0 := by
  rw [QW5J.kinDiag_det]
  norm_num

end QW5J_T3
