/-
T1 (twin — must FAIL on content).  The planted claim of criteria family F1 read backwards: that a short matching map
(2 rows, 4 decaying modes) is injective.  It is false: an under-determined homogeneous system has a non-trivial
kernel (Lean `QW5J.kernel_of_short`).  This file must not compile.
-/
import QW5_J_Derive
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

open Matrix

namespace QW5J_T1

/-- PLANTED (false): the short map is injective, i.e. fewer matching rows than decaying modes still forces J. -/
theorem planted_short_injective : Function.Injective (0 : (Fin 4 → ℚ) →ₗ[ℚ] (Fin 2 → ℚ)) := by
  intro x y hxy
  funext i
  simpa using congrFun hxy i

end QW5J_T1
