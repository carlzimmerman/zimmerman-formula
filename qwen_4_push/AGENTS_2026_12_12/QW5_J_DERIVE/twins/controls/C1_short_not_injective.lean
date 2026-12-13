/-
C1 (control — must COMPILE).  T1 with the mutation undone: the short map is NOT injective; an under-determined
homogeneous system has a non-trivial kernel.  This is the true statement, and it must compile.
-/
import QW5_J_Derive
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

open Matrix

namespace QW5J_C1

/-- The short map is not injective: two distinct vectors have the same image. -/
theorem short_not_injective : ¬ Function.Injective (0 : (Fin 4 → ℚ) →ₗ[ℚ] (Fin 2 → ℚ)) := by
  intro h
  have h1 : (![1, 0, 0, 0] : Fin 4 → ℚ) = ![0, 0, 0, 0] := h rfl
  have h2 := congrFun h1 0
  norm_num at h2

end QW5J_C1
