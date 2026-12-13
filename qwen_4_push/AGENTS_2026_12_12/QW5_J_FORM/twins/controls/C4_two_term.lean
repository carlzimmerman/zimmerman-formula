/- C4 (control, must COMPILE): T4 with the mutation undone -- the two-term collapse condition at the record numbers. -/
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic
open Matrix
namespace QW5JFC4
theorem two_term :
    (5 / 4 : ℚ) * (!![1, 2, 3; 0, 1, 0; 0, 0, 1] : Matrix (Fin 3) (Fin 3) ℚ).det
      = (!![5 / 4, 4, 5; 0, 1, 0; 0, 0, 1] : Matrix (Fin 3) (Fin 3) ℚ).det := by
  simp [Matrix.det_fin_three]
end QW5JFC4
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
