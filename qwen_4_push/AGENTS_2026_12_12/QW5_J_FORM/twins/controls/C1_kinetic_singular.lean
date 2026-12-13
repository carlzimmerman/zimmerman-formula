/- C1 (control, must COMPILE): T1 with the mutation undone -- the kinetic symbol is singular. -/
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic
open Matrix
namespace QW5JFC1
theorem kinG_singular :
    (Matrix.diagonal ![-4, 0, 0, -(1 / 8)] : Matrix (Fin 4) (Fin 4) ℚ).det = 0 := by
  rw [Matrix.det_diagonal, Fin.prod_univ_four]
  norm_num
end QW5JFC1
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
