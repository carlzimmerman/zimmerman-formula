/-
T1 (twin, must FAIL on content): the false claim that the record's kinetic symbol is INVERTIBLE.
The true statement is `QW5JF.kinG_det`: its determinant is 0 (the two constraint slots carry no time kinetic term).
Information only; adopts nothing; changes no gate word.
-/
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

open Matrix

namespace QW5JFT1

theorem kinG_invertible :
    (Matrix.diagonal ![-4, 0, 0, -(1 / 8)] : Matrix (Fin 4) (Fin 4) ℚ).det ≠ 0 := by
  rw [Matrix.det_diagonal, Fin.prod_univ_four]
  norm_num

end QW5JFT1

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
