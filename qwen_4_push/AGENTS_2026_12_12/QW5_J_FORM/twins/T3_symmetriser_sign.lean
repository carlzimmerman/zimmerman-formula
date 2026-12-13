/-
T3 (twin, must FAIL on content): the false claim that the reduced symmetrizer gives `H_red G_red = +1` (the sign
mutation).  The true statement is `QW5JF.Hred_mul_Gred`: the product is `-1`, the definite boundary form is `-|v|^2`.
Information only; adopts nothing; changes no gate word.
-/
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

open Matrix

namespace QW5JFT3

theorem Hred_mul_Gred_pos :
    (Matrix.diagonal ![(1 / 4 : ℚ), 8] : Matrix (Fin 2) (Fin 2) ℚ) * Matrix.diagonal ![-4, -(1 / 8)] = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Matrix.diagonal, Fin.sum_univ_two, Matrix.one_apply, Matrix.neg_apply] <;>
    norm_num

end QW5JFT3

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
