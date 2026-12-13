/-
T4 (twin, must FAIL on content): the false claim that the interface determinant reduces to the ONE-term expression
`det B = -d0` (the interior column's second minor dropped, its Laplace sign kept).  The true statements are
`QW5JF.collapse_condition_sample` (`k * d1 = d0` with `k = 5/4`, `d1 = 1`) and `QW5JF.collapse_witness_sample` (the
four-row sample is singular): the second term cannot be dropped.
Information only; adopts nothing; changes no gate word.
-/
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

open Matrix

namespace QW5JFT4

theorem one_term_reduction :
    -((5 / 4 : ℚ) * (!![1, 2, 3; 0, 1, 0; 0, 0, 1] : Matrix (Fin 3) (Fin 3) ℚ).det)
      = (!![5 / 4, 4, 5; 0, 1, 0; 0, 0, 1] : Matrix (Fin 3) (Fin 3) ℚ).det := by
  simp [Matrix.det_fin_three]

end QW5JFT4

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
