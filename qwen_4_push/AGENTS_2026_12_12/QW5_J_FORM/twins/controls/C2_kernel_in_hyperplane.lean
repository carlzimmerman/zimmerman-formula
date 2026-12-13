/- C2 (control, must COMPILE): T2 with the mutation undone -- a nonzero kernel vector lies in every hyperplane. -/
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic
open Matrix
namespace QW5JFC2
theorem kernel_vector_exists (phi : (Fin 4 → ℚ) →ₗ[ℚ] ℚ) :
    ∃ v : Fin 4 → ℚ, v ≠ 0 ∧ (Matrix.diagonal ![-4, 0, 0, -(1 / 8)] : Matrix (Fin 4) (Fin 4) ℚ).mulVec v = 0 :=
  ⟨![0, 1, 0, 0], by intro h; have := congrFun h 1; simp at this, by
    funext i
    fin_cases i <;> simp [Matrix.mulVec, dotProduct, Matrix.diagonal]⟩
end QW5JFC2
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
