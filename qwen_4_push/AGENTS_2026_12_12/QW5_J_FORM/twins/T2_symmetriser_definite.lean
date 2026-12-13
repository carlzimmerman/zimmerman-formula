/-
T2 (twin, must FAIL on content): the false claim that every kernel vector of the kinetic symbol inside a hyperplane
must vanish -- i.e. that some symmetrizer makes the kinetic form definite on the decaying subspace.  The true
statement is `QW5JF.no_definite_symmetriser_functional`: a nonzero kernel vector always lies in every hyperplane.
Information only; adopts nothing; changes no gate word.
-/
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

open Matrix

namespace QW5JFT2

theorem kernel_vector_vanishes (phi : (Fin 4 → ℚ) →ₗ[ℚ] ℚ) (v : Fin 4 → ℚ)
    (hv : phi v = 0)
    (hG : (Matrix.diagonal ![-4, 0, 0, -(1 / 8)] : Matrix (Fin 4) (Fin 4) ℚ).mulVec v = 0) :
    v = 0 := by
  have h1 := congrFun hG 1
  simp [Matrix.mulVec, dotProduct, Matrix.diagonal, Fin.sum_univ_four] at h1
  funext i
  fin_cases i <;> simp [h1]

end QW5JFT2

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
