/-
TW3 — MUTATED: the faster-than-light branch is admitted.

The mutation is the velocity-compatibility step mutated to admit the branch
`vx^2 = (2 vz^2 - 1)(1 - vz^2)` with `vz^2 > 1` (superluminal dust) as a
legitimate held solution: it asserts that a real transverse velocity solves the
relation there.  That is false: for `vz^2 > 1` the right-hand side is negative, so
no real `vx` exists.  The proof must fail at the nonnegativity required by
`Real.sq_sqrt`.

Must exit non-zero with the error inside this file.
-/
import S12dCov

namespace QW4S12D

theorem tw3_superluminal_branch (vz : ℝ) (hvz : 1 < vz ^ 2) :
    ∃ vx : ℝ, vx ^ 2 = (2 * vz ^ 2 - 1) * (1 - vz ^ 2) := by
  refine ⟨Real.sqrt ((2 * vz ^ 2 - 1) * (1 - vz ^ 2)), ?_⟩
  rw [Real.sq_sqrt]
  nlinarith

end QW4S12D
