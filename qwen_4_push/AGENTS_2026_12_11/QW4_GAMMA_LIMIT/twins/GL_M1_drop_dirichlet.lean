import QW4GL_Lattice

/-!
# TWIN GL-M1 (must FAIL to compile): the mesh-uniform Poincare inequality with the Dirichlet node dropped

The frozen statement `QW4.GL.discrete_poincare` bounds `sum_j h u_j^2` by `L^2 sum_j h (D_h u j / h)^2`, where
node N carries the Dirichlet value 0. This twin claims the same inequality for an unconstrained vector of
N+1 nodes. The claim is FALSE: the constant vector u = 1 has left side `sum_{j<N} h = L - h` and right side 0.
The file therefore cannot compile: the record's telescoping argument needs the right end value to vanish, and
what is missing is exactly `u_N^2 <= 0`, which is false for a free node.
-/

open Set Filter Topology
open scoped BigOperators

namespace QW4.GL.TWM1

open DRV1.LAT

/-- TWIN: Poincare without the Dirichlet node. Must NOT compile. -/
theorem poincare_no_dirichlet {N : ℕ} (h L : ℝ) (hh : 0 < h) (hL : (N : ℝ) * h = L)
    (u : Fin (N + 1) → ℝ) :
    ∑ j : Fin N, h * (u ⟨(j : ℕ), by omega⟩) ^ 2
      ≤ L ^ 2 * ∑ j : Fin N, h * ((u ⟨(j : ℕ) + 1, by omega⟩ - u ⟨(j : ℕ), by omega⟩) / h) ^ 2 := by
  -- the record's proof telescopes the differences against the value at the right end; with the Dirichlet
  -- node dropped that value is free, so the proof is missing exactly this bound (false for u = 1):
  have hneed : (u ⟨N, Nat.lt_succ_self N⟩) ^ 2 ≤ 0 := by
    nlinarith [sq_nonneg (u ⟨N, Nat.lt_succ_self N⟩)]
  nlinarith [hneed]

end QW4.GL.TWM1

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
