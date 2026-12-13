import QW4GL_Lattice

/-!
# CONTROL for twin GL-M1 (must COMPILE): the mutation undone - the Dirichlet node is pinned again

With node N carrying value 0 (`step` is defined against the extension `W`, whose value at N is 0), the
Poincare inequality of `QW4.GL.discrete_poincare` holds and this file compiles by an appeal to it.
-/

open Set Filter Topology
open scoped BigOperators

namespace QW4.GL.CTM1

open DRV1.LAT

/-- CONTROL: the record's theorem, restated and proved by `discrete_poincare`. Must compile. -/
theorem poincare_with_dirichlet {N : ℕ} (h L : ℝ) (hh : 0 < h) (hL : (N : ℝ) * h = L)
    (u : Fin N → ℝ) :
    ∑ j : Fin N, h * (u j) ^ 2 ≤ L ^ 2 * ∑ j : Fin N, h * (step u j / h) ^ 2 :=
  discrete_poincare h L hh hL u

end QW4.GL.CTM1

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
