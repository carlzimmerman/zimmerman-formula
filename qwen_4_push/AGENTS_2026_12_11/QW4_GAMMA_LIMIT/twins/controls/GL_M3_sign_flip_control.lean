import QW4GL_Lattice

/-!
# CONTROL for twin GL-M3 (must COMPILE): the mutation undone - the sign of f is the record's

With the record's sign (`fB`, whose derivative is the AQUAL flux mu = x/(1+x)) the lower bound is valid and the
gradient estimate is `QW4.GL.grad_bound_uniform`; this file compiles by an appeal to it.
-/

open Set Filter Topology
open scoped BigOperators

namespace QW4.GL.CTM3

open DRV1.LAT

/-- CONTROL: the record's theorem, restated with the record's f. Must compile. -/
theorem grad_bound_record_sign {N : ℕ} (h cd a0 L : ℝ) (hh : 0 < h) (hcd : 0 < cd) (ha0 : 0 < a0)
    (hL : (N : ℝ) * h = L) (hLpos : 0 < L) (g rho : Fin N → ℝ) (u : Fin N → ℝ)
    (hu : latE1 h cd a0 g rho u ≤ latE1 h cd a0 g rho 0) :
    ∑ j : Fin N, h * (step u j / h) ^ 2
      ≤ R2 L cd a0 (∑ j : Fin N, h * (g j) ^ 2) (∑ j : Fin N, h * (rho j) ^ 2) :=
  grad_bound_uniform hh hcd ha0 L hL hLpos hu

end QW4.GL.CTM3

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
