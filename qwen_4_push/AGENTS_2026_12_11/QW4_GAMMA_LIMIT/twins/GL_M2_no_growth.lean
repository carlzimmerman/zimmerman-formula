import QW4GL_Lattice

/-!
# TWIN GL-M2 (must FAIL to compile): the h-uniform gradient bound with the growth of f deleted

`QW4.GL.grad_bound_uniform` derives `sum_j h (D_h u / h)^2 <= R2` from `E_h(u) <= E_h(0)` using only the
quadratic lower bound `f(t) >= t^2/2 - 2` (`fB_ge_sq_half`). This twin replaces f by the bounded profile 0:
then `E(u) = sum_j h rho_j u_j`, and with rho = 0 every u has `E(u) = E(0)`, so no finite bound on the gradient
follows - the claim is FALSE. The proof fails at exactly the deleted growth bound.
-/

open Set Filter Topology
open scoped BigOperators

namespace QW4.GL.TWM2

open DRV1.LAT

/-- the energy with the profile replaced by the bounded profile 0 -/
noncomputable def latE0 {N : ℕ} (h cd a0 : ℝ) (g rho : Fin N → ℝ) (u : Fin N → ℝ) : ℝ :=
  ∑ j : Fin N, (h * cd) * (0 : ℝ) + ∑ j : Fin N, (h * rho j) * u j

/-- TWIN: T3 with the growth hypothesis deleted. Must NOT compile. -/
theorem grad_bound_no_growth {N : ℕ} (h cd a0 L : ℝ) (hh : 0 < h) (hcd : 0 < cd) (ha0 : 0 < a0)
    (hL : (N : ℝ) * h = L) (hLpos : 0 < L) (g rho : Fin N → ℝ) (u : Fin N → ℝ)
    (hu : latE0 h cd a0 g rho u ≤ latE0 h cd a0 g rho 0) :
    ∑ j : Fin N, h * (step u j / h) ^ 2
      ≤ R2 L cd a0 (∑ j : Fin N, h * (g j) ^ 2) (∑ j : Fin N, h * (rho j) ^ 2) := by
  -- the deleted growth bound is what the record's proof uses term by term; with the profile 0 there is no
  -- lower bound on the cell energy at all, and the file cannot close the gradient estimate:
  have hterm : ∀ j : Fin N, (h * cd) * ((|step u j / h + g j| / a0) ^ 2 / 2 - 2)
      ≤ (h * cd) * (0 : ℝ) := by
    intro j
    nlinarith [sq_nonneg (step u j / h + g j)]
  nlinarith [hterm ⟨0, by omega⟩]

end QW4.GL.TWM2

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
