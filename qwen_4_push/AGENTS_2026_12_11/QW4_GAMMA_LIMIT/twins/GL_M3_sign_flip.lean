import QW4GL_Lattice

/-!
# TWIN GL-M3 (must FAIL to compile): the h-uniform gradient bound with the sign of f flipped

`QW4.GL.grad_bound_uniform` uses `f >= t^2/2 - 2`. This twin flips the sign of the density (f -> -f), i.e. the
flux mu -> -mu of the sign-flipped lattice energy of twin W1. Then `E_h(u) <= E_h(0)` is compatible with an
arbitrarily large gradient (the energy is unbounded below along a sawtooth), so the claimed bound is FALSE.
The proof fails at the sign of the lower bound.
-/

open Set Filter Topology
open scoped BigOperators

namespace QW4.GL.TWM3

open DRV1.LAT

/-- the sign-flipped energy: density -f -/
noncomputable def latEneg {N : ℕ} (h cd a0 : ℝ) (g rho : Fin N → ℝ) (u : Fin N → ℝ) : ℝ :=
  ∑ j : Fin N, (h * cd) * (-fB (|step u j / h + g j| / a0)) + ∑ j : Fin N, (h * rho j) * u j

/-- TWIN: T3 with f replaced by -f. Must NOT compile. -/
theorem grad_bound_sign_flip {N : ℕ} (h cd a0 L : ℝ) (hh : 0 < h) (hcd : 0 < cd) (ha0 : 0 < a0)
    (hL : (N : ℝ) * h = L) (hLpos : 0 < L) (g rho : Fin N → ℝ) (u : Fin N → ℝ)
    (hu : latEneg h cd a0 g rho u ≤ latEneg h cd a0 g rho 0) :
    ∑ j : Fin N, h * (step u j / h) ^ 2
      ≤ R2 L cd a0 (∑ j : Fin N, h * (g j) ^ 2) (∑ j : Fin N, h * (rho j) ^ 2) := by
  -- the record's proof needs a LOWER bound on the density; with -f the density is bounded above and the
  -- estimate has the wrong sign, so no bound on the gradient follows:
  have hterm : ∀ j : Fin N, (h * cd) * ((|step u j / h + g j| / a0) ^ 2 / 2 - 2)
      ≤ (h * cd) * (-fB (|step u j / h + g j| / a0)) := by
    intro j
    have := fB_ge_sq_half (show (0 : ℝ) ≤ |step u j / h + g j| / a0 by positivity)
    nlinarith [this, fB_nonneg (show (0 : ℝ) ≤ |step u j / h + g j| / a0 by positivity)]
  nlinarith [hterm ⟨0, by omega⟩]

end QW4.GL.TWM3

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
