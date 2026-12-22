/-
MBF15 MUTANT (must fail): the jump of the charge's acceleration at a layer of charge in form B (mu_K = 0, mu(x) = x/(1+x)).
F(E) = (1 - mu(|E|/a0)) E = a0 E / (a0 + |E|) is the hold equation's flux, G(E) = mu(|E|/a0) E = E |E| / (a0 + |E|).
Premises, visible as hypotheses: Poisson's jump [d_n phi] = 4 pi G sigma and the hold equation's jump [F(E_n)] = 4 pi G sigma
at a sheet with no baryons (V3_FULL_PICTURE lines 23-30, with J_Y = mu - 1); the charge's acceleration a = -grad phi + grad Xi.
Lean certifies that the conclusions follow, not the premises.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/MBF_moving_body_form_b/MBF15_layer_jump/MBF15_MUTATE.lean
Mutation: the charge feels -grad phi only (the +grad Xi term dropped); the jump identity must then fail.
-/
import Mathlib

namespace MBF15

noncomputable def F (a0 E : ℝ) : ℝ := a0 * E / (a0 + |E|)
noncomputable def G (a0 E : ℝ) : ℝ := E * |E| / (a0 + |E|)

/-- The split E = F(E) + G(E). -/
theorem split (a0 E : ℝ) (ha : 0 < a0) : F a0 E + G a0 E = E := by
  unfold F G
  have h : 0 < a0 + |E| := by positivity
  field_simp

/-- MUTANT of step 1: with a = -grad phi only, the same identity is claimed. It is false: the jump is then -s. -/
theorem jump_mutant (a0 Ein Eout pin pout s : ℝ) (ha : 0 < a0)
    (hP : pout - pin = s) (hH : F a0 Eout - F a0 Ein = s) :
    (-pout) - (-pin) = G a0 Eout - G a0 Ein := by
  have h1 := split a0 Eout ha
  have h2 := split a0 Ein ha
  linarith

end MBF15

#print axioms MBF15.jump_mutant
