/-
QW5_R5_SLIP · twins/T4_N_mode_free.lean — TWIN, must FAIL to compile.
MUTATION: "the constant mode is free: the N slot does not see it."  Refuted by
QW5R5.N_const_mode_ne (the N slot's coefficient on Phi2 = Psi2 = K is 2 mu^2 r^2 K, non-zero), which is
the sympy-certified eps^2 coefficient of the record's density (qw5_slip_derive.py K5c).
-/
import QW5R5

noncomputable section
open Real

namespace QW5R5

theorem twin4_constant_mode_free (mu r : ℝ) : 2 * mu ^ 2 * r ^ 2 * (1 : ℝ) = 0 := by
  ring

end QW5R5

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
