/-
QW5_R5_SLIP · twins/T2_law_sources.lean — TWIN, must FAIL to compile.
MUTATION: "the a0 law sector's remainder rho vanishes identically, so the a0 sector can be dropped
everywhere and sources the second-order slip nowhere."  Refuted by QW5R5.rho_zero (rho has a CUBIC
zero at u = 0, not an identical zero) and by qw5_slip_derive.py K2/K7.
-/
import QW5R5

noncomputable section
open Real

namespace QW5R5

theorem twin2_law_remainder_identically_zero (u : ℝ) : rho u = 0 := by
  unfold rho
  ring

end QW5R5

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
