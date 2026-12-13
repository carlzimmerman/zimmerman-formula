/-
QW5_R5_SLIP · twins/controls/C2_law_cubic.lean — CONTROL, must COMPILE.
T2 with the mutation undone: rho has a zero of order three at u = 0 (rho 0 = 0 and rho' 0 = 0), which
is exactly why the a0 sector cannot source the A slot at order e^2.
-/
import QW5R5

noncomputable section
open Real

namespace QW5R5

theorem control2_rho_cubic_zero :
    rho 0 = 0 ∧ (∀ u : ℝ, 1 + u ≠ 0 → HasDerivAt rho (u ^ 2 * (2 + u) / (1 + u) ^ 2) u)
      ∧ deriv rho 0 = 0 := by
  refine ⟨rho_zero, fun u hu => rho_hasDerivAt u hu, ?_⟩
  rw [(rho_hasDerivAt 0 (by norm_num)).deriv]
  norm_num

end QW5R5

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
