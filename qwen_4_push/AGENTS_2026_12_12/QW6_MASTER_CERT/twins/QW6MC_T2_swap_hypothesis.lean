/-
QW6_MASTER_CERT twin T2_swap_hypothesis — must FAIL to compile.

`formB_flux_lower` with its inequality REVERSED, proved by the true theorem: the
theorem cannot be handed to the opposite order. Content failure.
-/

import MasterGravityCert

noncomputable section
set_option linter.unusedVariables false
namespace QW6MCTwinT2
universe u

theorem flux_reversed {E : Type u} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (K : SOB1.Coef) (p q : E) :
    inner ℝ (K.Df p - K.Df q) (p - q) ≤
      K.c / K.a0 ^ 2 * (‖p - q‖ ^ 3 / (K.a0 + ‖p - q‖)) := by
  exact Spine4.S2b.formB_flux_lower K p q

end QW6MCTwinT2

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
