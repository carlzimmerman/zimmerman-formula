/-
QW6_MASTER_CERT twin T2_swap_hypothesis_control — must FAIL to compile.

Control of TWIN T2: the inequality at its true order, proved by the true theorem.
It must COMPILE.
-/

import MasterGravityCert

noncomputable section
set_option linter.unusedVariables false
namespace QW6MCTwinT2C
universe u

theorem flux_true {E : Type u} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (K : SOB1.Coef) (p q : E) :
    K.c / K.a0 ^ 2 * (‖p - q‖ ^ 3 / (K.a0 + ‖p - q‖)) ≤
      inner ℝ (K.Df p - K.Df q) (p - q) := by
  exact Spine4.S2b.formB_flux_lower K p q

end QW6MCTwinT2C

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
