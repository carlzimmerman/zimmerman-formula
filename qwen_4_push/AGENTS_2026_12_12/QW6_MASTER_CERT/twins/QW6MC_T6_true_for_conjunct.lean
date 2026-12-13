/-
QW6_MASTER_CERT twin T6_true_for_conjunct — must FAIL to compile.

`True` handed in place of a conjunction member: the first projection is `True`, not the
PoincareTest statement. Content failure.
-/

import MasterGravityCert

noncomputable section
set_option linter.unusedVariables false
namespace QW6MCTwinT6
universe u

theorem true_for_poincare
    (h : (True : Prop) ∧ (∀ (a b : ℝ), QW5.S2bBuild.PoincareTest a b)) :
    (∀ (a b : ℝ), QW5.S2bBuild.PoincareTest a b) := h.1

end QW6MCTwinT6

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
