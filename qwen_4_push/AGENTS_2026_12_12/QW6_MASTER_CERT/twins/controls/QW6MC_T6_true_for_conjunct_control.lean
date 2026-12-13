/-
QW6_MASTER_CERT twin T6_true_for_conjunct_control — must FAIL to compile.

Control of TWIN T6: the second projection, the member actually wanted. It must COMPILE.
-/

import MasterGravityCert

noncomputable section
set_option linter.unusedVariables false
namespace QW6MCTwinT6C
universe u

theorem true_for_poincare_control
    (h : (True : Prop) ∧ (∀ (a b : ℝ), QW5.S2bBuild.PoincareTest a b)) :
    (∀ (a b : ℝ), QW5.S2bBuild.PoincareTest a b) := h.2

end QW6MCTwinT6C

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
