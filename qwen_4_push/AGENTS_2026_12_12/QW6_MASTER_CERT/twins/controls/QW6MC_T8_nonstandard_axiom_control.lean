/-
QW6_MASTER_CERT twin T8_nonstandard_axiom_control — must FAIL to compile.

Control of TWIN T8: an axiom-free theorem at the same audit assertion. It must COMPILE.
-/

import MasterGravityCert

noncomputable section
set_option linter.unusedVariables false
namespace QW6MCTwinT8C
universe u

theorem genuine : (1 : ℝ) = 1 := rfl

/-- info: 'QW6MCTwinT8C.genuine' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms genuine

end QW6MCTwinT8C

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
