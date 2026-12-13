/-
QW6_MASTER_CERT twin T8_nonstandard_axiom — must FAIL to compile.

A theorem resting on a declared `axiom cheat` is asserted to carry the standard axiom set:
the audit assertion fails on the non-standard axiom. Content failure on the audit criterion.
-/

import MasterGravityCert

noncomputable section
set_option linter.unusedVariables false
namespace QW6MCTwinT8
universe u

axiom cheat : False

theorem bogus : (1 : ℝ) = 2 := False.elim cheat

/-- info: 'QW6MCTwinT8.bogus' depends on axioms: [propext, Classical.choice, Quot.sound] -/
#guard_msgs in
#print axioms bogus

end QW6MCTwinT8

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
