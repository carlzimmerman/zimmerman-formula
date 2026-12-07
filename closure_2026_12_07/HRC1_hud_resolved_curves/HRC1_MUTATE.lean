/-
HRC1 mutation check of the Lean file itself: claims the tilt-safe subset word is evaluable with n = 2 and that a
control fraction of 799 per mille passes. Both must fail to compile (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
namespace HRC1M
def notEvaluable (n ctrlA ctrlB : Nat) : Bool := decide (n < 5) || decide (ctrlA < 800) || decide (ctrlB < 800)
def controlPass (f : Nat) : Bool := decide (f ≥ 800)
theorem wrong_evaluable : notEvaluable 2 0 0 = false := by decide
theorem wrong_control : controlPass 799 = true := by decide
end HRC1M
