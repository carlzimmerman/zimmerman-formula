/-
HRC1 D1 mutation check of the Lean file: claims the canonical difference is a DIFFERENT MISS and that the controls
read on the law with n 4. Both must fail to compile (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
namespace HRC1D1M
def ctrlOnLaw (n : Nat) (m : Int) : Bool := decide (n ≥ 5) && decide (m.natAbs ≤ 150)
def differentMiss (d ed : Int) : Bool := decide (d.natAbs > 150) && decide (d.natAbs ≥ 2 * ed.natAbs)
theorem wrong_diff : differentMiss (-215) 239 = true := by decide
theorem wrong_n : ctrlOnLaw 4 (-9) = true := by decide
end HRC1D1M
