/-
HRC1 D1: the words read from the printed numbers in hrc1_d1.out (milli-dex; rates per mille).
Control word: n < 5 NOT EVALUABLE; |M| <= 150 ON THE LAW. Difference: DIFFERENT MISS if |d| > 150 and |d| >= 2 e_d.
Planted check (i) passes at >= 950; LOW POWER if the -0.30 detection rate < 500.
No sorry, no axiom; `decide` only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
namespace HRC1D1

def ctrlOnLaw (n : Nat) (m : Int) : Bool := decide (n ≥ 5) && decide (m.natAbs ≤ 150)
def differentMiss (d ed : Int) : Bool := decide (d.natAbs > 150) && decide (d.natAbs ≥ 2 * ed.natAbs)
def checkPass (r : Nat) : Bool := decide (r ≥ 950)
def lowPower (r : Nat) : Bool := decide (r < 500)

theorem ctrl_canonical : ctrlOnLaw 6 (-9) = true := by decide
theorem ctrl_alt : ctrlOnLaw 6 (-44) = true := by decide
theorem diff_canonical_none : differentMiss (-215) 239 = false := by decide
theorem diff_alt_none : differentMiss (-214) 277 = false := by decide
theorem check_i_pass : checkPass 1000 = true := by decide
theorem low_power_canonical : lowPower 1 = true := by decide
theorem low_power_alt : lowPower 0 = true := by decide
-- range-matched and no-flagged sets: n 4, not evaluable
theorem range_matched_not_evaluable : ctrlOnLaw 4 (-9) = false := by decide
-- mutation moves M_ctrl from -9 to +729, by more than 100
theorem mutate_moves : decide ((729 : Int) - (-9) > 100) = true := by decide

end HRC1D1
