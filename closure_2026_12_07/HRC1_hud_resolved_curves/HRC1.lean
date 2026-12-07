/-
HRC1: the words read from the printed numbers in hrc1.out (milli-dex; control fractions per mille).
Subset word lines: NOT EVALUABLE if n < 5 or control (a) or (b) < 800 per mille.
LOW STANDS: M <= -150 and M + 2E <= -50. Slope: TILT SLOPE PRESENT if b - 2 sb > 0; NO TILT SLOPE DETECTED if |b| <= 2 sb.
No sorry, no axiom; `decide` only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
namespace HRC1

def notEvaluable (n ctrlA ctrlB : Nat) : Bool := decide (n < 5) || decide (ctrlA < 800) || decide (ctrlB < 800)
def lowStands (m e : Int) : Bool := decide (m ≤ -150) && decide (m + 2 * e ≤ -50)
def slopePresent (b sb : Int) : Bool := decide (b - 2 * sb > 0)
def noSlope (b sb : Int) : Bool := decide (b.natAbs ≤ 2 * sb.natAbs)
def controlPass (f : Nat) : Bool := decide (f ≥ 800)

-- frozen word, tilt-safe subset (i >= 55): n 2, controls (a) 0, (b) 0 on both footings
theorem word_canonical_not_evaluable : notEvaluable 2 0 0 = true := by decide
theorem word_alt_not_evaluable : notEvaluable 2 0 0 = true := by decide
-- control (c) passes (999 per mille) on both footings, so the slope word is readable
theorem control_c_passes : controlPass 999 = true := by decide
-- tilt slope on all 15 rows: b +38, sigma_b 718 (both footings)
theorem slope_none : noSlope 38 718 = true := by decide
theorem slope_not_present : slopePresent 38 718 = false := by decide
-- mutation (nu = 1): tilt-safe mean moves from -550 to +235, by more than 100
theorem mutate_moves : decide ((235 : Int) - (-550) > 100) = true := by decide
-- information only (no word): all 15 rows would meet the LOW STANDS lines
theorem info_all_canonical : lowStands (-550) 178 = true := by decide
theorem info_all_alt : lowStands (-583) 206 = true := by decide
-- the two tilt-safe rows alone would meet the numeric lines, but n < 5 keeps the word NOT EVALUABLE
theorem info_safe_numeric_canonical : lowStands (-550) 231 = true := by decide
theorem info_safe_numeric_alt : lowStands (-583) 254 = true := by decide

end HRC1
