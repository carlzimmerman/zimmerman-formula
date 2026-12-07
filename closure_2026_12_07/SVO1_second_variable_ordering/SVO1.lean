/-
SVO1: the word read from the printed numbers in svo1.out (milli-dex, rounded as printed).
T1 fails for a variable if some class mean after the one-line fit has |mean| > 0.100 dex.
Matched-input: a pair differs if |diff| > 0.100 and |diff| >= 2 sigma.
No sorry, no axiom; `decide` only.
-/
namespace SVO1

def t1Fails (means : List Int) : Bool := means.any (fun m => decide (m.natAbs > 100))
def differs (d s : Int) : Bool := decide (d.natAbs > 100) && decide (d.natAbs ≥ 2 * s.natAbs)

-- canonical, T1 class means D / U / E (svo1.out)
theorem X1_canonical : t1Fails [133, -74, -60] = true := by decide
theorem X2_canonical : t1Fails [216, -209, -7] = true := by decide
theorem X3_canonical : t1Fails [123, -437, 314] = true := by decide
theorem X4_canonical : t1Fails [193, -233, 40] = true := by decide
theorem X5_canonical : t1Fails [143, -147, 4] = true := by decide
theorem X6_canonical : t1Fails [308, -308, 0] = true := by decide
-- alt
theorem X1_alt : t1Fails [130, -73, -57] = true := by decide
theorem X2_alt : t1Fails [215, -209, -6] = true := by decide
theorem X3_alt : t1Fails [120, -443, 324] = true := by decide
theorem X4_alt : t1Fails [191, -234, 42] = true := by decide
theorem X5_alt : t1Fails [140, -146, 6] = true := by decide
theorem X6_alt : t1Fails [309, -309, 0] = true := by decide

/-- No listed variable passes T1, so none can PASS on either footing. -/
theorem no_variable_passes_T1 :
    ([[133, -74, -60], [216, -209, -7], [123, -437, 314], [193, -233, 40], [143, -147, 4], [308, -308, 0],
      [130, -73, -57], [215, -209, -6], [120, -443, 324], [191, -234, 42], [140, -146, 6], [309, -309, 0]] : List (List Int)).all t1Fails = true := by
  decide

-- matched-input row: D vs U and D vs E differ on both footings
theorem matched_DU_canonical : differs 611 37 = true := by decide
theorem matched_DE_canonical : differs (-230) 81 = true := by decide
theorem matched_DU_alt : differs 612 37 = true := by decide
theorem matched_DE_alt : differs (-236) 81 = true := by decide

-- the frozen mock T2 in D fails (|0.295 - 0.327| = 0.032 > 2 x 0.010) ...
theorem mock_frozen_T2_D_fails : decide ((295 - 327 : Int).natAbs ≤ 2 * 10) = false := by decide
-- ... and passes under D1: 32^2 <= 4 (10^2 + 40^2)
theorem mock_D1_T2_D_passes : decide ((32 : Nat) ^ 2 ≤ 4 * (10 ^ 2 + 40 ^ 2)) = true := by decide

end SVO1
-- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
