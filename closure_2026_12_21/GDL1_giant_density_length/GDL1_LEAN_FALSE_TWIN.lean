/-! GDL1: the frozen word rules on the values read. 1/h in ten-thousandths per kpc, speeds in hundredths of km/s. Certifies the arithmetic of the
rules, not the data or the physics. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
namespace GDL1
/-- 1/h = y with error s (squared: s2), both in 1/10000. "Too long" needs y - 1/3 > 2 s, i.e. (3 y - 10000)^2 > 36 s2 with y above 1/3. -/
def tooLong (y s2 : Int) : Bool := decide (3 * y > 10000) && decide ((3 * y - 10000) * (3 * y - 10000) > 36 * s2)
/-- "Fits" also needs the error of h on the side facing 3 to be at most 0.5 kpc: 1/(y - s) - 1/y <= 1/2. s is a lower bound of the error. -/
def fits (y s : Int) : Bool := decide (2 * 10000 * s ≤ (y - s) * y)
def closed (g s2 : Int) : Bool := decide (g.natAbs < 500) && decide (g * g < 4 * s2)
def gate (spread : Int) : Bool := decide (spread ≤ 600)
def above2 (x s : Int) : Bool := decide (x ≥ 2 * s)

/-- Frozen error: 255 (stat) and 1750 (syst, the largest shift of any variation, taken both ways). -/
theorem h_not_too_long_by_rule : tooLong 6700 (255 * 255 + 1750 * 1750) = false := by decide
theorem h_does_not_fit_three : fits 6700 1768 = false ∧ 1768 * 1768 ≤ 255 * 255 + 1750 * 1750 := by decide
/-- Post hoc, carries no word: the largest shift towards 3 kpc is 621. -/
theorem signed_error_posthoc : tooLong 6700 (255 * 255 + 621 * 621) = true := by decide
theorem gap_closed : closed 126 (106 * 106 + 496 * 496) = false := by decide
theorem groups_gate : gate 589 = true ∧ gate 1391 = false ∧ gate 2455 = false := by decide
theorem form_b_not_low : (above2 880 543 && above2 896 442) = false ∧ (above2 216 543 && above2 233 442) = false := by decide
end GDL1
#print axioms GDL1.h_does_not_fit_three
#print axioms GDL1.form_b_not_low
