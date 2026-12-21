/-! CEH1: the frozen word rule on the values read (hundredths of km/s). Certifies the arithmetic of the rule, not the data or the physics.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
namespace CEH1
/-- Share of the excess E removed by a rebuilt excess r. -/
def explains (E r : Int) : Bool := decide (2 * (E - r) ≥ E)
def contributes (E r : Int) : Bool := !explains E r && decide (5 * (E - r) ≥ E)
/-- Gap at least 5 km/s and at least 3 sigma, statistics and systematics in quadrature. -/
def gapReal (g st sy : Int) : Bool := decide (g.natAbs ≥ 500) && decide (g * g ≥ 9 * (st * st + sy * sy))
def above2 (x s : Int) : Bool := decide (x ≥ 2 * s)

theorem distance_contributes : contributes 1438 821 = true := by decide
theorem distance_fragile : explains 1438 498 = true ∧ contributes 1438 1383 = false ∧ explains 1438 1383 = false := by decide
theorem frozen_gap_not_real : gapReal 315 371 380 = false := by decide
theorem direction_no : gapReal 21 96 0 = false := by decide
/-- Post hoc, carries no word: the 30 degree wedge. -/
theorem wedge_gap_posthoc : gapReal 1002 96 306 = true := by decide
/-- FORM B LOW needs both tracers above the band: canonical has the Cepheids only, alt neither. -/
theorem form_b_not_low : (above2 896 442 && above2 (-123) 381) = false ∧ above2 896 442 = true ∧ above2 233 442 = false := by decide
end CEH1
#print axioms CEH1.distance_contributes
#print axioms CEH1.form_b_not_low
