/-! SUN1: the frozen word rules on the values read, speeds in hundredths of km/s. Certifies the arithmetic of the rules, not the data or the physics.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
namespace SUN1
/-- needed speed n at least 3 s from a source's v (s rounded up); within 2 s (s rounded down). -/
def far (v s n : Int) : Bool := decide ((v - n).natAbs ≥ (3 * s).natAbs)
def near (v s n : Int) : Bool := decide ((v - n).natAbs ≤ (2 * s).natAbs)
/-- |v - n| >= k sigma with sigma squared = s2. -/
def away (v s2 n k : Int) : Bool := decide ((v - n) * (v - n) ≥ k * k * s2)
def shape (d e : Int) : Bool := decide (d ≥ 500) && decide (d ≥ 3 * e)

/-- Target s = 1: the needed speed is at least 3 sigma from each of the four sources: SOURCES reads CANNOT CLOSE. -/
theorem canonical_all_four_far : far 25149 109 22443 = true ∧ far 24854 84 22443 = true ∧ far 24149 183 22443 = true ∧ far 24700 400 22443 = true := by decide
/-- Target top of the baryon band. -/
theorem canonical_top_all_four_far : far 25149 109 23376 = true ∧ far 24854 84 23376 = true ∧ far 24149 183 23376 = true ∧ far 24700 400 23376 = true := by decide
theorem alt_all_four_far : far 25149 109 23401 = true ∧ far 24854 84 23401 = true ∧ far 24149 183 23401 = true ∧ far 24700 400 23401 = true := by decide
/-- Alt, top of the band: within 2 sigma of Keck, so CAN CLOSE there. -/
theorem alt_top_near_keck : near 24149 182 24268 = true := by decide
/-- Between 2 and 3 sigma: WEAK. -/
theorem own_stars_canonical_weak : away 24048 507949 22443 3 = false ∧ away 24048 507949 22443 2 = true := by decide
theorem own_stars_alt_allowed : away 24048 507949 23401 3 = false ∧ away 24048 507949 23401 2 = false := by decide
/-- Post hoc, repaired weights: the same two words. -/
theorem own_stars_repaired_same_words : away 24171 452225 22443 3 = false ∧ away 24171 452225 22443 2 = true ∧ away 24171 452225 23401 3 = false ∧ away 24171 452225 23401 2 = false := by decide
theorem shape_remains : shape 1505 81 = true ∧ shape 1414 81 = true := by decide
/-- Post hoc: with the sector jackknife error the shape still passes the frozen 3 sigma line. -/
theorem shape_remains_honest_error : shape 1505 349 = true ∧ shape 1414 350 = true := by decide
/-- Post hoc: with the error on the excess folded in, canonical stays at least 3 sigma from all four. -/
theorem folded_canonical_still_far : away 25149 226250 22443 3 = true ∧ away 24854 221425 22443 3 = true ∧ away 24149 247858 22443 3 = true ∧ away 24700 374369 22443 3 = true := by decide
/-- Post hoc: alt does not; Keck is then within 2 sigma, so alt's word is fragile. -/
theorem folded_alt_not_far : away 24149 247858 23401 2 = false := by decide
/-- A solar speed error that moves inner and outer speeds by the same amount leaves their difference unchanged. -/
theorem common_shift_keeps_the_shape (o i d : Int) : (o - d) - (i - d) = o - i := by omega
end SUN1
#print axioms SUN1.canonical_all_four_far
#print axioms SUN1.shape_remains_honest_error
#print axioms SUN1.common_shift_keeps_the_shape
