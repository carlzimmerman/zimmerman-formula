-- RGT1: form B-T words for the touched rows and the seventeen-row tally per footing (written by rgt1_grade.py).
-- G1, G3: (value x 10^4, line x 10^4), PASSES iff value <= line. G2: (carrier chi2 x 10^4, crit95 x 10^4), FAILS if chi2 > crit.
-- G6: (384, Delta lower bound x 100), FAILS iff 384 <= bound. Codes: 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED FOR THIS COMPLETION.
-- kappa = 1/2 and 5.41 FITTED; n and T* FITTED. Adopts nothing.
def le (p : Nat × Nat) : Bool := decide (p.1 ≤ p.2)
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def g1Canonical : Nat × Nat := (14284, 10000)
def g2Canonical : Nat × Nat := (9878965, 140671)
def g3Canonical : Nat × Nat := (97, 10000)
def g6Canonical : Nat × Nat := (384, 1348)
def rowsCanonical : List Nat := [1, 1, 1, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
def g1Alt : Nat × Nat := (16021, 10000)
def g2Alt : Nat × Nat := (9900795, 140671)
def g3Alt : Nat × Nat := (117, 10000)
def g6Alt : Nat × Nat := (384, 1498)
def rowsAlt : List Nat := [1, 1, 1, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
theorem g1_canonical_fails : le g1Canonical = false := by decide
theorem g2_canonical_fails : le g2Canonical = false := by decide
theorem g3_canonical_passes : le g3Canonical = true := by decide
theorem g6_canonical_fails : le g6Canonical = true := by decide
theorem tally_canonical : count 0 rowsCanonical = 4 ∧ count 1 rowsCanonical = 7 ∧ count 2 rowsCanonical = 2 ∧ count 3 rowsCanonical = 4 := by decide
theorem g1_alt_fails : le g1Alt = false := by decide
theorem g2_alt_fails : le g2Alt = false := by decide
theorem g3_alt_passes : le g3Alt = true := by decide
theorem g6_alt_fails : le g6Alt = true := by decide
theorem tally_alt : count 0 rowsAlt = 4 ∧ count 1 rowsAlt = 7 ∧ count 2 rowsAlt = 2 ∧ count 3 rowsAlt = 4 := by decide
