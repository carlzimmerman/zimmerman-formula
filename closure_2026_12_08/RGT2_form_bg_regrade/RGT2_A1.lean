-- RGT2 A1: form B-G at each footing's own interior length; (information only) touched-row words and tallies per footing, written by rgt2_grade.py. Codes: 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.
-- G1, G2, G3: (value x 10^4, line x 10^4), PASSES iff value <= line. G6: (384, Delta lower x 100), FAILS iff 384 <= bound. kappa = 1/2, 5.41, ell FITTED.
def le (p : Nat × Nat) : Bool := decide (p.1 ≤ p.2)
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def g1Canonical : Nat × Nat := (2920, 10000)
def g2Canonical : Nat × Nat := (120302, 140671)
def g3Canonical : Nat × Nat := (7587, 10000)
def g6Canonical : Nat × Nat := (384, 1505)
def rowsCanonical : List Nat := [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
def g1Alt : Nat × Nat := (2913, 10000)
def g2Alt : Nat × Nat := (131858, 140671)
def g3Alt : Nat × Nat := (7881, 10000)
def g6Alt : Nat × Nat := (384, 1703)
def rowsAlt : List Nat := [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
theorem g1_canonical : le g1Canonical = true := by decide
theorem g2_canonical : le g2Canonical = true := by decide
theorem g3_canonical : le g3Canonical = true := by decide
theorem g6_canonical : le g6Canonical = true := by decide
theorem tally_canonical : count 0 rowsCanonical = 6 ∧ count 1 rowsCanonical = 5 ∧ count 2 rowsCanonical = 2 ∧ count 3 rowsCanonical = 4 := by decide
theorem g1_alt : le g1Alt = true := by decide
theorem g2_alt : le g2Alt = true := by decide
theorem g3_alt : le g3Alt = true := by decide
theorem g6_alt : le g6Alt = true := by decide
theorem tally_alt : count 0 rowsAlt = 6 ∧ count 1 rowsAlt = 5 ∧ count 2 rowsAlt = 2 ∧ count 3 rowsAlt = 4 := by decide
