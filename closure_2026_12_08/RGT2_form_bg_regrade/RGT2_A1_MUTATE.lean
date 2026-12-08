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
-- PLANTED FALSE: one PASSES more on canonical. Must not compile.
theorem planted_wrong : count 0 rowsCanonical = 7 := by decide
