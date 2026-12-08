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
-- PLANTED FALSE: one FAILS fewer on canonical. Must not compile.
theorem planted_wrong : count 1 rowsCanonical = 6 := by decide
