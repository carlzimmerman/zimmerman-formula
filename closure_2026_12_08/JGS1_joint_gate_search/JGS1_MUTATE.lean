-- JGS1: joint grader bookkeeping, written by jgs1.py grade. Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.
-- Lean checks the bookkeeping (word lists, tallies, per-row 'passes for some member' flags), not the physics.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def formBCanonical : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def frz1Canonical : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def formBGCanonical : List Nat := [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
def rgt2Canonical : List Nat := [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
def everCanonicalR : List Bool := [false, true, false, true, true, true, true, true, true, true, false, true, true, false, true, false, false]
def bestCanonicalR : Nat × Nat × Nat × Nat := (10, 5, 2, 0)
def everCanonicalN : List Bool := [false, true, true, true, true, true, true, true, true, true, false, false, true, false, true, false, false]
def bestCanonicalN : Nat × Nat × Nat × Nat := (11, 4, 2, 0)
def formBAlt : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def frz1Alt : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def formBGAlt : List Nat := [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
def rgt2Alt : List Nat := [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
def everAltR : List Bool := [false, true, false, true, true, true, true, true, true, true, false, false, true, false, true, false, false]
def bestAltR : Nat × Nat × Nat × Nat := (10, 5, 2, 0)
def everAltN : List Bool := [false, true, true, true, true, true, true, true, true, true, false, false, true, false, true, false, false]
def bestAltN : Nat × Nat × Nat × Nat := (11, 4, 2, 0)
-- PLANTED FALSE: G11 passes for some member on canonical. Must not compile.
theorem never_G11_canonical_R : everCanonicalR.getD 11 true = false := by decide
