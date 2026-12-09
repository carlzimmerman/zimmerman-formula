-- JGS1: joint grader bookkeeping, written by jgs1.py grade. Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.
-- Lean checks the bookkeeping (word lists, tallies, per-row 'passes for some member' flags), not the physics.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def formBCanonical : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def frz1Canonical : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def formBGCanonical : List Nat := [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
def rgt2Canonical : List Nat := [1, 0, 0, 0, 3, 3, 1, 0, 3, 3, 1, 1, 0, 1, 0, 2, 2]
def everCanonicalR : List Bool := [false, true, false, true, true, true, true, true, true, true, false, false, true, false, true, false, false]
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
theorem k0_formB_canonical : formBCanonical = frz1Canonical := by decide
theorem k0_formBG_canonical : formBGCanonical = rgt2Canonical := by decide
theorem tally_formB_canonical : count 0 formBCanonical = 10 ∧ count 1 formBCanonical = 5 ∧ count 2 formBCanonical = 2 := by decide
theorem noMemberPasses_canonical_R : ((everCanonicalR.drop 1).all (fun b => b)) = false := by decide
theorem never_G10_canonical_R : everCanonicalR.getD 10 true = false := by decide
theorem never_G11_canonical_R : everCanonicalR.getD 11 true = false := by decide
theorem never_G13_canonical_R : everCanonicalR.getD 13 true = false := by decide
theorem never_G15_canonical_R : everCanonicalR.getD 15 true = false := by decide
theorem never_G16_canonical_R : everCanonicalR.getD 16 true = false := by decide
theorem bestSum_canonical_R : bestCanonicalR.1 + bestCanonicalR.2.1 + bestCanonicalR.2.2.1 + bestCanonicalR.2.2.2 = 17 := by decide
theorem noMemberPasses_canonical_N : ((everCanonicalN.drop 1).all (fun b => b)) = false := by decide
theorem never_G10_canonical_N : everCanonicalN.getD 10 true = false := by decide
theorem never_G11_canonical_N : everCanonicalN.getD 11 true = false := by decide
theorem never_G13_canonical_N : everCanonicalN.getD 13 true = false := by decide
theorem never_G15_canonical_N : everCanonicalN.getD 15 true = false := by decide
theorem never_G16_canonical_N : everCanonicalN.getD 16 true = false := by decide
theorem bestSum_canonical_N : bestCanonicalN.1 + bestCanonicalN.2.1 + bestCanonicalN.2.2.1 + bestCanonicalN.2.2.2 = 17 := by decide
theorem k0_formB_alt : formBAlt = frz1Alt := by decide
theorem k0_formBG_alt : formBGAlt = rgt2Alt := by decide
theorem tally_formB_alt : count 0 formBAlt = 10 ∧ count 1 formBAlt = 5 ∧ count 2 formBAlt = 2 := by decide
theorem noMemberPasses_alt_R : ((everAltR.drop 1).all (fun b => b)) = false := by decide
theorem never_G10_alt_R : everAltR.getD 10 true = false := by decide
theorem never_G11_alt_R : everAltR.getD 11 true = false := by decide
theorem never_G13_alt_R : everAltR.getD 13 true = false := by decide
theorem never_G15_alt_R : everAltR.getD 15 true = false := by decide
theorem never_G16_alt_R : everAltR.getD 16 true = false := by decide
theorem bestSum_alt_R : bestAltR.1 + bestAltR.2.1 + bestAltR.2.2.1 + bestAltR.2.2.2 = 17 := by decide
theorem noMemberPasses_alt_N : ((everAltN.drop 1).all (fun b => b)) = false := by decide
theorem never_G10_alt_N : everAltN.getD 10 true = false := by decide
theorem never_G11_alt_N : everAltN.getD 11 true = false := by decide
theorem never_G13_alt_N : everAltN.getD 13 true = false := by decide
theorem never_G15_alt_N : everAltN.getD 15 true = false := by decide
theorem never_G16_alt_N : everAltN.getD 16 true = false := by decide
theorem bestSum_alt_N : bestAltN.1 + bestAltN.2.1 + bestAltN.2.2.1 + bestAltN.2.2.2 = 17 := by decide
