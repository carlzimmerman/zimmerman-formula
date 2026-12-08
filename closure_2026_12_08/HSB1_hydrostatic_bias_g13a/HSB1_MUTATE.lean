-- HSB1 MUTATE (record-only high end flipped to FAILS; must fail): from the printed side words (hsb1.out) to the G13a like-for-like word.
-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.
-- Side word codes: 1 = PASSES, -1 = FAILS.
-- Word codes: 1 SHARED FAIL, 2 FORM B ONLY, 3 LCDM ONLY, 4 BOTH PASS, 8 CANNOT BE DECIDED WITH DATA IN HAND.
def lfl (b lc lo hi : Int) : Nat :=
  if ¬ (lc = lo ∧ lc = hi) then 8
  else if b = -1 ∧ lc = -1 then 1
  else if b = -1 ∧ lc = 1 then 2
  else if b = 1 ∧ lc = -1 then 3
  else 4
-- form B (no hydrostatic input): FAILS on both footings.
def formB : Int := -1
-- LCDM, RC: set D central 0.915 FAILS, low 0.85 FAILS, high 0.95 PASSES (both footings)
-- record-only (A1): central 0.925 FAILS, low 0.85 FAILS, high 0.95 PASSES (both footings)
def lD   : Int × Int × Int := (-1, -1, 1)
def lRec : Int × Int × Int := (-1, -1, -1)
theorem setD_word : lfl formB lD.1 lD.2.1 lD.2.2 = 8 := by decide
theorem record_word : lfl formB lRec.1 lRec.2.1 lRec.2.2 = 8 := by decide
-- LFX1's two ends reproduced: (1-b) = 1 -> LCDM PASSES -> FORM B ONLY; (1-b) = 0.8 -> FAILS -> SHARED FAIL
theorem lfx1_ends : lfl formB 1 1 1 = 2 ∧ lfl formB (-1) (-1) (-1) = 1 := by decide
