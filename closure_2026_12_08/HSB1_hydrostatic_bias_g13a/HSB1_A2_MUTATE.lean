-- HSB1 A2 MUTATE (low end flipped to FAILS; must fail): from the printed side words (hsb1_a2.out) to G13a's hydrostatic-free like-for-like word.
-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.
-- Side codes 1 PASSES, -1 FAILS. Word codes: 1 SHARED FAIL, 2 FORM B ONLY, 3 LCDM ONLY, 4 BOTH PASS, 8 CANNOT BE DECIDED.
def lfl (b lc lo hi : Int) : Nat :=
  if ¬ (lc = lo ∧ lc = hi) then 8
  else if b = -1 ∧ lc = -1 then 1
  else if b = -1 ∧ lc = 1 then 2
  else if b = 1 ∧ lc = -1 then 3
  else 4
def formB : Int := -1
-- LCDM on eRASS1's WL M500: q 1 FAILS, q 0.86 PASSES, q 1.14 FAILS (both footings)
def lA2 : Int × Int × Int := (-1, -1, -1)
theorem a2_word : lfl formB lA2.1 lA2.2.1 lA2.2.2 = 8 := by decide
-- beside it, unchanged: record-only (A1) word 8; form B's own word FAILS
theorem beside : lfl formB (-1) (-1) 1 = 8 ∧ formB = -1 := by decide
