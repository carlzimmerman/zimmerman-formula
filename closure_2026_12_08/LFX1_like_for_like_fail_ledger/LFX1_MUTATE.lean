-- LFX1_MUTATE: one word flipped (LCDM G10d PASSES -> FAILS); must fail to compile.
-- LFX1: from the printed per-row words to the like-for-like words and the FORM B ONLY count.
-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.
-- Side word codes: 1 = PASSES, -1 = FAILS, 0 = NOT DECIDED, 9 = no rival computation (derivation gate).
-- Ledger codes: 1 SHARED FAIL, 2 FORM B ONLY, 3 LCDM ONLY, 4 BOTH PASS, 5 SHARED NOT DECIDED,
--               6 ONE SIDE NOT DECIDED, 7 NO RIVAL ANALOGUE.
def ledger (b l : Int) : Nat :=
  if l = 9 then 7
  else if b = -1 ∧ l = -1 then 1
  else if b = -1 ∧ l = 1 then 2
  else if b = 1 ∧ l = -1 then 3
  else if b = 1 ∧ l = 1 then 4
  else if b = 0 ∧ l = 0 then 5
  else 6
-- rows in order G0b, G2, G10b, G10c, G10d, G11a, G13a, G15, G16
-- form B GRADED words (canonical, alt) and LCDM's primary word (lfx1_*.out, LCG1, LCU1, PSR1)
def bCanG : List Int := [-1, -1, -1, -1, -1, -1, -1, 0, -1]
def bAltG : List Int := [-1, -1,  1, -1, -1, -1, -1, 0, -1]
-- form B by decision (12-08a: G10b canonical and G10d NOT DECIDED; 12-07n: G16 NOT DECIDED)
def bCanD : List Int := [-1, -1,  0, -1,  0, -1, -1, 0,  0]
def bAltD : List Int := [-1, -1,  1, -1,  0, -1, -1, 0,  0]
-- LCDM: G0b none; G2 Newton FAILS; G10b PASSES (FRAGILE); G10c FAILS; G10d PASSES (FRAGILE); G11a FAILS;
-- G13a PASSES (FRAGILE); G15 NOT DECIDED; G16 no standalone frozen grade (NOT DECIDED)
def lcdm  : List Int := [9, -1, 1, -1, -1, -1, 1, 0, 0]  -- MUTANT: G10d LCDM flipped to FAILS
def words (b : List Int) : List Nat := (b.zip lcdm).map (fun p => ledger p.1 p.2)
def count (k : Nat) (w : List Nat) : Nat := (w.filter (fun x => x == k)).length
theorem graded_words :
  words bCanG = [7, 1, 2, 1, 2, 1, 2, 5, 6] ∧ words bAltG = [7, 1, 4, 1, 2, 1, 2, 5, 6] := by decide
theorem decision_words :
  words bCanD = [7, 1, 6, 1, 6, 1, 2, 5, 5] ∧ words bAltD = [7, 1, 4, 1, 6, 1, 2, 5, 5] := by decide
theorem formB_only_counts :
  count 2 (words bCanG) = 3 ∧ count 2 (words bAltG) = 2 ∧
  count 2 (words bCanD) = 1 ∧ count 2 (words bAltD) = 1 := by decide
theorem shared_fail_counts :
  count 1 (words bCanG) = 3 ∧ count 1 (words bAltG) = 3 ∧ count 3 (words bCanG) = 0 ∧ count 3 (words bAltG) = 0 := by decide
