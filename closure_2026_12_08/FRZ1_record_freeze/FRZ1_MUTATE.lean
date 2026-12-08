-- FRZ1 MUTATE (one word flipped: G16 canonical NOT DECIDED -> PASSES; must fail). FRZ1: the seventeen gate rows of form B by decision, as read at the freeze pin (origin/main 15b1412480,
-- 2026-12-08 about 02:51 UTC), and the tally by decision. Word codes: 1 = PASSES, -1 = FAILS, 0 = NOT DECIDED.
-- Words are copied from the sources named in FREEZE.md (ARA3 TABLE.md as frozen; decisions 2026-12-04 (G8),
-- 2026-12-07n (G16), 2026-12-08a (G10b canonical, G10d)). This file certifies only the step from the copied words
-- to the parent words and the counts; it does not check a number, the physics, the data or the code.
-- kappa = 1/2 and 5.41 FITTED. Footings never pooled: each footing is counted on its own.

-- the parent rule (as ARA3 TABLE.md and G10bd.lean use it): FAILS if any sub-row FAILS; PASSES if all PASS;
-- otherwise NOT DECIDED
def parent (subs : List Int) : Int :=
  if subs.any (fun x => decide (x = -1)) then -1
  else if subs.all (fun x => decide (x = 1)) then 1 else 0

-- sub-rows, per footing (canonical, alt)
-- G0: G0a the law's action PASSES; G0b rules 5 and 6 FAILS (JCL1)
def g0Can : Int := parent [1, -1]
def g0Alt : Int := parent [1, -1]
-- G8 by decision 2026-12-04: G8a PASSES, G8b PASSES (with limits), G8c PASSES by criterion B (light cone FAILS beside)
def g8Can : Int := parent [1, 1, 1]
def g8Alt : Int := parent [1, 1, 1]
-- G10 by decision 2026-12-08a: G10a PASSES; G10b canonical NOT DECIDED (RED TEAM), alt PASSES; G10c FAILS;
-- G10d NOT DECIDED (RED TEAM) on both footings
def g10Can : Int := parent [1, 0, -1, 0]
def g10Alt : Int := parent [1, 1, -1, 0]
-- G11: G11a FAILS (FBR1, with rule 6 at P9); G11b NOT DECIDED; G11c PASSES
def g11Can : Int := parent [-1, 0, 1]
def g11Alt : Int := parent [-1, 0, 1]
-- G13: G13a FAILS (ZN4, RTG13); G13b, G13c, G13d NOT DECIDED
def g13Can : Int := parent [-1, 0, 0, 0]
def g13Alt : Int := parent [-1, 0, 0, 0]

-- the seventeen rows in order G0, G1, ..., G16 (G16 by decision 2026-12-07n)
def rowsCan : List Int :=
  [g0Can, 1, -1, 1, 1, 1, 1, 1, g8Can, 1, g10Can, g11Can, 1, g13Can, 1, 0, 1]
def rowsAlt : List Int :=
  [g0Alt, 1, -1, 1, 1, 1, 1, 1, g8Alt, 1, g10Alt, g11Alt, 1, g13Alt, 1, 0, 0]

def count (w : Int) (rs : List Int) : Nat := (rs.filter (fun x => decide (x = w))).length
def tally (rs : List Int) : Nat × Nat × Nat := (count 1 rs, count (-1) rs, count 0 rs)

theorem seventeen_rows : rowsCan.length = 17 ∧ rowsAlt.length = 17 := by decide
theorem g0_fails : g0Can = -1 ∧ g0Alt = -1 := by decide
theorem g8_passes : g8Can = 1 ∧ g8Alt = 1 := by decide
theorem g10_fails_through_g10c : g10Can = -1 ∧ g10Alt = -1 := by decide
theorem g11_fails : g11Can = -1 ∧ g11Alt = -1 := by decide
theorem g13_fails : g13Can = -1 ∧ g13Alt = -1 := by decide
-- the same seventeen words on both footings
theorem footings_agree_on_row_words : rowsCan = rowsAlt := by decide
-- the tally by decision: 10 PASSES / 5 FAILS / 2 NOT DECIDED, on each footing
theorem tally_canonical : tally rowsCan = (10, 5, 2) := by decide
theorem tally_alt : tally rowsAlt = (10, 5, 2) := by decide
-- which rows: FAILS are G0, G2, G10, G11, G13; NOT DECIDED are G15, G16 (indices 0-based = gate number)
def idx (w : Int) (rs : List Int) : List Nat :=
  ((List.range rs.length).zip rs).filterMap (fun p => if p.2 = w then some p.1 else none)
theorem fails_are : idx (-1) rowsCan = [0, 2, 10, 11, 13] := by decide
theorem not_decided_are : idx 0 rowsCan = [15, 16] := by decide
theorem passes_are : idx 1 rowsCan = [1, 3, 4, 5, 6, 7, 8, 9, 12, 14] := by decide
