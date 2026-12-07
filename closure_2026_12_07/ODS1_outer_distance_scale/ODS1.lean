/- ODS1 word rules as applied (criteria 4, 5, 6). Units 1e-4 (f, sigma_f, Delta); n is a star count.
   Literals rounded from ods1_stage1.json, ods1_twins.json, ods1_stage2.json by ods1_lean.py, which checks
   that every word from the rounded integers equals the word in the JSON. decide only. Adopts nothing. -/
namespace ODS1

inductive ZW where | within | long | short | unresolved | notEval deriving DecidableEq, Repr
inductive LW where | holds | long | short | mixed | unresolved | notEval deriving DecidableEq, Repr

def iabs (x : Int) : Int := if x < 0 then -x else x

/-- criteria 4: the zone word; the bracket is 200 (2 %), the star floor 50. -/
def zoneWord (n : Nat) (f s : Int) : ZW :=
  if n < 50 then .notEval
  else if iabs f + 2 * s ≤ 200 then .within
  else if f - 2 * s > 200 then .long
  else if f + 2 * s < -200 then .short
  else .unresolved

def hasW (w : ZW) (l : List ZW) : Bool := l.any (fun x => decide (x = w))

/-- criteria 4: the lane word from Z1, Z2, Z3 (Z3 counted only with >= 50 stars). -/
def laneWord (z1 z2 z3 : ZW) : LW :=
  if z1 = .notEval ∨ z2 = .notEval then .notEval
  else
    let use := [z1, z2] ++ (if z3 = .notEval then [] else [z3])
    if hasW .long use && hasW .short use then .mixed
    else if hasW .long use then .long
    else if hasW .short use then .short
    else if use.all (fun x => decide (x = .within)) then .holds
    else .unresolved

-- stage 1, four error models (K1 primary; K0, E1, E2 brackets)
-- K1_Z0: reference zone, no word in the lane
theorem K1_Z0 : zoneWord 513556 (207 : Int) (1 : Int) = .long := by decide
theorem K1_Z1 : zoneWord 48952 (-49 : Int) (17 : Int) = .within := by decide
theorem K1_Z2 : zoneWord 4797 (633 : Int) (61 : Int) = .long := by decide
theorem K1_Z3 : zoneWord 125 (996 : Int) (813 : Int) = .unresolved := by decide
-- K0_Z0: reference zone, no word in the lane
theorem K0_Z0 : zoneWord 514725 (191 : Int) (1 : Int) = .within := by decide
theorem K0_Z1 : zoneWord 50541 (-89 : Int) (16 : Int) = .within := by decide
theorem K0_Z2 : zoneWord 5162 (302 : Int) (62 : Int) = .unresolved := by decide
theorem K0_Z3 : zoneWord 135 (127 : Int) (542 : Int) = .unresolved := by decide
-- E1_Z0: reference zone, no word in the lane
theorem E1_Z0 : zoneWord 512416 (178 : Int) (1 : Int) = .within := by decide
theorem E1_Z1 : zoneWord 48348 (152 : Int) (16 : Int) = .within := by decide
theorem E1_Z2 : zoneWord 4791 (824 : Int) (61 : Int) = .long := by decide
theorem E1_Z3 : zoneWord 128 (1967 : Int) (803 : Int) = .long := by decide
-- E2_Z0: reference zone, no word in the lane
theorem E2_Z0 : zoneWord 516190 (246 : Int) (1 : Int) = .long := by decide
theorem E2_Z1 : zoneWord 47193 (-203 : Int) (15 : Int) = .unresolved := by decide
theorem E2_Z2 : zoneWord 3987 (589 : Int) (58 : Int) = .long := by decide
theorem E2_Z3 : zoneWord 89 (-273 : Int) (612 : Int) = .unresolved := by decide

theorem K1_lane : laneWord (zoneWord 48952 (-49 : Int) (17 : Int)) (zoneWord 4797 (633 : Int) (61 : Int)) (zoneWord 125 (996 : Int) (813 : Int)) = .long := by decide
theorem K0_lane : laneWord (zoneWord 50541 (-89 : Int) (16 : Int)) (zoneWord 5162 (302 : Int) (62 : Int)) (zoneWord 135 (127 : Int) (542 : Int)) = .unresolved := by decide
theorem E1_lane : laneWord (zoneWord 48348 (152 : Int) (16 : Int)) (zoneWord 4791 (824 : Int) (61 : Int)) (zoneWord 128 (1967 : Int) (803 : Int)) = .long := by decide
theorem E2_lane : laneWord (zoneWord 47193 (-203 : Int) (15 : Int)) (zoneWord 3987 (589 : Int) (58 : Int)) (zoneWord 89 (-273 : Int) (612 : Int)) = .long := by decide
-- FRAGILE: the K0 bracket gives a different lane word from the primary K1
theorem fragile_K0 : laneWord (zoneWord 50541 (-89 : Int) (16 : Int)) (zoneWord 5162 (302 : Int) (62 : Int)) (zoneWord 135 (127 : Int) (542 : Int)) ≠ laneWord (zoneWord 48952 (-49 : Int) (17 : Int)) (zoneWord 4797 (633 : Int) (61 : Int)) (zoneWord 125 (996 : Int) (813 : Int)) := by decide

-- twins (criteria 5)
theorem Tnull_Z0 : iabs (0 : Int) ≤ 2 * (0 : Int) + 20 := by decide
theorem Tnull_Z1 : iabs (9 : Int) ≤ 2 * (6 : Int) + 20 := by decide
theorem Tnull_Z2 : iabs (-8 : Int) ≤ 2 * (45 : Int) + 20 := by decide
theorem Tnull_Z3 : iabs (17 : Int) ≤ 2 * (337 : Int) + 20 := by decide
theorem Tinject_Z2 : zoneWord 6014 (1017 : Int) (43 : Int) = .long ∧ 700 ≤ (1017 : Int) ∧ (1017 : Int) ≤ 1300 := by decide
theorem MUTATE_Z1_no_bite : zoneWord 45810 (64 : Int) (6 : Int) ≠ .long ∧ zoneWord 45810 (64 : Int) (6 : Int) ≠ .short := by decide
theorem MUTATE_Z2_no_bite : zoneWord 4551 (252 : Int) (48 : Int) ≠ .long ∧ zoneWord 4551 (252 : Int) (48 : Int) ≠ .short := by decide
-- so the twins are NOT ALL PASS and the lane word is NO VERDICT (TWIN), as computed above

-- stage 2, POST HOC information: LFL1 needs |Delta| >= 9 (90000) for a word
theorem stage2_canonical_level : iabs (-200 : Int) < 90000 := by decide
theorem stage2_alt_level : iabs (17000 : Int) < 90000 := by decide
end ODS1
