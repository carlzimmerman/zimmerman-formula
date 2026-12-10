-- KMS1 bookkeeping, written by kms1_lean.py from kms1.json. Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.
-- Lean checks rows -> tallies and the words' conditions against form B's tally under the same outcome, not the physics.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def tup (l : List Nat) : Nat × Nat × Nat × Nat := (count 0 l, count 1 l, count 2 l, count 3 l)
def better (t f : Nat × Nat × Nat × Nat) : Bool := t.1 > f.1 && t.2.1 ≤ f.2.1
def formB_canonical_B : Nat × Nat × Nat × Nat := (10, 5, 2, 0)
def row_R_TH_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TH_canonical_B : tup row_R_TH_canonical_B = (10, 5, 2, 0) := by decide
def row_P_TH_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TH_canonical_B : tup row_P_TH_canonical_B = (10, 5, 2, 0) := by decide
def row_R_TC_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TC_canonical_B : tup row_R_TC_canonical_B = (10, 5, 2, 0) := by decide
def row_P_TC_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TC_canonical_B : tup row_P_TC_canonical_B = (10, 5, 2, 0) := by decide
def row_R_TL_canonical_B : List Nat := [1, 1, 1, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TL_canonical_B : tup row_R_TL_canonical_B = (6, 9, 2, 0) := by decide
def row_P_TL_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TL_canonical_B : tup row_P_TL_canonical_B = (10, 5, 2, 0) := by decide
def row_R_TD_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TD_canonical_B : tup row_R_TD_canonical_B = (9, 6, 2, 0) := by decide
def row_P_TD_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TD_canonical_B : tup row_P_TD_canonical_B = (10, 5, 2, 0) := by decide
def row_R_TK0_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TK0_canonical_B : tup row_R_TK0_canonical_B = (10, 5, 2, 0) := by decide
def row_P_TK0_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TK0_canonical_B : tup row_P_TK0_canonical_B = (10, 5, 2, 0) := by decide
def row_R_TK9_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TK9_canonical_B : tup row_R_TK9_canonical_B = (10, 5, 2, 0) := by decide
def row_P_TK9_canonical_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TK9_canonical_B : tup row_P_TK9_canonical_B = (10, 5, 2, 0) := by decide
def tallies_canonical_B : List (Nat × Nat × Nat × Nat) := [tup row_R_TH_canonical_B, tup row_P_TH_canonical_B, tup row_R_TC_canonical_B, tup row_P_TC_canonical_B, tup row_R_TL_canonical_B, tup row_P_TL_canonical_B, tup row_R_TD_canonical_B, tup row_P_TD_canonical_B, tup row_R_TK0_canonical_B, tup row_P_TK0_canonical_B, tup row_R_TK9_canonical_B, tup row_P_TK9_canonical_B]
theorem word_canonical_B_nobeat : (tallies_canonical_B.all (fun t => !better t formB_canonical_B)) = true := by decide
theorem word_canonical_B_tie : (tallies_canonical_B.any (fun t => t == formB_canonical_B)) = true := by decide
def formB_canonical_N : Nat × Nat × Nat × Nat := (11, 4, 2, 0)
def row_R_TH_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TH_canonical_N : tup row_R_TH_canonical_N = (11, 4, 2, 0) := by decide
def row_P_TH_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TH_canonical_N : tup row_P_TH_canonical_N = (11, 4, 2, 0) := by decide
def row_R_TC_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TC_canonical_N : tup row_R_TC_canonical_N = (11, 4, 2, 0) := by decide
def row_P_TC_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TC_canonical_N : tup row_P_TC_canonical_N = (11, 4, 2, 0) := by decide
def row_R_TL_canonical_N : List Nat := [1, 1, 1, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TL_canonical_N : tup row_R_TL_canonical_N = (6, 9, 2, 0) := by decide
def row_P_TL_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TL_canonical_N : tup row_P_TL_canonical_N = (11, 4, 2, 0) := by decide
def row_R_TD_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TD_canonical_N : tup row_R_TD_canonical_N = (10, 5, 2, 0) := by decide
def row_P_TD_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TD_canonical_N : tup row_P_TD_canonical_N = (11, 4, 2, 0) := by decide
def row_R_TK0_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TK0_canonical_N : tup row_R_TK0_canonical_N = (11, 4, 2, 0) := by decide
def row_P_TK0_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TK0_canonical_N : tup row_P_TK0_canonical_N = (11, 4, 2, 0) := by decide
def row_R_TK9_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TK9_canonical_N : tup row_R_TK9_canonical_N = (11, 4, 2, 0) := by decide
def row_P_TK9_canonical_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TK9_canonical_N : tup row_P_TK9_canonical_N = (11, 4, 2, 0) := by decide
def tallies_canonical_N : List (Nat × Nat × Nat × Nat) := [tup row_R_TH_canonical_N, tup row_P_TH_canonical_N, tup row_R_TC_canonical_N, tup row_P_TC_canonical_N, tup row_R_TL_canonical_N, tup row_P_TL_canonical_N, tup row_R_TD_canonical_N, tup row_P_TD_canonical_N, tup row_R_TK0_canonical_N, tup row_P_TK0_canonical_N, tup row_R_TK9_canonical_N, tup row_P_TK9_canonical_N]
theorem word_canonical_N_nobeat : (tallies_canonical_N.all (fun t => !better t formB_canonical_N)) = true := by decide
theorem word_canonical_N_tie : (tallies_canonical_N.any (fun t => t == formB_canonical_N)) = true := by decide
def formB_alt_B : Nat × Nat × Nat × Nat := (10, 5, 2, 0)
def row_R_TH_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TH_alt_B : tup row_R_TH_alt_B = (10, 5, 2, 0) := by decide
def row_P_TH_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TH_alt_B : tup row_P_TH_alt_B = (10, 5, 2, 0) := by decide
def row_R_TC_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TC_alt_B : tup row_R_TC_alt_B = (10, 5, 2, 0) := by decide
def row_P_TC_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TC_alt_B : tup row_P_TC_alt_B = (10, 5, 2, 0) := by decide
def row_R_TL_alt_B : List Nat := [1, 1, 1, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TL_alt_B : tup row_R_TL_alt_B = (6, 9, 2, 0) := by decide
def row_P_TL_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TL_alt_B : tup row_P_TL_alt_B = (10, 5, 2, 0) := by decide
def row_R_TD_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TD_alt_B : tup row_R_TD_alt_B = (9, 6, 2, 0) := by decide
def row_P_TD_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TD_alt_B : tup row_P_TD_alt_B = (10, 5, 2, 0) := by decide
def row_R_TK0_alt_B : List Nat := [1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TK0_alt_B : tup row_R_TK0_alt_B = (9, 6, 2, 0) := by decide
def row_P_TK0_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TK0_alt_B : tup row_P_TK0_alt_B = (10, 5, 2, 0) := by decide
def row_R_TK9_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TK9_alt_B : tup row_R_TK9_alt_B = (10, 5, 2, 0) := by decide
def row_P_TK9_alt_B : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TK9_alt_B : tup row_P_TK9_alt_B = (10, 5, 2, 0) := by decide
def tallies_alt_B : List (Nat × Nat × Nat × Nat) := [tup row_R_TH_alt_B, tup row_P_TH_alt_B, tup row_R_TC_alt_B, tup row_P_TC_alt_B, tup row_R_TL_alt_B, tup row_P_TL_alt_B, tup row_R_TD_alt_B, tup row_P_TD_alt_B, tup row_R_TK0_alt_B, tup row_P_TK0_alt_B, tup row_R_TK9_alt_B, tup row_P_TK9_alt_B]
theorem word_alt_B_nobeat : (tallies_alt_B.all (fun t => !better t formB_alt_B)) = true := by decide
theorem word_alt_B_tie : (tallies_alt_B.any (fun t => t == formB_alt_B)) = true := by decide
def formB_alt_N : Nat × Nat × Nat × Nat := (11, 4, 2, 0)
def row_R_TH_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TH_alt_N : tup row_R_TH_alt_N = (11, 4, 2, 0) := by decide
def row_P_TH_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TH_alt_N : tup row_P_TH_alt_N = (11, 4, 2, 0) := by decide
def row_R_TC_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TC_alt_N : tup row_R_TC_alt_N = (11, 4, 2, 0) := by decide
def row_P_TC_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TC_alt_N : tup row_P_TC_alt_N = (11, 4, 2, 0) := by decide
def row_R_TL_alt_N : List Nat := [1, 1, 1, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TL_alt_N : tup row_R_TL_alt_N = (6, 9, 2, 0) := by decide
def row_P_TL_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TL_alt_N : tup row_P_TL_alt_N = (11, 4, 2, 0) := by decide
def row_R_TD_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TD_alt_N : tup row_R_TD_alt_N = (10, 5, 2, 0) := by decide
def row_P_TD_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TD_alt_N : tup row_P_TD_alt_N = (11, 4, 2, 0) := by decide
def row_R_TK0_alt_N : List Nat := [1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TK0_alt_N : tup row_R_TK0_alt_N = (10, 5, 2, 0) := by decide
def row_P_TK0_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TK0_alt_N : tup row_P_TK0_alt_N = (11, 4, 2, 0) := by decide
def row_R_TK9_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_R_TK9_alt_N : tup row_R_TK9_alt_N = (11, 4, 2, 0) := by decide
def row_P_TK9_alt_N : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
theorem tally_P_TK9_alt_N : tup row_P_TK9_alt_N = (11, 4, 2, 0) := by decide
def tallies_alt_N : List (Nat × Nat × Nat × Nat) := [tup row_R_TH_alt_N, tup row_P_TH_alt_N, tup row_R_TC_alt_N, tup row_P_TC_alt_N, tup row_R_TL_alt_N, tup row_P_TL_alt_N, tup row_R_TD_alt_N, tup row_P_TD_alt_N, tup row_R_TK0_alt_N, tup row_P_TK0_alt_N, tup row_R_TK9_alt_N, tup row_P_TK9_alt_N]
theorem word_alt_N_nobeat : (tallies_alt_N.all (fun t => !better t formB_alt_N)) = true := by decide
theorem word_alt_N_tie : (tallies_alt_N.any (fun t => t == formB_alt_N)) = true := by decide
