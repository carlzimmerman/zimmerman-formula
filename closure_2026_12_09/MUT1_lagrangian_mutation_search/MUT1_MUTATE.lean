-- MUT1 bookkeeping, written by mut1_lean.py from mut1_main.json. Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.
-- Lean checks the funnel arithmetic, the tallies and the word's condition, not the physics.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def beats (t : Nat × Nat × Nat × Nat) : Bool := t.1 ≥ 11 && t.2.1 ≤ 5 && t.2.2.2 == 0
def full17 (t : Nat × Nat × Nat × Nat) : Bool := t == (17, 0, 0, 0)
def tup (l : List Nat) : Nat × Nat × Nat × Nat := (count 0 l, count 1 l, count 2 l, count 3 l)
def talliesCanonical : List (Nat × Nat × Nat × Nat) := [(17, 0, 0, 0), (11, 4, 2, 0), (10, 5, 2, 0), (10, 4, 1, 2), (10, 3, 2, 2), (9, 6, 2, 0), (9, 5, 2, 1), (9, 5, 1, 2), (9, 4, 2, 2), (8, 7, 2, 0), (8, 6, 2, 1), (8, 6, 1, 2), (8, 5, 2, 2), (8, 4, 1, 4), (7, 8, 2, 0), (7, 7, 2, 1), (7, 7, 1, 2), (7, 6, 2, 2), (7, 6, 1, 3), (7, 5, 1, 4), (7, 4, 2, 4), (6, 9, 2, 0), (6, 8, 2, 1), (6, 7, 2, 2), (6, 7, 1, 3), (6, 6, 1, 4), (6, 5, 2, 4), (6, 4, 1, 6), (5, 9, 2, 1), (5, 8, 2, 2), (5, 6, 2, 4), (4, 8, 2, 3), (4, 7, 2, 4), (4, 6, 1, 6), (3, 7, 1, 6)]
def bestCanonical : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def funnelCanonical : List Nat := [18892, 3848, 2883, 400, 191, 11570]
def nullCanonical : List Nat := [18892, 15770, 2100, 418, 146, 458]
theorem best_tally_canonical : tup bestCanonical = (11, 4, 2, 0) := by decide
theorem best_in_list_canonical : (talliesCanonical.any (fun t => t == tup bestCanonical)) = true := by decide
theorem funnel_adds_canonical : funnelCanonical.getD 0 0 = funnelCanonical.getD 1 0 + funnelCanonical.getD 2 0 + funnelCanonical.getD 3 0 + funnelCanonical.getD 4 0 + funnelCanonical.getD 5 0 := by decide
theorem null_adds_canonical : nullCanonical.getD 0 0 = nullCanonical.getD 1 0 + nullCanonical.getD 2 0 + nullCanonical.getD 3 0 + nullCanonical.getD 4 0 + nullCanonical.getD 5 0 := by decide
theorem no_full_card_canonical : (talliesCanonical.all (fun t => !full17 t)) = true := by decide
theorem a_member_beats_canonical : (talliesCanonical.any (fun t => beats t)) = true := by decide
theorem planted_breaks_canonical : (talliesCanonical.all (fun t => t.1 ≤ 16)) = true := by decide
def talliesAlt : List (Nat × Nat × Nat × Nat) := [(17, 0, 0, 0), (11, 4, 2, 0), (10, 5, 2, 0), (10, 4, 1, 2), (9, 6, 2, 0), (9, 5, 2, 1), (9, 5, 1, 2), (9, 4, 2, 2), (8, 7, 2, 0), (8, 6, 2, 1), (8, 6, 1, 2), (8, 5, 2, 2), (8, 4, 1, 4), (7, 8, 2, 0), (7, 7, 2, 1), (7, 7, 1, 2), (7, 6, 2, 2), (7, 6, 1, 3), (7, 5, 1, 4), (7, 4, 2, 4), (6, 9, 2, 0), (6, 8, 2, 1), (6, 8, 1, 2), (6, 7, 2, 2), (6, 7, 1, 3), (6, 6, 1, 4), (6, 5, 2, 4), (6, 4, 1, 6), (5, 9, 2, 1), (5, 6, 2, 4), (5, 5, 1, 6), (4, 9, 2, 2), (4, 8, 2, 3), (4, 7, 2, 4), (3, 8, 2, 4), (3, 7, 1, 6)]
def bestAlt : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def funnelAlt : List Nat := [18367, 3864, 3097, 323, 176, 10907]
def nullAlt : List Nat := [18367, 15474, 1970, 401, 134, 388]
theorem best_tally_alt : tup bestAlt = (11, 4, 2, 0) := by decide
theorem best_in_list_alt : (talliesAlt.any (fun t => t == tup bestAlt)) = true := by decide
theorem funnel_adds_alt : funnelAlt.getD 0 0 = funnelAlt.getD 1 0 + funnelAlt.getD 2 0 + funnelAlt.getD 3 0 + funnelAlt.getD 4 0 + funnelAlt.getD 5 0 := by decide
theorem null_adds_alt : nullAlt.getD 0 0 = nullAlt.getD 1 0 + nullAlt.getD 2 0 + nullAlt.getD 3 0 + nullAlt.getD 4 0 + nullAlt.getD 5 0 := by decide
theorem no_full_card_alt : (talliesAlt.all (fun t => !full17 t)) = true := by decide
theorem a_member_beats_alt : (talliesAlt.any (fun t => beats t)) = true := by decide
theorem planted_breaks_alt : (talliesAlt.all (fun t => t.1 ≤ 16)) = true := by decide
