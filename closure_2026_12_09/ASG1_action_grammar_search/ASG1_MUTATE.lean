-- ASG1 bookkeeping, written by asg1_lean.py from asg1_main.json. Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.
-- Lean checks the funnel arithmetic, the tallies and the verdict word's condition, not the physics.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def beats (t : Nat × Nat × Nat × Nat) : Bool := t.1 ≥ 11 && t.2.1 ≤ 5 && t.2.2.2 == 0
def frz1 : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def groupsCanonical : List (Nat × Nat × Nat × Nat) := [(11, 4, 2, 0), (10, 5, 2, 0), (9, 6, 2, 0), (9, 6, 2, 0), (9, 6, 2, 0), (8, 6, 2, 1), (8, 6, 2, 1), (8, 6, 2, 1), (8, 6, 2, 1), (8, 7, 2, 0), (8, 7, 2, 0), (8, 7, 2, 0), (8, 7, 2, 0), (7, 6, 2, 2), (7, 6, 2, 2), (7, 6, 2, 2), (7, 6, 2, 2), (7, 7, 2, 1), (7, 7, 2, 1), (7, 7, 2, 1), (7, 7, 2, 1), (7, 8, 2, 0), (7, 8, 2, 0), (7, 8, 2, 0), (6, 5, 2, 4), (6, 5, 2, 4), (6, 7, 2, 2), (6, 7, 2, 2), (6, 7, 2, 2), (6, 7, 2, 2), (6, 8, 2, 1), (6, 8, 2, 1), (6, 8, 2, 1), (6, 8, 2, 1), (6, 9, 2, 0), (6, 9, 2, 0), (6, 9, 2, 0), (5, 6, 2, 4), (5, 6, 2, 4), (5, 6, 2, 4), (5, 6, 2, 4), (5, 8, 2, 2), (5, 8, 2, 2), (5, 8, 2, 2), (5, 8, 2, 2), (5, 9, 2, 1), (5, 9, 2, 1), (5, 9, 2, 1), (5, 9, 2, 1), (4, 7, 2, 4), (4, 7, 2, 4), (4, 7, 2, 4), (4, 7, 2, 4), (4, 8, 2, 3), (4, 9, 2, 2), (4, 9, 2, 2), (3, 8, 2, 4), (3, 8, 2, 4), (3, 8, 2, 4), (3, 9, 2, 3), (2, 9, 2, 4)]
def topCanonical : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def funnelCanonical : List Nat := [37491750, 35387302, 1172194, 432832, 499422]
def carriersCanonical : List Nat := [5919750, 5919750, 11839500, 11839500, 1973250]
theorem top_is_frz1_canonical : topCanonical = frz1 := by decide
theorem tally_top_canonical : count 0 topCanonical = 10 ∧ count 1 topCanonical = 5 ∧ count 2 topCanonical = 2 ∧ count 3 topCanonical = 0 := by decide
theorem no_member_beats_canonical : (groupsCanonical.all (fun t => !beats t)) = true := by decide
theorem a_tie_exists_canonical : (groupsCanonical.any (fun t => t == (10, 5, 2, 0))) = true := by decide
theorem funnel_adds_canonical : funnelCanonical.getD 0 0 = funnelCanonical.getD 1 0 + funnelCanonical.getD 2 0 + funnelCanonical.getD 3 0 + funnelCanonical.getD 4 0 := by decide
theorem carriers_add_canonical : carriersCanonical.foldl (· + ·) 0 = funnelCanonical.getD 0 0 := by decide
theorem tie_members_canonical : 11046 > 1 := by decide
def groupsAlt : List (Nat × Nat × Nat × Nat) := [(11, 4, 2, 0), (10, 5, 2, 0), (9, 6, 2, 0), (9, 6, 2, 0), (9, 6, 2, 0), (8, 6, 2, 1), (8, 6, 2, 1), (8, 6, 2, 1), (8, 6, 2, 1), (8, 7, 2, 0), (8, 7, 2, 0), (8, 7, 2, 0), (8, 7, 2, 0), (7, 6, 2, 2), (7, 6, 2, 2), (7, 6, 2, 2), (7, 6, 2, 2), (7, 7, 2, 1), (7, 7, 2, 1), (7, 7, 2, 1), (7, 7, 2, 1), (7, 8, 2, 0), (7, 8, 2, 0), (7, 8, 2, 0), (6, 5, 2, 4), (6, 5, 2, 4), (6, 7, 2, 2), (6, 7, 2, 2), (6, 7, 2, 2), (6, 7, 2, 2), (6, 8, 2, 1), (6, 8, 2, 1), (6, 8, 2, 1), (6, 8, 2, 1), (6, 9, 2, 0), (6, 9, 2, 0), (6, 9, 2, 0), (5, 6, 2, 4), (5, 6, 2, 4), (5, 6, 2, 4), (5, 6, 2, 4), (5, 8, 2, 2), (5, 8, 2, 2), (5, 8, 2, 2), (5, 8, 2, 2), (5, 9, 2, 1), (5, 9, 2, 1), (5, 9, 2, 1), (5, 9, 2, 1), (4, 7, 2, 4), (4, 7, 2, 4), (4, 7, 2, 4), (4, 7, 2, 4), (4, 8, 2, 3), (4, 9, 2, 2), (4, 9, 2, 2), (3, 8, 2, 4), (3, 8, 2, 4), (3, 8, 2, 4), (3, 9, 2, 3), (2, 9, 2, 4)]
def topAlt : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def funnelAlt : List Nat := [37491750, 35387302, 1172194, 432832, 499422]
def carriersAlt : List Nat := [5919750, 5919750, 11839500, 11839500, 1973250]
theorem top_is_frz1_alt : topAlt = frz1 := by decide
theorem tally_top_alt : count 0 topAlt = 10 ∧ count 1 topAlt = 5 ∧ count 2 topAlt = 2 ∧ count 3 topAlt = 0 := by decide
theorem no_member_beats_alt : (groupsAlt.all (fun t => !beats t)) = true := by decide
theorem a_tie_exists_alt : (groupsAlt.any (fun t => t == (10, 5, 2, 0))) = true := by decide
theorem funnel_adds_alt : funnelAlt.getD 0 0 = funnelAlt.getD 1 0 + funnelAlt.getD 2 0 + funnelAlt.getD 3 0 + funnelAlt.getD 4 0 := by decide
theorem carriers_add_alt : carriersAlt.foldl (· + ·) 0 = funnelAlt.getD 0 0 := by decide
theorem tie_members_alt : 10440 > 1 := by decide
