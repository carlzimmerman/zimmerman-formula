-- LAW2 bookkeeping, written by law2_result.py from law2_rule0.json and law2_main.json. Lean checks the bookkeeping, not the numbers.
-- Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED / NOT IN THE RECORD.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def separates (cs : List Bool) : Bool := cs.all id
def beats (t r : Nat × Nat × Nat × Nat) : Bool := t.1 > r.1 && t.2.1 ≤ r.2.1
def condsCanonical : List (List Bool) := [[false, false, true, false, false], [false, false, true, false, false], [false, false, true, false, false], [false, false, true, false, false], [false, false, true, false, false], [true, false, true, true, true], [true, false, true, false, true], [false, false, true, false, false], [false, false, true, false, false]]
theorem no_single_variable_separates_canonical : (condsCanonical.all (fun cs => !separates cs)) = true := by decide
def pairActionCanonical : List Bool := [false]   -- the one separating pair (V4 x V7) is not an action variable (D2)
theorem open_families_zero_canonical : (pairActionCanonical.filter id).length = 0 := by decide
def formBCanonical : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def MUT1_seedCanonical : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def LAW1_bestCanonical : List Nat := [1, 0, 0, 0, 0, 0, 0, 3, 3, 0, 3, 1, 3, 1, 3, 2, 3]
def LCDMCanonical : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 0, 1, 0, 2, 3]
theorem formB_10_5_2_canonical : (count 0 formBCanonical, count 1 formBCanonical, count 2 formBCanonical) = (10, 5, 2) := by decide
theorem seed_11_4_2_canonical : (count 0 MUT1_seedCanonical, count 1 MUT1_seedCanonical, count 2 MUT1_seedCanonical) = (11, 4, 2) := by decide
theorem lcdm_7_5_1_canonical : (count 0 LCDMCanonical, count 1 LCDMCanonical, count 2 LCDMCanonical, count 3 LCDMCanonical) = (7, 5, 1, 4) := by decide
theorem law1_best_no_beat_canonical : beats (count 0 LAW1_bestCanonical, count 1 LAW1_bestCanonical, 0, 0) (10, 5, 2, 0) = false := by decide
def condsAlt : List (List Bool) := [[false, false, true, false, false], [false, false, true, false, false], [false, false, true, false, false], [false, false, true, false, false], [false, false, true, false, false], [true, false, true, true, true], [true, false, true, false, true], [false, false, true, false, false], [false, false, true, false, false]]
theorem no_single_variable_separates_alt : (condsAlt.all (fun cs => !separates cs)) = true := by decide
def pairActionAlt : List Bool := [false]   -- the one separating pair (V4 x V7) is not an action variable (D2)
theorem open_families_zero_alt : (pairActionAlt.filter id).length = 0 := by decide
def formBAlt : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def MUT1_seedAlt : List Nat := [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def LAW1_bestAlt : List Nat := [1, 0, 0, 0, 0, 0, 0, 3, 3, 0, 3, 1, 3, 1, 3, 2, 3]
def LCDMAlt : List Nat := [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 0, 1, 0, 2, 3]
theorem formB_10_5_2_alt : (count 0 formBAlt, count 1 formBAlt, count 2 formBAlt) = (10, 5, 2) := by decide
theorem seed_11_4_2_alt : (count 0 MUT1_seedAlt, count 1 MUT1_seedAlt, count 2 MUT1_seedAlt) = (11, 4, 2) := by decide
theorem lcdm_7_5_1_alt : (count 0 LCDMAlt, count 1 LCDMAlt, count 2 LCDMAlt, count 3 LCDMAlt) = (7, 5, 1, 4) := by decide
theorem law1_best_no_beat_alt : beats (count 0 LAW1_bestAlt, count 1 LAW1_bestAlt, 0, 0) (10, 5, 2, 0) = false := by decide
