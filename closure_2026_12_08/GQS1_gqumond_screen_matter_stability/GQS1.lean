-- GQS1: each footing's word from the integer-rounded medium rows (written by gqs1_make_lean.py from gqs1_grade.json).
-- Row = (code, floor(Xi x 1e6), ceil(t_g / t_line x 1e6)); unstable iff Xi > 1 and t_g < t_line. Footings never pooled.
-- kappa = 1/2 and 5.41 FITTED. Information only. Changes no gate word. Adopts nothing.
def unstable (p : Nat × Nat × Nat) : Bool := decide (1000000 < p.2.1) && decide (p.2.2 < 1000000)
def rowsCanonical : List (Nat × Nat × Nat) := [(11, 0, 1000000000000000000), (12, 0, 1000000000000000000), (13, 2269597, 144531), (20, 82, 1000000000000000000), (30, 2, 1000000000000000000), (41, 0, 1000000000000000000), (42, 227, 1000000000000000000), (11, 0, 1000000000000000000), (12, 0, 1000000000000000000), (13, 1963149, 178425), (20, 69, 1000000000000000000), (30, 1, 1000000000000000000), (41, 0, 1000000000000000000), (42, 226, 1000000000000000000)]
def rowsAlt : List (Nat × Nat × Nat) := [(11, 0, 1000000000000000000), (12, 0, 1000000000000000000), (13, 3193994, 99343), (20, 114, 1000000000000000000), (30, 4, 1000000000000000000), (41, 0, 1000000000000000000), (42, 274, 1000000000000000000), (11, 0, 1000000000000000000), (12, 0, 1000000000000000000), (13, 3012144, 106822), (20, 108, 1000000000000000000), (30, 3, 1000000000000000000), (41, 0, 1000000000000000000), (42, 274, 1000000000000000000)]
theorem unstable_canonical_13 : (rowsCanonical.filter (fun p => p.1 = 13)).any unstable = true := by decide
theorem stable_rest_canonical : (rowsCanonical.filter (fun p => decide (p.1 ≠ 13))).all (fun p => !unstable p) = true := by decide
theorem unstable_alt_13 : (rowsAlt.filter (fun p => p.1 = 13)).any unstable = true := by decide
theorem stable_rest_alt : (rowsAlt.filter (fun p => decide (p.1 ≠ 13))).all (fun p => !unstable p) = true := by decide
