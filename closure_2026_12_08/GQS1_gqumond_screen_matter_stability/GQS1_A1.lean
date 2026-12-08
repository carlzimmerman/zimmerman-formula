-- GQS1 addendum A1: M1 sheet support rows (written by gqs1_a1_make_lean.py). Footings never pooled.
-- kappa = 1/2 and 5.41 FITTED. Information only. Changes no gate word. Adopts nothing.
def unstable (p : Nat × Nat × Nat × Nat) : Bool := decide (p.2.2.2 < 1000000)
def sub (s b o : Nat) (p : Nat × Nat × Nat × Nat) : Bool := decide (p.1 = s) && decide (p.2.1 = b) && decide (p.2.2.1 = o)
def rowsCanonical : List (Nat × Nat × Nat × Nat) := [(1, 10, 0, 163907), (1, 10, 1, 237362), (1, 10, 2, 237362), (1, 30, 0, 163907), (1, 30, 1, 1000000000000000000), (1, 30, 2, 955430), (2, 10, 0, 435440), (2, 10, 1, 1000000000000000000), (2, 10, 2, 6677428), (2, 30, 0, 435440), (2, 30, 1, 1000000000000000000), (2, 30, 2, 7143560), (5, 10, 0, 1000000000000000000), (5, 10, 1, 1000000000000000000), (5, 10, 2, 1000000000000000000), (5, 30, 0, 1000000000000000000), (5, 30, 1, 1000000000000000000), (5, 30, 2, 1000000000000000000), (1, 10, 0, 212236), (1, 10, 1, 361967), (1, 10, 2, 361967), (1, 30, 0, 212236), (1, 30, 1, 1000000000000000000), (1, 30, 2, 1404729), (2, 10, 0, 1000000000000000000), (2, 10, 1, 1000000000000000000), (2, 10, 2, 1000000000000000000), (2, 30, 0, 1000000000000000000), (2, 30, 1, 1000000000000000000), (2, 30, 2, 1000000000000000000), (5, 10, 0, 1000000000000000000), (5, 10, 1, 1000000000000000000), (5, 10, 2, 1000000000000000000), (5, 30, 0, 1000000000000000000), (5, 30, 1, 1000000000000000000), (5, 30, 2, 1000000000000000000)]
def rowsAlt : List (Nat × Nat × Nat × Nat) := [(1, 10, 0, 106429), (1, 10, 1, 130113), (1, 10, 2, 130113), (1, 30, 0, 106429), (1, 30, 1, 1000000000000000000), (1, 30, 2, 509154), (2, 10, 0, 142636), (2, 10, 1, 223954), (2, 10, 2, 223954), (2, 30, 0, 142636), (2, 30, 1, 1000000000000000000), (2, 30, 2, 958791), (5, 10, 0, 1000000000000000000), (5, 10, 1, 1000000000000000000), (5, 10, 2, 1000000000000000000), (5, 30, 0, 1000000000000000000), (5, 30, 1, 1000000000000000000), (5, 30, 2, 1000000000000000000), (1, 10, 0, 115213), (1, 10, 1, 142344), (1, 10, 2, 142344), (1, 30, 0, 115213), (1, 30, 1, 1000000000000000000), (1, 30, 2, 565141), (2, 10, 0, 161307), (2, 10, 1, 283394), (2, 10, 2, 283394), (2, 30, 0, 161307), (2, 30, 1, 1000000000000000000), (2, 30, 2, 1164632), (5, 10, 0, 1000000000000000000), (5, 10, 1, 1000000000000000000), (5, 10, 2, 1000000000000000000), (5, 30, 0, 1000000000000000000), (5, 30, 1, 1000000000000000000), (5, 30, 2, 1000000000000000000)]
theorem unstable_canonical_1_10_0 : (rowsCanonical.filter (sub 1 10 0)).any unstable = true := by decide
theorem unstable_canonical_1_10_1 : (rowsCanonical.filter (sub 1 10 1)).any unstable = true := by decide
theorem unstable_canonical_1_10_2 : (rowsCanonical.filter (sub 1 10 2)).any unstable = true := by decide
theorem unstable_canonical_1_30_0 : (rowsCanonical.filter (sub 1 30 0)).any unstable = true := by decide
theorem unstable_canonical_1_30_2 : (rowsCanonical.filter (sub 1 30 2)).any unstable = true := by decide
theorem unstable_canonical_2_10_0 : (rowsCanonical.filter (sub 2 10 0)).any unstable = true := by decide
theorem unstable_canonical_2_30_0 : (rowsCanonical.filter (sub 2 30 0)).any unstable = true := by decide
theorem stable_rest_canonical : (rowsCanonical.filter (fun p => !(sub 1 10 0 p) && !(sub 1 10 1 p) && !(sub 1 10 2 p) && !(sub 1 30 0 p) && !(sub 1 30 2 p) && !(sub 2 10 0 p) && !(sub 2 30 0 p))).all (fun p => !unstable p) = true := by decide
theorem unstable_alt_1_10_0 : (rowsAlt.filter (sub 1 10 0)).any unstable = true := by decide
theorem unstable_alt_1_10_1 : (rowsAlt.filter (sub 1 10 1)).any unstable = true := by decide
theorem unstable_alt_1_10_2 : (rowsAlt.filter (sub 1 10 2)).any unstable = true := by decide
theorem unstable_alt_1_30_0 : (rowsAlt.filter (sub 1 30 0)).any unstable = true := by decide
theorem unstable_alt_1_30_2 : (rowsAlt.filter (sub 1 30 2)).any unstable = true := by decide
theorem unstable_alt_2_10_0 : (rowsAlt.filter (sub 2 10 0)).any unstable = true := by decide
theorem unstable_alt_2_10_1 : (rowsAlt.filter (sub 2 10 1)).any unstable = true := by decide
theorem unstable_alt_2_10_2 : (rowsAlt.filter (sub 2 10 2)).any unstable = true := by decide
theorem unstable_alt_2_30_0 : (rowsAlt.filter (sub 2 30 0)).any unstable = true := by decide
theorem unstable_alt_2_30_2 : (rowsAlt.filter (sub 2 30 2)).any unstable = true := by decide
theorem stable_rest_alt : (rowsAlt.filter (fun p => !(sub 1 10 0 p) && !(sub 1 10 1 p) && !(sub 1 10 2 p) && !(sub 1 30 0 p) && !(sub 1 30 2 p) && !(sub 2 10 0 p) && !(sub 2 10 1 p) && !(sub 2 10 2 p) && !(sub 2 30 0 p) && !(sub 2 30 2 p))).all (fun p => !unstable p) = true := by decide
