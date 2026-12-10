-- KSD1 bookkeeping, written by ksd1_lean.py from ksd1.json and ksd1_card.json.
-- Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED. Lean checks the bookkeeping, not the physics.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def tup (l : List Nat) : Nat × Nat × Nat × Nat := (count 0 l, count 1 l, count 2 l, count 3 l)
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
theorem keeps_R_TH_canonical_B : tup row_R_TH_canonical_B = formB_canonical_B := by decide
theorem keeps_R_TC_canonical_B : tup row_R_TC_canonical_B = formB_canonical_B := by decide
theorem keeps_R_TK0_canonical_B : tup row_R_TK0_canonical_B = formB_canonical_B := by decide
theorem keeps_R_TK9_canonical_B : tup row_R_TK9_canonical_B = formB_canonical_B := by decide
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
theorem keeps_R_TH_canonical_N : tup row_R_TH_canonical_N = formB_canonical_N := by decide
theorem keeps_R_TC_canonical_N : tup row_R_TC_canonical_N = formB_canonical_N := by decide
theorem keeps_R_TK0_canonical_N : tup row_R_TK0_canonical_N = formB_canonical_N := by decide
theorem keeps_R_TK9_canonical_N : tup row_R_TK9_canonical_N = formB_canonical_N := by decide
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
theorem keeps_R_TH_alt_B : tup row_R_TH_alt_B = formB_alt_B := by decide
theorem keeps_R_TC_alt_B : tup row_R_TC_alt_B = formB_alt_B := by decide
theorem keeps_R_TK9_alt_B : tup row_R_TK9_alt_B = formB_alt_B := by decide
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
theorem keeps_R_TH_alt_N : tup row_R_TH_alt_N = formB_alt_N := by decide
theorem keeps_R_TC_alt_N : tup row_R_TC_alt_N = formB_alt_N := by decide
theorem keeps_R_TK9_alt_N : tup row_R_TK9_alt_N = formB_alt_N := by decide
def lamN_e9_canonical : List Nat := [379537, 305263, 2000000000, 3762435, 2271479, 1483334, 68089, 280033, 57602, 131532]   -- Lambda_N x 1e9 at r_1/2, Carina, Draco, Fornax, Leo I, Leo II, Sculptor, Sextans, Ursa Minor, Crater II, Antlia II
theorem none_own_canonical : (lamN_e9_canonical.all (fun x => x < 1000000000)) = true := by decide
def classLo_R_TH_canonical : Int := (701621 : Int)
def indivMatch_R_TH_canonical : List Bool := [(decide ((1511131 : Int) ≤ (409366 : Int))), (decide ((2053609 : Int) ≤ (332979 : Int)))]
theorem lose_R_TH_canonical : (lamN_e9_canonical.all (fun x => x < 1000000000) && (decide (classLo_R_TH_canonical > 0) || indivMatch_R_TH_canonical.all (fun b => !b))) = true := by decide
def classLo_R_TC_canonical : Int := (701621 : Int)
def indivMatch_R_TC_canonical : List Bool := [(decide ((1511144 : Int) ≤ (409370 : Int))), (decide ((2053698 : Int) ≤ (333011 : Int)))]
theorem lose_R_TC_canonical : (lamN_e9_canonical.all (fun x => x < 1000000000) && (decide (classLo_R_TC_canonical > 0) || indivMatch_R_TC_canonical.all (fun b => !b))) = true := by decide
def classLo_R_TK0_canonical : Int := (701538 : Int)
def indivMatch_R_TK0_canonical : List Bool := [(decide ((1509561 : Int) ≤ (408936 : Int))), (decide ((2051664 : Int) ≤ (332276 : Int)))]
theorem lose_R_TK0_canonical : (lamN_e9_canonical.all (fun x => x < 1000000000) && (decide (classLo_R_TK0_canonical > 0) || indivMatch_R_TK0_canonical.all (fun b => !b))) = true := by decide
def classLo_R_TK9_canonical : Int := (701621 : Int)
def indivMatch_R_TK9_canonical : List Bool := [(decide ((1511145 : Int) ≤ (409370 : Int))), (decide ((2053701 : Int) ≤ (333012 : Int)))]
theorem lose_R_TK9_canonical : (lamN_e9_canonical.all (fun x => x < 1000000000) && (decide (classLo_R_TK9_canonical > 0) || indivMatch_R_TK9_canonical.all (fun b => !b))) = true := by decide
def classLo_R_TD_canonical : Int := (532439 : Int)
def indivMatch_R_TD_canonical : List Bool := [(decide ((414584 : Int) ≤ (307229 : Int))), (decide ((75081 : Int) ≤ (193250 : Int)))]
theorem lose_R_TD_canonical : (lamN_e9_canonical.all (fun x => x < 1000000000) && (decide (classLo_R_TD_canonical > 0) || indivMatch_R_TD_canonical.all (fun b => !b))) = true := by decide
def lamN_e9_alt : List Nat := [380954, 305520, 10441884, 3746334, 2271150, 1483038, 68165, 278958, 57360, 132241]   -- Lambda_N x 1e9 at r_1/2, Carina, Draco, Fornax, Leo I, Leo II, Sculptor, Sextans, Ursa Minor, Crater II, Antlia II
theorem none_own_alt : (lamN_e9_alt.all (fun x => x < 1000000000)) = true := by decide
def classLo_R_TH_alt : Int := (701737 : Int)
def indivMatch_R_TH_alt : List Bool := [(decide ((1515569 : Int) ≤ (405862 : Int))), (decide ((2057297 : Int) ≤ (333411 : Int)))]
theorem lose_R_TH_alt : (lamN_e9_alt.all (fun x => x < 1000000000) && (decide (classLo_R_TH_alt > 0) || indivMatch_R_TH_alt.all (fun b => !b))) = true := by decide
def classLo_R_TC_alt : Int := (701738 : Int)
def indivMatch_R_TC_alt : List Bool := [(decide ((1515592 : Int) ≤ (405868 : Int))), (decide ((2057438 : Int) ≤ (333463 : Int)))]
theorem lose_R_TC_alt : (lamN_e9_alt.all (fun x => x < 1000000000) && (decide (classLo_R_TC_alt > 0) || indivMatch_R_TC_alt.all (fun b => !b))) = true := by decide
def classLo_R_TK0_alt : Int := (701628 : Int)
def indivMatch_R_TK0_alt : List Bool := [(decide ((1513502 : Int) ≤ (405320 : Int))), (decide ((2054810 : Int) ≤ (332508 : Int)))]
theorem lose_R_TK0_alt : (lamN_e9_alt.all (fun x => x < 1000000000) && (decide (classLo_R_TK0_alt > 0) || indivMatch_R_TK0_alt.all (fun b => !b))) = true := by decide
def classLo_R_TK9_alt : Int := (701738 : Int)
def indivMatch_R_TK9_alt : List Bool := [(decide ((1515593 : Int) ≤ (405868 : Int))), (decide ((2057442 : Int) ≤ (333465 : Int)))]
theorem lose_R_TK9_alt : (lamN_e9_alt.all (fun x => x < 1000000000) && (decide (classLo_R_TK9_alt > 0) || indivMatch_R_TK9_alt.all (fun b => !b))) = true := by decide
def classLo_R_TD_alt : Int := (484427 : Int)
def indivMatch_R_TD_alt : List Bool := [(decide ((461116 : Int) ≤ (304694 : Int))), (decide ((32082 : Int) ≤ (187945 : Int)))]
theorem lose_R_TD_alt : (lamN_e9_alt.all (fun x => x < 1000000000) && (decide (classLo_R_TD_alt > 0) || indivMatch_R_TD_alt.all (fun b => !b))) = true := by decide
