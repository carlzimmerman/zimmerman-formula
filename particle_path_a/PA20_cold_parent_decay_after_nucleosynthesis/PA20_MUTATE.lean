-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
-- PA20: the lane's words from its integer tables (written by pa20_make_lean.py from pa20_stage2.json).
-- Naturals x 1e6, rounded against each claim. kappa = 1/2 and 5.41 FITTED. A pass would not be an adoption. Adopts nothing.
-- count = floor * factor; "under the line" is floor * factor <= 0.3, that is floor_up * factor_up <= 300000000000.
def under (fl d : Nat) : Bool := decide (fl * d ≤ 300000000000)
def over (fl d : Nat) : Bool := decide (300000000000 < fl * d)
-- PA19's floor is above the line, so a population present from the start does not pass: [canonical, alt], rounded down
def floorDown : List Nat := [430352, 404195]
theorem pa19_floor_above_line : floorDown.all (fun x => decide (300000 < x)) = true := by decide
-- D1: at x0 = 1 (parent mass 2 sqrt 2 times the fermion's) the largest count at any epoch is under the line, median need
def floorUp : List Nat := [430353, 404196]
def factorAtOne : List Nat := [614954, 614954]
theorem window_at_x0_one_canonical : under (floorUp.getD 0 0) (factorAtOne.getD 0 0) = true := by decide
theorem window_at_x0_one_alt : under (floorUp.getD 1 0) (factorAtOne.getD 1 0) = true := by decide
-- the window is bounded above: at x0 = 10 the largest count is over the line (rounded down)
def factorAtTen : List Nat := [990362, 990362]
theorem heavy_parent_over_line_canonical : over (floorDown.getD 0 0) (factorAtTen.getD 0 0) = true := by decide
theorem heavy_parent_over_line_alt : over (floorDown.getD 1 0) (factorAtTen.getD 1 0) = true := by decide
-- D1b: at the common edge (x0 x 1000 = 524 canonical, 528 alt, rounded down) every cluster's own count is under the line; order ['A1795', 'A2029', 'A2142', 'A2319', 'A644', 'A85', 'ZW1215']
def clusterCanonical : List Nat := [421324, 471321, 392748, 430353, 781759, 414571, 647111]
def clusterAlt : List Nat := [387031, 442844, 365792, 404196, 776315, 381896, 612128]
def factorAtEdge : List Nat := [383651, 386104]
theorem all_seven_under_canonical : clusterCanonical.all (fun x => under x (factorAtEdge.getD 0 0)) = true := by decide
theorem all_seven_under_alt : clusterAlt.all (fun x => under x (factorAtEdge.getD 1 0)) = true := by decide
theorem seven_clusters : clusterCanonical.length = 7 ∧ clusterAlt.length = 7 := by decide
-- the common edge is wider than the 1 % line: x_edge^2 > 2 * 0.01 + 0.01^2 (width = sqrt(1 + x^2) - 1 > 0.01), x x 1000
def xEdge : List Nat := [524, 528]
theorem common_width_over_one_percent : xEdge.all (fun x => decide (20100 < x * x)) = true := by decide
-- D4 corner: the width that keeps 90 % of the parent cold at recombination is under the 1 % line (x 1e9, rounded up)
def cornerWidth : List Nat := [206064, 210187]
theorem cold_at_recombination_only_by_tuning : cornerWidth.all (fun x => decide (x < 10000000)) = true := by decide
-- D5: sigma at z = 2 is over 13 km/s (x 1000, rounded down)
def sigmaAtTwo : List Nat := [16139, 16300]
theorem hotter_than_h7_allows : sigmaAtTwo.all (fun x => decide (13000 < x)) = true := by decide

-- PLANTED FALSE: a heavy parent (x0 = 10) stays under the line on the canonical footing. Must not compile.
theorem planted_heavy_parent_under_line : under (floorUp.getD 0 0) (factorAtTen.getD 0 0) = true := by decide
