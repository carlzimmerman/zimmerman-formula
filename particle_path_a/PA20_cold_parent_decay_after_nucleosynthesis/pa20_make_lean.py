# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA20: writes PA20.lean and PA20_MUTATE.lean from pa20_stage2.json. Naturals x 1e6, rounded against each claim
(for "under the line" the floor and the count factor are rounded up; for "over the line" down). The Lean file
certifies the arithmetic on computed values, not the integrals behind the count factors.

  python3 -I -B pa20_make_lean.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
BANNER = "-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
L = json.load(open(os.path.join(HERE, "pa20_stage2.json")))["lean_ints"]; FEET = ["canonical", "alt"]
names = sorted(L["canonical"]["cluster_floor_up"]); lst = lambda xs: "[" + ", ".join(str(x) for x in xs) + "]"
body = f"""{BANNER}
-- PA20: the lane's words from its integer tables (written by pa20_make_lean.py from pa20_stage2.json).
-- Naturals x 1e6, rounded against each claim. kappa = 1/2 and 5.41 FITTED. A pass would not be an adoption. Adopts nothing.
-- count = floor * factor; "under the line" is floor * factor <= 0.3, that is floor_up * factor_up <= 300000000000.
def under (fl d : Nat) : Bool := decide (fl * d ≤ 300000000000)
def over (fl d : Nat) : Bool := decide (300000000000 < fl * d)
-- PA19's floor is above the line, so a population present from the start does not pass: [canonical, alt], rounded down
def floorDown : List Nat := {lst(L[f]["floor_down"] for f in FEET)}
theorem pa19_floor_above_line : floorDown.all (fun x => decide (300000 < x)) = true := by decide
-- D1: at x0 = 1 (parent mass 2 sqrt 2 times the fermion's) the largest count at any epoch is under the line, median need
def floorUp : List Nat := {lst(L[f]["floor_up"] for f in FEET)}
def factorAtOne : List Nat := {lst(L[f]["D_at_1_up"] for f in FEET)}
theorem window_at_x0_one_canonical : under (floorUp.getD 0 0) (factorAtOne.getD 0 0) = true := by decide
theorem window_at_x0_one_alt : under (floorUp.getD 1 0) (factorAtOne.getD 1 0) = true := by decide
-- the window is bounded above: at x0 = 10 the largest count is over the line (rounded down)
def factorAtTen : List Nat := {lst(L[f]["D_at_10_down"] for f in FEET)}
theorem heavy_parent_over_line_canonical : over (floorDown.getD 0 0) (factorAtTen.getD 0 0) = true := by decide
theorem heavy_parent_over_line_alt : over (floorDown.getD 1 0) (factorAtTen.getD 1 0) = true := by decide
-- D1b: at the common edge (x0 x 1000 = {L["canonical"]["x_edge_x1000"]} canonical, {L["alt"]["x_edge_x1000"]} alt, rounded down) every cluster's own count is under the line; order {names}
def clusterCanonical : List Nat := {lst(L["canonical"]["cluster_floor_up"][k] for k in names)}
def clusterAlt : List Nat := {lst(L["alt"]["cluster_floor_up"][k] for k in names)}
def factorAtEdge : List Nat := {lst(L[f]["D_edge_up"] for f in FEET)}
theorem all_seven_under_canonical : clusterCanonical.all (fun x => under x (factorAtEdge.getD 0 0)) = true := by decide
theorem all_seven_under_alt : clusterAlt.all (fun x => under x (factorAtEdge.getD 1 0)) = true := by decide
theorem seven_clusters : clusterCanonical.length = 7 ∧ clusterAlt.length = 7 := by decide
-- the common edge is wider than the 1 % line: x_edge^2 > 2 * 0.01 + 0.01^2 (width = sqrt(1 + x^2) - 1 > 0.01), x x 1000
def xEdge : List Nat := {lst(L[f]["x_edge_x1000"] for f in FEET)}
theorem common_width_over_one_percent : xEdge.all (fun x => decide (20100 < x * x)) = true := by decide
-- D4 corner: the width that keeps 90 % of the parent cold at recombination is under the 1 % line (x 1e9, rounded up)
def cornerWidth : List Nat := {lst(L[f]["wc_up_x1e9"] for f in FEET)}
theorem cold_at_recombination_only_by_tuning : cornerWidth.all (fun x => decide (x < 10000000)) = true := by decide
-- D5: sigma at z = 2 is over 13 km/s (x 1000, rounded down)
def sigmaAtTwo : List Nat := {lst(L[f]["sig2_down_x1000"] for f in FEET)}
theorem hotter_than_h7_allows : sigmaAtTwo.all (fun x => decide (13000 < x)) = true := by decide
"""
open(os.path.join(HERE, "PA20.lean"), "w").write(body)
open(os.path.join(HERE, "PA20_MUTATE.lean"), "w").write(body + "\n-- PLANTED FALSE: a heavy parent (x0 = 10) stays under the line on the canonical footing. Must not compile.\ntheorem planted_heavy_parent_under_line : under (floorUp.getD 0 0) (factorAtTen.getD 0 0) = true := by decide\n")
print({f: {k: v for k, v in L[f].items() if k != "cluster_floor_up"} for f in FEET})
