-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
-- PA19: the lane's words from its integer tables (written by pa19_make_lean.py from pa19_stage2.json and PA18's
-- stage 2 json). Ratios x 1000, rounded against the claim (c0 and the needs down, the supply up).
-- kappa = 1/2 and 5.41 FITTED. A pass would not be an adoption. Adopts nothing.
-- Floor: Delta N_floor = c0 (R / S)^(4/3). Floor > 0.3 is c0^3 (R / S)^4 > 0.027, that is c0^3 R^4 > 27000000 S^4.
def c0 : Nat := 526
def above (r s : Nat) : Bool := decide (27000000 * s ^ 4 < c0 ^ 3 * r ^ 4)
-- the filled sea carries less radiation than the thermal shape (c0 < 1)
theorem sea_below_thermal : c0 < 1000 := by decide
-- F1: the median need over the seven X-COP clusters, supply at the window's top, [canonical, alt]
def medNeed : List Nat := [3632, 3378]
def supply : List Nat := [4226, 4119]
theorem floor_exceeds_limit_canonical : above (medNeed.getD 0 0) (supply.getD 0 0) = true := by decide
theorem floor_exceeds_limit_alt : above (medNeed.getD 1 0) (supply.getD 1 0) = true := by decide
-- F2: each cluster's own need, order ['A1795', 'A2029', 'A2142', 'A2319', 'A644', 'A85', 'ZW1215']
def needCanonical : List Nat := [3575, 3889, 3391, 3632, 5684, 3532, 4932]
def needAlt : List Nat := [3270, 3617, 3134, 3378, 5511, 3237, 4611]
theorem all_seven_above_canonical : needCanonical.all (fun r => above r (supply.getD 0 0)) = true := by decide
theorem all_seven_above_alt : needAlt.all (fun r => above r (supply.getD 1 0)) = true := by decide
theorem seven_clusters : needCanonical.length = 7 ∧ needAlt.length = 7 := by decide

-- PLANTED FALSE: the least demanding cluster on the alt footing has its floor within the limit. Must not compile.
theorem planted_least_cluster_within_limit : above 3134 (supply.getD 1 0) = false := by decide
