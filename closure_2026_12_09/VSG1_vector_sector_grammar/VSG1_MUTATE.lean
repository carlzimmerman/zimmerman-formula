-- VSG1 bookkeeping, written by vsg1_lean.py from vsg1_main.json. Tallies are (PASSES, FAILS, NOT DECIDED, NOT GRADED).
-- Lean checks the funnel arithmetic, the stored tallies, Part G's chi2 minimum against the line and the words' conditions.
def beats (t : Nat × Nat × Nat × Nat) : Bool := t.1 ≥ 11 && t.2.1 ≤ 5 && t.2.2.2 == 0
def ties (t : Nat × Nat × Nat × Nat) : Bool := t == (10, 5, 2, 0)
def critE4 : Nat := 140672   -- chi2 isf(0.05, 7) = 14.067140, x 1e4 rounded up
def groupsACanonical : List (Nat × Nat × Nat × Nat) := [(11, 4, 2, 0), (9, 5, 2, 1), (8, 4, 2, 3), (8, 5, 2, 2), (5, 4, 2, 6), (5, 5, 2, 5), (5, 5, 2, 5), (5, 5, 2, 5), (5, 6, 2, 4), (5, 6, 2, 4), (5, 6, 2, 4), (5, 6, 2, 4), (5, 7, 2, 3), (5, 7, 2, 3), (5, 7, 2, 3), (5, 8, 2, 2), (5, 8, 2, 2), (5, 8, 2, 2), (5, 9, 2, 1), (5, 9, 2, 1), (4, 3, 2, 8), (4, 4, 2, 7), (4, 4, 2, 7), (4, 4, 2, 7), (4, 5, 2, 6), (4, 5, 2, 6), (4, 5, 2, 6), (4, 5, 2, 6), (4, 6, 2, 5), (4, 6, 2, 5), (4, 6, 2, 5), (4, 7, 2, 4), (4, 7, 2, 4), (4, 8, 2, 3), (4, 8, 2, 3), (4, 9, 2, 2)]
def funnelACanonical : List Nat := [1180980, 1023516, 155520, 0, 1944]
theorem no_member_beats_A_canonical : (groupsACanonical.all (fun t => !beats t)) = true := by decide
theorem no_tie_A_canonical : (groupsACanonical.all (fun t => !ties t)) = true := by decide
theorem funnel_adds_A_canonical : funnelACanonical.getD 0 0 = funnelACanonical.getD 1 0 + funnelACanonical.getD 2 0 + funnelACanonical.getD 3 0 + funnelACanonical.getD 4 0 := by decide
-- groups are stored best first by (PASSES, -FAILS, -NOT GRADED) (35 of 35); a beating group has
-- PASSES >= 11 and would sort above every group with PASSES <= 10, so the head's PASSES <= 10 covers the unstored ones
theorem head_passes_le_10_A_canonical : ((groupsACanonical.head?.map (fun t => t.1)).getD 0) ≤ 10 := by decide
def groupsDCanonical : List (Nat × Nat × Nat × Nat) := [(8, 5, 2, 2), (7, 5, 2, 3), (7, 6, 2, 2), (7, 6, 2, 2), (6, 6, 2, 3), (6, 6, 2, 3), (6, 7, 2, 2), (6, 7, 2, 2), (5, 7, 2, 3), (5, 7, 2, 3), (5, 8, 2, 2), (5, 8, 2, 2), (5, 8, 2, 2), (4, 8, 2, 3), (4, 9, 2, 2), (4, 9, 2, 2)]
def funnelDCanonical : List Nat := [87480, 75816, 3888, 2592, 5184]
theorem no_member_beats_D_canonical : (groupsDCanonical.all (fun t => !beats t)) = true := by decide
theorem no_tie_D_canonical : (groupsDCanonical.all (fun t => !ties t)) = true := by decide
theorem funnel_adds_D_canonical : funnelDCanonical.getD 0 0 = funnelDCanonical.getD 1 0 + funnelDCanonical.getD 2 0 + funnelDCanonical.getD 3 0 + funnelDCanonical.getD 4 0 := by decide
-- groups are stored best first by (PASSES, -FAILS, -NOT GRADED) (16 of 16); a beating group has
-- PASSES >= 11 and would sort above every group with PASSES <= 10, so the head's PASSES <= 10 covers the unstored ones
theorem head_passes_le_10_D_canonical : ((groupsDCanonical.head?.map (fun t => t.1)).getD 0) ≤ 10 := by decide
def minChi2E4Canonical : Nat := 17616   -- Part G minimum chi2 1.761651 at 0.8|0.5|0, x 1e4 rounded down
theorem partG_some_chi2_pass_canonical : minChi2E4Canonical ≤ critE4 := by decide
def groupsAAlt : List (Nat × Nat × Nat × Nat) := [(11, 4, 2, 0), (9, 5, 2, 1), (8, 4, 2, 3), (8, 5, 2, 2), (5, 4, 2, 6), (5, 5, 2, 5), (5, 5, 2, 5), (5, 5, 2, 5), (5, 6, 2, 4), (5, 6, 2, 4), (5, 6, 2, 4), (5, 6, 2, 4), (5, 7, 2, 3), (5, 7, 2, 3), (5, 7, 2, 3), (5, 8, 2, 2), (5, 8, 2, 2), (5, 8, 2, 2), (5, 9, 2, 1), (5, 9, 2, 1), (4, 3, 2, 8), (4, 4, 2, 7), (4, 4, 2, 7), (4, 4, 2, 7), (4, 5, 2, 6), (4, 5, 2, 6), (4, 5, 2, 6), (4, 5, 2, 6), (4, 6, 2, 5), (4, 6, 2, 5), (4, 6, 2, 5), (4, 7, 2, 4), (4, 7, 2, 4), (4, 8, 2, 3), (4, 8, 2, 3), (4, 9, 2, 2)]
def funnelAAlt : List Nat := [1180980, 1023516, 155520, 0, 1944]
theorem no_member_beats_A_alt : (groupsAAlt.all (fun t => !beats t)) = true := by decide
theorem no_tie_A_alt : (groupsAAlt.all (fun t => !ties t)) = true := by decide
theorem funnel_adds_A_alt : funnelAAlt.getD 0 0 = funnelAAlt.getD 1 0 + funnelAAlt.getD 2 0 + funnelAAlt.getD 3 0 + funnelAAlt.getD 4 0 := by decide
-- groups are stored best first by (PASSES, -FAILS, -NOT GRADED) (35 of 35); a beating group has
-- PASSES >= 11 and would sort above every group with PASSES <= 10, so the head's PASSES <= 10 covers the unstored ones
theorem head_passes_le_10_A_alt : ((groupsAAlt.head?.map (fun t => t.1)).getD 0) ≤ 10 := by decide
def groupsDAlt : List (Nat × Nat × Nat × Nat) := [(8, 5, 2, 2), (7, 5, 2, 3), (7, 6, 2, 2), (7, 6, 2, 2), (6, 6, 2, 3), (6, 6, 2, 3), (6, 7, 2, 2), (6, 7, 2, 2), (5, 7, 2, 3), (5, 7, 2, 3), (5, 8, 2, 2), (5, 8, 2, 2), (5, 8, 2, 2), (4, 8, 2, 3), (4, 9, 2, 2), (4, 9, 2, 2)]
def funnelDAlt : List Nat := [87480, 75816, 3888, 2592, 5184]
theorem no_member_beats_D_alt : (groupsDAlt.all (fun t => !beats t)) = true := by decide
theorem no_tie_D_alt : (groupsDAlt.all (fun t => !ties t)) = true := by decide
theorem funnel_adds_D_alt : funnelDAlt.getD 0 0 = funnelDAlt.getD 1 0 + funnelDAlt.getD 2 0 + funnelDAlt.getD 3 0 + funnelDAlt.getD 4 0 := by decide
-- groups are stored best first by (PASSES, -FAILS, -NOT GRADED) (16 of 16); a beating group has
-- PASSES >= 11 and would sort above every group with PASSES <= 10, so the head's PASSES <= 10 covers the unstored ones
theorem head_passes_le_10_D_alt : ((groupsDAlt.head?.map (fun t => t.1)).getD 0) ≤ 10 := by decide
def minChi2E4Alt : Nat := 17440   -- Part G minimum chi2 1.744048 at 0.7|0.5|0, x 1e4 rounded down
theorem partG_some_chi2_pass_alt : minChi2E4Alt ≤ critE4 := by decide
-- Part G keys passing G2R (D3 at L <= k12, D4 at k13-k15): planted, 0.75|1|k12, 0.6|1.3|k12, 0.55|1.5|k12, 0.45|1.75|k13, 0.5|1.5|k13, 0.7|1|k13, 0.65|1.1|k13, 0.4|2|k14, 0.45|1.75|k14, 0.5|1.5|k14, 0.7|1|k14, 0.65|1.1|k14, 0.65|1.1|k15
def partGPassCanonical : List (Bool × Bool) := [(true, true), (false, false), (false, false), (false, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false)]   -- (G1 PASSES, G6 PASSES)
theorem partG_pass_count_canonical : partGPassCanonical.length = 14 := by decide
theorem partG_no_joint_G2R_G1_G6_canonical : (partGPassCanonical.all (fun t => !(t.1 && t.2))) = true := by decide
-- Part G keys passing G2R (D3 at L <= k12, D4 at k13-k15): planted, 0.7|1|k12, 0.65|1.1|k12, 0.6|1.2|k12, 0.5|1.5|k12, 0.55|1.3|k13, 0.45|1.75|k13, 0.5|1.5|k13, 0.6|1.2|k13, 0.7|1|k13, 0.65|1.1|k13, 0.6|1.1|k14, 0.4|2|k14, 0.65|1|k14, 0.35|2.5|k14, 0.45|1.75|k15, 0.55|1.3|k15
def partGPassAlt : List (Bool × Bool) := [(true, true), (false, false), (false, false), (false, false), (false, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false), (true, false)]   -- (G1 PASSES, G6 PASSES)
theorem partG_pass_count_alt : partGPassAlt.length = 17 := by decide
theorem partG_no_joint_G2R_G1_G6_alt : (partGPassAlt.all (fun t => !(t.1 && t.2))) = true := by decide
