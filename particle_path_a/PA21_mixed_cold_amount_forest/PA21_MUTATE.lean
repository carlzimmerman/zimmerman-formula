-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
-- PA21: the lane's words under departure D1 from its integer tables (written by pa21_make_lean.py from pa21_stage2.json).
-- The frozen word is NOT EVALUABLE (stage 1 as frozen NOT READY: K3, K5); everything below is the reading under D1.
-- T^2 x 1e6 and Delta chi^2 x 1e3, rounded against each claim. kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
-- grader A's FAIL line: any bin below 0.5 (x 1e6 = 500000) or T^2(k5) below 0.9 (900000); grader B's line: Delta chi^2 <= 4 (x 1e3 = 4000)
-- [canonical] grader A at PA20's share, central case: the twelve bins (z = 3 then z = 2) and T^2(k5) at z = 3, 2, rounded up
def binsUp_canonical : List Nat := [8040, 5927, 4265, 2880, 2033, 1494, 7983, 5863, 4195, 2812, 1964, 1424]
def k5Up_canonical : List Nat := [1105, 1032]
theorem twelve_bins_canonical : binsUp_canonical.length = 12 := by decide
theorem every_bin_below_half_canonical : binsUp_canonical.all (fun x => decide (500000 < x)) = true := by decide
theorem k5_below_line_canonical : k5Up_canonical.all (fun x => decide (x < 900000)) = true := by decide
-- [canonical] D1's start row (cold fluid at rest at the start, mix and reference alike), central case, rounded up
def startBinsUp_canonical : List Nat := [6875, 5243, 3841, 2585, 1832, 1354, 6827, 5186, 3778, 2524, 1770, 1291]
theorem start_row_every_bin_below_half_canonical : startBinsUp_canonical.all (fun x => decide (x < 500000)) = true := by decide
-- [canonical] grader A's word codes (FAIL 0, UNDECIDED 1, PASS 2) for central, x_max, x0 = 0.1, SMOOTH: frozen start then w_c = 0
def codesFrozenStart_canonical : List Nat := [0, 0, 0, 0]
def codesAtRest_canonical : List Nat := [0, 0, 0, 0]
theorem word_not_moved_by_the_start_canonical : codesFrozenStart_canonical = codesAtRest_canonical ∧ codesFrozenStart_canonical.all (fun x => decide (x = 0)) = true := by decide
-- [canonical] grader B: Delta chi^2 x 1e3 as read (B1) and after the record's refit (B2), rounded down
def graderB_canonical : List Nat := [228063544, 198375239]
theorem grader_B_over_line_canonical : graderB_canonical.all (fun x => decide (4000 < x)) = true := by decide
-- [canonical] information row I1: PA20's share (x 1e9, rounded down) against the largest share grader A passes and the largest it does not fail (x 1e9, rounded up)
def share_canonical : Nat := 671487568
def largestPass_canonical : Nat := 623246
def largestNotFail_canonical : Nat := 13563233
theorem share_over_1000_times_largest_pass_canonical : decide (1000 * largestPass_canonical < share_canonical) = true := by decide
theorem share_over_40_times_largest_not_fail_canonical : decide (40 * largestNotFail_canonical < share_canonical) = true := by decide
-- [alt] grader A at PA20's share, central case: the twelve bins (z = 3 then z = 2) and T^2(k5) at z = 3, 2, rounded up
def binsUp_alt : List Nat := [13023, 9705, 7170, 5059, 3723, 2806, 12937, 9607, 7061, 4948, 3604, 2684]
def k5Up_alt : List Nat := [2118, 1990]
theorem twelve_bins_alt : binsUp_alt.length = 12 := by decide
theorem every_bin_below_half_alt : binsUp_alt.all (fun x => decide (x < 500000)) = true := by decide
theorem k5_below_line_alt : k5Up_alt.all (fun x => decide (x < 900000)) = true := by decide
-- [alt] D1's start row (cold fluid at rest at the start, mix and reference alike), central case, rounded up
def startBinsUp_alt : List Nat := [11385, 8684, 6511, 4593, 3399, 2575, 11309, 8596, 6412, 4492, 3291, 2463]
theorem start_row_every_bin_below_half_alt : startBinsUp_alt.all (fun x => decide (x < 500000)) = true := by decide
-- [alt] grader A's word codes (FAIL 0, UNDECIDED 1, PASS 2) for central, x_max, x0 = 0.1, SMOOTH: frozen start then w_c = 0
def codesFrozenStart_alt : List Nat := [0, 0, 0, 0]
def codesAtRest_alt : List Nat := [0, 0, 0, 0]
theorem word_not_moved_by_the_start_alt : codesFrozenStart_alt = codesAtRest_alt ∧ codesFrozenStart_alt.all (fun x => decide (x = 0)) = true := by decide
-- [alt] grader B: Delta chi^2 x 1e3 as read (B1) and after the record's refit (B2), rounded down
def graderB_alt : List Nat := [226639505, 178620548]
theorem grader_B_over_line_alt : graderB_alt.all (fun x => decide (4000 < x)) = true := by decide
-- [alt] information row I1: PA20's share (x 1e9, rounded down) against the largest share grader A passes and the largest it does not fail (x 1e9, rounded up)
def share_alt : Nat := 624456774
def largestPass_alt : Nat := 622368
def largestNotFail_alt : Nat := 13544922
theorem share_over_1000_times_largest_pass_alt : decide (1000 * largestPass_alt < share_alt) = true := by decide
theorem share_over_40_times_largest_not_fail_alt : decide (40 * largestNotFail_alt < share_alt) = true := by decide
