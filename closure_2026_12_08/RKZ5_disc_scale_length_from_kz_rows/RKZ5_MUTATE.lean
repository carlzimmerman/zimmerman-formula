-- RKZ5: the lane's words from its integer tables (written by rkz5_make_lean.py from rkz5_stage2.json).
-- Order of every list: [E1 canonical V, E1 canonical Li, E1 alt V, E1 alt Li, E2 canonical V, E2 canonical Li, E2 alt V, E2 alt Li].
-- E1 = the table's errors, E2 = with 5 % added; V / Li = the two bulges. c* = smallest chi-squared on the R_d grid x 100;
-- z* = (R_d - 2.64)/sqrt(error^2 + 0.13^2) x 100. A curve fits (p >= 0.0027 at 42 degrees of freedom) iff its
-- chi-squared is at most 71.9945 (scipy chi2.isf). kappa = 1/2 FITTED. Adopts nothing.
def line : Int := 7200
def cRMv : List Int := [4428, 3607, 4155, 3782, 3584, 3008, 3403, 3197]
def cRMphi : List Int := [3599, 4675, 3667, 4179, 2979, 3728, 3082, 3366]
def cEF : List Int := [7293, 7011, 9239, 9160, 6075, 5866, 7723, 7655]
def cNewton : List Int := [3605, 4200, 3605, 4200, 3054, 3366, 3054, 3366]
def cHalo : List Int := [4203, 4029, 4203, 4029, 3516, 3440, 3516, 3440]
def zRMv : List Int := [-385, -455, -347, -437, -371, -448, -334, -430]
def zRMphi : List Int := [-460, -539, -440, -511, -450, -526, -432, -499]
def zEF : List Int := [-54, -137, 62, -17, -47, -133, 65, -14]
def zNewton : List Int := [-598, -637, -598, -637, -592, -628, -592, -628]
def zHalo : List Int := [-305, -423, -305, -423, -296, -418, -296, -418]

def fits (c : Int) : Bool := decide (c < line)
def cons (z : Int) : Bool := decide (-200 ≤ z) && decide (z ≤ 200)
def incons (z : Int) : Bool := decide (z ≤ -300) || decide (300 ≤ z)
-- V1 and V2, the round readings: they fit in all eight cases and their R_d is inconsistent with star counts in all eight
theorem round_readings_fit_everywhere : (cRMv.all fits && cRMphi.all fits) = true := by decide
theorem round_readings_inconsistent_with_star_counts_everywhere : (zRMv.all incons && zRMphi.all incons) = true := by decide
theorem round_readings_below_star_counts : (zRMv.all (fun z => decide (z < 0)) && zRMphi.all (fun z => decide (z < 0))) = true := by decide
-- V1 and V2, the exact field: consistent with star counts in all eight; fits only on canonical (bulge Li at E1, both bulges at E2)
theorem exact_field_consistent_everywhere : zEF.all cons = true := by decide
theorem exact_field_fits_only_canonical_Li_E1_and_canonical_E2 :
    ((List.range 8).map (fun i => fits (cEF.getD i 0))) = [false, true, false, false, true, true, false, false] := by decide
-- V3: ROUND SEPARATED iff the lower of RM-v and RM-phi is lower than the exact field's by 9 or more
def roundSep (i : Nat) : Bool := decide (min (cRMv.getD i 0) (cRMphi.getD i 0) + 900 ≤ cEF.getD i 0)
def discSep (i : Nat) : Bool := decide (cEF.getD i 0 + 900 ≤ cRMv.getD i 0) && decide (cEF.getD i 0 + 900 ≤ cRMphi.getD i 0)
theorem v3_round_separated_everywhere : (List.range 8).all roundSep = true := by decide
theorem v3_never_disc_hugging_separated : (List.range 8).all (fun i => !discSep i) = true := by decide
-- no reading both fits and is inside the star counts' 2 sigma except the exact field where it fits
theorem no_round_reading_fits_and_is_consistent :
    (List.range 8).all (fun i => !(fits (cRMv.getD i 0) && cons (zRMv.getD i 0)) && !(fits (cRMphi.getD i 0) && cons (zRMphi.getD i 0))) = true := by decide
-- information: Newton on the baryons alone and the predicted halo fit in all eight cases, both below star counts
theorem newton_fits_everywhere_and_is_inconsistent : (cNewton.all fits && zNewton.all incons) = true := by decide
theorem halo_fits_everywhere : cHalo.all fits = true := by decide
theorem halo_never_consistent_with_star_counts : zHalo.all (fun z => !cons z) = true := by decide
theorem halo_inconsistent_except_bulge_V_at_E2 :
    ((List.range 8).map (fun i => incons (zHalo.getD i 0))) = [true, true, true, true, false, true, false, true] := by decide

-- PLANTED FALSE: RM-v's scale length inside the star counts' 2 sigma on canonical, bulge V, table errors. Must not compile.
theorem planted_rmv_consistent : cons (zRMv.getD 0 0) = true := by decide
