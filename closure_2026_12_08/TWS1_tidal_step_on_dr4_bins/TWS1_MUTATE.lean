-- TWS1: the lane's words from its integer tables (written by tws1_make_lean.py from tws1_stage2.json).
-- chi2 x 10^4 on DR4's seven registered separation bins; order [canonical, alt]. The footings are never pooled.
-- kappa = 1/2 and 5.41 FITTED. Changes no gate word. Adopts nothing.
-- crit = the chi-square value with survival probability 0.05 at 7 degrees of freedom (a numerical input, x 10^4).
def crit : Int := 140671
def chi2Step : List Int := [210626, 233136]
-- F1: STEP DOES NOT FIT THE BINS on both footings (chi2 above the 0.05 line)
theorem step_does_not_fit_canonical : crit < chi2Step.getD 0 0 := by decide
theorem step_does_not_fit_alt : crit < chi2Step.getD 1 0 := by decide
-- F2: Delta = chi2_STEP - chi2_X, the line is 4 (x 10^4)
def dBare : List Int := [-277682, -612221]
def dNewton : List Int := [-66089, -43580]
def dSmooth : List Int := [156791, 168514]
theorem step_preferred_over_bare : dBare.all (fun x => decide (x ≤ -40000)) = true := by decide
theorem step_preferred_over_newton : dNewton.all (fun x => decide (x ≤ -40000)) = true := by decide
theorem smooth_preferred_over_step : dSmooth.all (fun x => decide (40000 ≤ x)) = true := by decide
-- information rows: no point of TWR1's window grid has the step under the 0.05 line, and neither variant does
def scanCanonical : List Int := [220574, 219392, 215039, 206772, 200991, 198508, 199622, 198469, 200151, 210195, 228346, 244210, 252443, 254683, 266476]
def scanAlt : List Int := [233136, 232971, 231475, 236009, 245180, 260123, 270793, 279776, 310023, 358032, 400731, 412460, 434457, 448790]
theorem no_window_point_fits : (scanCanonical ++ scanAlt).all (fun x => decide (crit < x)) = true := by decide
def v1 : List Int := [200093, 232999]
def v2 : List Int := [276323, 276388]
theorem variants_do_not_fit : (v1 ++ v2).all (fun x => decide (crit < x)) = true := by decide
theorem grid_sizes : scanCanonical.length = 15 ∧ scanAlt.length = 14 := by decide

-- PLANTED FALSE: the step fits the bins on the canonical footing. Must not compile.
theorem planted_step_fits_canonical : chi2Step.getD 0 0 ≤ crit := by decide
