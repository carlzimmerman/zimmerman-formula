-- SGS1: SPARC's own grader (PD1 P2, gate G10a, line 0.0660 dex) with the law's extra field times the soft tidal screen.
-- Written by sgs1_make_lean.py from sgs1_stage2.json. rms x 1e6 rounded up. kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
-- The screen is a field-zeroing template with a fitted T* and a chosen n; it is not derived from an action.
-- [canonical] graded word, n = 1/2: the window points of TSS1's map (bins fit, Cassini on Hees's line, planets), in order of T*
def window_T_A_canonical : List Nat := [56252, 56252, 56253, 56254, 56255, 56256, 56257, 56258, 56259, 56260]
theorem window_holds_T_A_canonical : window_T_A_canonical.all (fun x => decide (x ≤ 66000)) = true := by decide
def window_T_P_canonical : List Nat := [56250, 56250, 56249, 56250, 56250, 56250, 56251, 56253, 56254, 56255]
theorem window_holds_T_P_canonical : window_T_P_canonical.all (fun x => decide (x ≤ 66000)) = true := by decide
def window_T_x3_canonical : List Nat := [56250, 56250, 56250, 56250, 56250, 56251, 56252, 56254, 56255, 56256]
theorem window_holds_T_x3_canonical : window_T_x3_canonical.all (fun x => decide (x ≤ 66000)) = true := by decide
def window_T_x10_canonical : List Nat := [56268, 56267, 56259, 56256, 56254, 56252, 56250, 56250, 56250, 56251]
theorem window_holds_T_x10_canonical : window_T_x10_canonical.all (fun x => decide (x ≤ 66000)) = true := by decide
def windowRefit_canonical : List Nat := [56247, 56248, 56250, 56251, 56252, 56254, 56256, 56257, 56259, 56260]
theorem window_holds_refit_canonical : windowRefit_canonical.all (fun x => decide (x ≤ 66000)) = true := by decide
-- [canonical] the window points inside Arm A's band on TSS1's four-population pooled estimator: SPARC rms (T_A) and gamma x 1e6
def inBandRms_canonical : List Nat := [56258, 56259, 56260]
def inBandGammaDn_canonical : List Nat := [1162499, 1166874, 1169374]
def inBandGammaUp_canonical : List Nat := [1162500, 1166875, 1169375]
theorem in_band_points_exist_canonical : decide (0 < inBandRms_canonical.length) = true := by decide
theorem all_lines_and_the_band_meet_canonical : inBandRms_canonical.all (fun x => decide (x ≤ 66000)) = true ∧ inBandGammaDn_canonical.all (fun x => decide (1161400 ≤ x)) = true ∧ inBandGammaUp_canonical.all (fun x => decide (x ≤ 1181400)) = true := by decide
-- [canonical] INFORMATION (not in the graded word), n = 1: rows of TSS1's map with bins p >= 0.05, Park's line met, planets met, gamma in band
-- T* of these rows: 3.6517e-26, 4.2170e-26
def n1Rms_canonical : List Nat := [56266, 56266]
def n1Chi2_canonical : List Nat := [11938, 11441]
def n1Park_canonical : List Nat := [293, 333]
def n1GammaDn_canonical : List Nat := [1168749, 1176249]
def n1GammaUp_canonical : List Nat := [1168750, 1176250]
theorem n1_rows_exist_canonical : decide (0 < n1Rms_canonical.length) = true := by decide
theorem n1_sparc_holds_on_every_tide_reading_canonical : n1Rms_canonical.all (fun x => decide (x ≤ 66000)) = true := by decide
theorem n1_bins_within_line_canonical : n1Chi2_canonical.all (fun x => decide (x ≤ 14067)) = true := by decide
theorem n1_park_line_met_canonical : n1Park_canonical.all (fun x => decide (x ≤ 1000)) = true := by decide
theorem n1_gamma_in_band_canonical : n1GammaDn_canonical.all (fun x => decide (1161400 ≤ x)) = true ∧ n1GammaUp_canonical.all (fun x => decide (x ≤ 1181400)) = true := by decide
-- [alt] graded word, n = 1/2: the window points of TSS1's map (bins fit, Cassini on Hees's line, planets), in order of T*
def window_T_A_alt : List Nat := [55823, 55823, 55824, 55825, 55826, 55827, 55827]
theorem window_holds_T_A_alt : window_T_A_alt.all (fun x => decide (x ≤ 66000)) = true := by decide
def window_T_P_alt : List Nat := [55863, 55862, 55856, 55852, 55848, 55845, 55844]
theorem window_holds_T_P_alt : window_T_P_alt.all (fun x => decide (x ≤ 66000)) = true := by decide
def window_T_x3_alt : List Nat := [55823, 55823, 55822, 55822, 55823, 55824, 55824]
theorem window_holds_T_x3_alt : window_T_x3_alt.all (fun x => decide (x ≤ 66000)) = true := by decide
def window_T_x10_alt : List Nat := [55840, 55838, 55831, 55827, 55824, 55823, 55822]
theorem window_holds_T_x10_alt : window_T_x10_alt.all (fun x => decide (x ≤ 66000)) = true := by decide
def windowRefit_alt : List Nat := [55816, 55817, 55820, 55822, 55824, 55826, 55826]
theorem window_holds_refit_alt : windowRefit_alt.all (fun x => decide (x ≤ 66000)) = true := by decide
-- [alt] the window points inside Arm A's band on TSS1's four-population pooled estimator: SPARC rms (T_A) and gamma x 1e6
def inBandRms_alt : List Nat := [55823, 55824, 55825, 55826, 55827, 55827]
def inBandGammaDn_alt : List Nat := [1192499, 1201249, 1205624, 1210624, 1216874, 1220624]
def inBandGammaUp_alt : List Nat := [1192500, 1201250, 1205625, 1210625, 1216875, 1220625]
theorem in_band_points_exist_alt : decide (0 < inBandRms_alt.length) = true := by decide
theorem all_lines_and_the_band_meet_alt : inBandRms_alt.all (fun x => decide (x ≤ 66000)) = true ∧ inBandGammaDn_alt.all (fun x => decide (1191700 ≤ x)) = true ∧ inBandGammaUp_alt.all (fun x => decide (x ≤ 1226700)) = true := by decide
-- [alt] INFORMATION (not in the graded word), n = 1: rows of TSS1's map with bins p >= 0.05, Park's line met, planets met, gamma in band
-- T* of these rows: 2.3714e-26, 2.9817e-26, 3.1623e-26
def n1Rms_alt : List Nat := [55836, 55836, 55836]
def n1Chi2_alt : List Nat := [13410, 12948, 12846]
def n1Park_alt : List Nat := [230, 284, 299]
def n1GammaDn_alt : List Nat := [1203749, 1216874, 1218124]
def n1GammaUp_alt : List Nat := [1203750, 1216875, 1218125]
theorem n1_rows_exist_alt : decide (0 < n1Rms_alt.length) = true := by decide
theorem n1_sparc_holds_on_every_tide_reading_alt : n1Rms_alt.all (fun x => decide (x ≤ 66000)) = true := by decide
theorem n1_bins_within_line_alt : n1Chi2_alt.all (fun x => decide (x ≤ 14067)) = true := by decide
theorem n1_park_line_met_alt : n1Park_alt.all (fun x => decide (x ≤ 1000)) = true := by decide
theorem n1_gamma_in_band_alt : n1GammaDn_alt.all (fun x => decide (1191700 ≤ x)) = true ∧ n1GammaUp_alt.all (fun x => decide (x ≤ 1226700)) = true := by decide
