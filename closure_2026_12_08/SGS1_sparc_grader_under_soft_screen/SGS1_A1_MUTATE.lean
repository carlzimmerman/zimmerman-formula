-- SGS1 addendum A1: at the n = 1 rows that earn the joined line, the pooled estimator is inside Arm A's band on the four
-- populations and on the 16, Park's Cassini line is met and DR4's bins are within their line (p >= 0.05, chi2 <= 14.067).
-- Written by sgs1_a1_make_lean.py from sgs1_a1.json. kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
-- The screen is a field-zeroing template with a fitted T* and a chosen n; it is not derived from an action.
-- [canonical] rows (T* in s^-2): 3.6517e-26, 4.2170e-26
def s4Dn_canonical : List Nat := [1168749, 1176249]
def s4Up_canonical : List Nat := [1168750, 1176250]
def extDn_canonical : List Nat := [1169531, 1176406]
def extUp_canonical : List Nat := [1169532, 1176407]
def park_canonical : List Nat := [293, 333]
def chi2_canonical : List Nat := [11938, 11441]
theorem rows_exist_canonical : decide (0 < s4Dn_canonical.length) = true := by decide
theorem band_on_four_populations_canonical : s4Dn_canonical.all (fun x => decide (1161400 ≤ x)) = true ∧ s4Up_canonical.all (fun x => decide (x ≤ 1181400)) = true := by decide
theorem band_on_sixteen_populations_canonical : extDn_canonical.all (fun x => decide (1161400 ≤ x)) = true ∧ extUp_canonical.all (fun x => decide (1181400 < x)) = true := by decide
theorem park_line_met_canonical : park_canonical.all (fun x => decide (x ≤ 1000)) = true := by decide
theorem bins_within_line_canonical : chi2_canonical.all (fun x => decide (x ≤ 14067)) = true := by decide
-- [alt] rows (T* in s^-2): 2.9817e-26, 3.1623e-26
def s4Dn_alt : List Nat := [1216874, 1218124]
def s4Up_alt : List Nat := [1216875, 1218125]
def extDn_alt : List Nat := [1193437, 1199062]
def extUp_alt : List Nat := [1193438, 1199063]
def park_alt : List Nat := [284, 299]
def chi2_alt : List Nat := [12948, 12846]
theorem rows_exist_alt : decide (0 < s4Dn_alt.length) = true := by decide
theorem band_on_four_populations_alt : s4Dn_alt.all (fun x => decide (1191700 ≤ x)) = true ∧ s4Up_alt.all (fun x => decide (x ≤ 1226700)) = true := by decide
theorem band_on_sixteen_populations_alt : extDn_alt.all (fun x => decide (1191700 ≤ x)) = true ∧ extUp_alt.all (fun x => decide (x ≤ 1226700)) = true := by decide
theorem park_line_met_alt : park_alt.all (fun x => decide (x ≤ 1000)) = true := by decide
theorem bins_within_line_alt : chi2_alt.all (fun x => decide (x ≤ 14067)) = true := by decide
