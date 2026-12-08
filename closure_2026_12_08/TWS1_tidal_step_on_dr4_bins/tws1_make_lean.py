"""TWS1: writes TWS1.lean and TWS1_MUTATE.lean from tws1_stage2.json (chi2 x 10^4, rounded to nearest).

  python3 -I -B tws1_make_lean.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "tws1_stage2.json"))); L = J["lean_ints"]; G = J["graded"]
FEET = ["canonical", "alt"]; I = lambda x: int(round(1e4 * x)); lst = lambda xs: "[" + ", ".join(str(x) for x in xs) + "]"
crit = L["canonical"]["crit95_7dof_x1e4"]; assert crit == L["alt"]["crit95_7dof_x1e4"]
step = [L[f]["chi2_STEP_x1e4"] for f in FEET]
d = {X: [L[f]["Delta_x1e4"][X] for f in FEET] for X in ("BARE", "NEWTON", "SMOOTH")}
scan = {f: [I(x) for x in G[f]["scan"]["chi2"]] for f in FEET}
v2 = [I(G[f]["variants"]["V2"]["chi2"]) for f in FEET]; v1 = [I(G[f]["variants"]["V1"]["chi2"]) for f in FEET]
for f in FEET:
    w = L[f]["words"]; assert w["F1"] == "STEP DOES NOT FIT THE BINS" and w["F2_BARE"] == "STEP PREFERRED" and w["F2_NEWTON"] == "STEP PREFERRED" and w["F2_SMOOTH"] == "SMOOTH PREFERRED"
body = f"""-- TWS1: the lane's words from its integer tables (written by tws1_make_lean.py from tws1_stage2.json).
-- chi2 x 10^4 on DR4's seven registered separation bins; order [canonical, alt]. The footings are never pooled.
-- kappa = 1/2 and 5.41 FITTED. Changes no gate word. Adopts nothing.
-- crit = the chi-square value with survival probability 0.05 at 7 degrees of freedom (a numerical input, x 10^4).
def crit : Int := {crit}
def chi2Step : List Int := {lst(step)}
-- F1: STEP DOES NOT FIT THE BINS on both footings (chi2 above the 0.05 line)
theorem step_does_not_fit_canonical : crit < chi2Step.getD 0 0 := by decide
theorem step_does_not_fit_alt : crit < chi2Step.getD 1 0 := by decide
-- F2: Delta = chi2_STEP - chi2_X, the line is 4 (x 10^4)
def dBare : List Int := {lst(d["BARE"])}
def dNewton : List Int := {lst(d["NEWTON"])}
def dSmooth : List Int := {lst(d["SMOOTH"])}
theorem step_preferred_over_bare : dBare.all (fun x => decide (x ≤ -40000)) = true := by decide
theorem step_preferred_over_newton : dNewton.all (fun x => decide (x ≤ -40000)) = true := by decide
theorem smooth_preferred_over_step : dSmooth.all (fun x => decide (40000 ≤ x)) = true := by decide
-- information rows: no point of TWR1's window grid has the step under the 0.05 line, and neither variant does
def scanCanonical : List Int := {lst(scan["canonical"])}
def scanAlt : List Int := {lst(scan["alt"])}
theorem no_window_point_fits : (scanCanonical ++ scanAlt).all (fun x => decide (crit < x)) = true := by decide
def v1 : List Int := {lst(v1)}
def v2 : List Int := {lst(v2)}
theorem variants_do_not_fit : (v1 ++ v2).all (fun x => decide (crit < x)) = true := by decide
theorem grid_sizes : scanCanonical.length = {len(scan["canonical"])} ∧ scanAlt.length = {len(scan["alt"])} := by decide
"""
open(os.path.join(HERE, "TWS1.lean"), "w").write(body)
open(os.path.join(HERE, "TWS1_MUTATE.lean"), "w").write(body + "\n-- PLANTED FALSE: the step fits the bins on the canonical footing. Must not compile.\ntheorem planted_step_fits_canonical : chi2Step.getD 0 0 ≤ crit := by decide\n")
print("crit", crit, "step", step, d, "scan min", min(scan["canonical"]), min(scan["alt"]), "v1", v1, "v2", v2)
