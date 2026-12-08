# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA18: writes PA18.lean and PA18_MUTATE.lean from pa18_stage2.json (masses in meV, ratios x 1000, rounded).

  python3 -I -B pa18_make_lean.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
BANNER = "-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
s2 = json.load(open(os.path.join(HERE, "pa18_stage2.json")))
I = lambda x: int(round(1000 * x))
FEET = ["canonical", "alt"]; ROWS = ["K", "G", "C"]; EDGES = ["m_high", "m_low"]; XI = ["xi=1", "xi_N"]
w = lambda f, r: s2["per_foot"][f][r]["W1"]["P4"]["i_U"]
lst = lambda xs: "[" + ", ".join(str(x) for x in xs) + "]"
lo = lst(I(w(f, r)["m_low"]) for f in FEET for r in ROWS)
hi = lst(I(w(f, r)["m_high"]) for f in FEET for r in ROWS)
for f in FEET:                                    # W2 does not depend on the elliptical row: rows G and C must agree
    for e in EDGES:
        a, b = (s2["per_foot"][f][r]["rest"]["edges"][e] for r in ("G", "C"))
        assert abs(a["R_median"] - b["R_median"]) < 1e-12 and all(abs(a["xi"][x]["S"] - b["xi"][x]["S"]) < 1e-12 for x in XI)
ed = lambda f, e: s2["per_foot"][f]["G"]["rest"]["edges"][e]
need = lst(I(ed(f, e)["R_median"]) for f in FEET for e in EDGES for x in XI)
supp = lst(I(ed(f, e)["xi"][x]["S"]) for f in FEET for e in EDGES for x in XI)
dn = lst(I(s2["per_foot"][f]["G"]["rest"]["radiation"][x]["dNeff"]) for f in FEET for e in EDGES for x in XI)
words = [ed(f, e)["xi"][x]["W2"].startswith("BUDGET SUPPLIES") for f in FEET for e in EDGES for x in XI]
body = f"""{BANNER}
-- PA18: the lane's words from its integer tables (written by pa18_make_lean.py from pa18_stage2.json).
-- Masses in meV, ratios x 1000. kappa = 1/2 and 5.41 FITTED. A pass would not be an adoption. Adopts nothing.
-- W1, PA5's one-mass rule on the primary reading: order [canonical K, G, C, alt K, G, C].
def mLow : List Int := {lo}
def mHigh : List Int := {hi}
def window (i : Nat) : Bool := decide (mLow.getD i 0 ≤ mHigh.getD i 0)
theorem kroupa_control_pulls_apart : (window 0 || window 3) = false := by decide
theorem measured_rows_have_a_window : (window 1 && window 2 && window 4 && window 5) = true := by decide
-- W2 and W3: order [canonical (m_high, xi 1), (m_high, xi_N), (m_low, xi 1), (m_low, xi_N), then alt the same].
-- need = the median over X-COP of M_f / M_b at the outermost point; supply = 5.41 m / m_abund(xi); dNeff = xi^4.
def need : List Int := {need}
def supply : List Int := {supp}
def dNeff : List Int := {dn}
def radLimit : Int := 300
def supplies (i : Nat) : Bool := decide (need.getD i 0 ≤ supply.getD i 0)
def radOK (i : Nat) : Bool := decide (dNeff.getD i 0 ≤ radLimit)
theorem budget_supplies_only_at_the_top_edge_warm :
    ((List.range 8).map supplies) = {lst(str(b).lower() for b in words)} := by decide
theorem radiation_met_only_cool : ((List.range 8).map radOK) = [false, true, false, true, false, true, false, true] := by decide
-- the stop: no edge and temperature has the budget supplied and the radiation limit met together, on either footing
theorem no_cell_has_budget_and_radiation : (List.range 8).all (fun i => !(supplies i && radOK i)) = true := by decide
"""
open(os.path.join(HERE, "PA18.lean"), "w").write(body)
open(os.path.join(HERE, "PA18_MUTATE.lean"), "w").write(body + "\n-- PLANTED FALSE: the budget supplied at the top edge at the radiation limit's temperature (canonical). Must not compile.\ntheorem planted_budget_supplies_cool : supplies 1 = true := by decide\n")
print("mLow", lo, "mHigh", hi); print("need", need, "supply", supp, "dNeff", dn, words)
