# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA19: writes PA19.lean and PA19_MUTATE.lean from pa19_stage2.json. Ratios x 1000 as naturals, rounded against the
claim: c0 and the needs down, the supply up. The claim floor > 0.3 is c0^3 (R / S)^4 > 0.027 (no fractional powers).

  python3 -I -B pa19_make_lean.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
BANNER = "-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
s2 = json.load(open(os.path.join(HERE, "pa19_stage2.json")))
dn = lambda x: int(math.floor(1000 * x)); up = lambda x: int(math.ceil(1000 * x))
lst = lambda xs: "[" + ", ".join(str(x) for x in xs) + "]"
FEET = ["canonical", "alt"]; names = sorted(s2["per_foot"]["canonical"]["per_cluster"])
P18 = json.load(open(os.path.join(HERE, "..", "PA18_light_fermion_regrade_measured_ellipticals", "pa18_stage2.json")))
R = lambda f: P18["per_foot"][f]["G"]["rest"]["edges"]["m_high"]["R"]
c0 = dn(s2["c0"]); S = {f: up(s2["per_foot"][f]["S1"]) for f in FEET}; med = {f: dn(s2["per_foot"][f]["R_median"]) for f in FEET}
need = {f: [dn(R(f)[k]) for k in names] for f in FEET}
body = f"""{BANNER}
-- PA19: the lane's words from its integer tables (written by pa19_make_lean.py from pa19_stage2.json and PA18's
-- stage 2 json). Ratios x 1000, rounded against the claim (c0 and the needs down, the supply up).
-- kappa = 1/2 and 5.41 FITTED. A pass would not be an adoption. Adopts nothing.
-- Floor: Delta N_floor = c0 (R / S)^(4/3). Floor > 0.3 is c0^3 (R / S)^4 > 0.027, that is c0^3 R^4 > 27000000 S^4.
def c0 : Nat := {c0}
def above (r s : Nat) : Bool := decide (27000000 * s ^ 4 < c0 ^ 3 * r ^ 4)
-- the filled sea carries less radiation than the thermal shape (c0 < 1)
theorem sea_below_thermal : c0 < 1000 := by decide
-- F1: the median need over the seven X-COP clusters, supply at the window's top, [canonical, alt]
def medNeed : List Nat := {lst(med[f] for f in FEET)}
def supply : List Nat := {lst(S[f] for f in FEET)}
theorem floor_exceeds_limit_canonical : above (medNeed.getD 0 0) (supply.getD 0 0) = true := by decide
theorem floor_exceeds_limit_alt : above (medNeed.getD 1 0) (supply.getD 1 0) = true := by decide
-- F2: each cluster's own need, order {names}
def needCanonical : List Nat := {lst(need["canonical"])}
def needAlt : List Nat := {lst(need["alt"])}
theorem all_seven_above_canonical : needCanonical.all (fun r => above r (supply.getD 0 0)) = true := by decide
theorem all_seven_above_alt : needAlt.all (fun r => above r (supply.getD 1 0)) = true := by decide
theorem seven_clusters : needCanonical.length = 7 ∧ needAlt.length = 7 := by decide
"""
open(os.path.join(HERE, "PA19.lean"), "w").write(body)
least = min(need["alt"])
open(os.path.join(HERE, "PA19_MUTATE.lean"), "w").write(body + f"\n-- PLANTED FALSE: the least demanding cluster on the alt footing has its floor within the limit. Must not compile.\ntheorem planted_least_cluster_within_limit : above {least} (supply.getD 1 0) = false := by decide\n")
print("c0", c0, "median", med, "supply", S); print("needs", need, "least alt", least)
