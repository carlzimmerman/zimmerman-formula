#!/usr/bin/env python3
"""KLC1: writes KLC1.lean and KLC1_MUTATE.lean from klc1.json (the word arithmetic only: Z values in 1e-6, line |Z| <= 2,
word per footing, FRAGILE list, controls). The MUTATE file claims the canonical primary word is the other one; it must
fail. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "klc1.json")))
HH = ("h0672", "h0686"); FEET = ("canonical", "alt")
def q(z): return int(round(z * 1e6))
def pair(z): return f"({q(z['h0672'])}, {q(z['h0686'])})"
L = ["/- KLC1 (G13a form B on PRX1's D13-B, KiDS-Legacy): the word arithmetic of klc1.json. Certifies the bookkeeping only",
     "(line |Z| <= 2 in both h cells, word per footing, FRAGILE logic, controls as booleans), not the numbers, data or code.",
     "Z in 1e-6 (h 0.672, h 0.686). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. -/", "namespace KLC1", "",
     "def line : Int := 2000000", "def cellPass (z : Int) : Bool := decide (z ≤ line ∧ -line ≤ z)",
     "def pass (p : Int × Int) : Bool := cellPass p.1 && cellPass p.2", "-- word codes: 1 PASSES, -1 FAILS", "def word (p : Int × Int) : Int := if pass p then 1 else -1", ""]
TH = []
for ft in FEET:
    c = ft[:3]; z = R["primary"][ft]["Z"]; L.append(f"def {c}P : Int × Int := {pair(z)}")
    w = 1 if R["primary"][ft]["word"] == "PASSES" else -1
    TH.append(f"theorem {c}_primary_word : word {c}P = {w} := by decide")
    for n, v in R["variants"].items():
        L.append(f"def {c}{n} : Int × Int := {pair(v[ft]['Z'])}")
    fr = R["fragile"][ft]
    flips = " ∧ ".join(f"word {c}{n} ≠ word {c}P" for n in fr) if fr else None
    keeps = " ∧ ".join(f"word {c}{n} = word {c}P" for n in R["variants"] if n not in fr)
    if flips: TH.append(f"theorem {c}_fragile_flips : {flips} := by decide")
    if keeps: TH.append(f"theorem {c}_variants_keep : {keeps} := by decide")
C = R["controls"]
L.append(""); L.append("def controls : List Bool := [" + ", ".join("true" if C[k] else "false" for k in sorted(C)) + "]  -- " + ", ".join(sorted(C)))
TH.append(f"theorem controls_state : controls.all id = {'true' if all(C.values()) else 'false'} := by decide")
L += [""] + TH + ["", "end KLC1", ""]
open(os.path.join(HERE, "KLC1.lean"), "w").write("\n".join(L))
w0 = 1 if R["primary"]["canonical"]["word"] == "PASSES" else -1
M = [l.replace(f"theorem can_primary_word : word canP = {w0} := by decide", f"theorem can_primary_word : word canP = {-w0} := by decide  -- MUTANT: canonical word flipped") for l in L]
M[0] = "/- KLC1_MUTATE: one planted-false statement (canonical primary word flipped); must fail.\n" + M[0][2:]
assert M != L
open(os.path.join(HERE, "KLC1_MUTATE.lean"), "w").write("\n".join(M))
print("wrote KLC1.lean and KLC1_MUTATE.lean")
