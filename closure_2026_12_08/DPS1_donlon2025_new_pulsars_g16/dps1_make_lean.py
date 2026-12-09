#!/usr/bin/env python3
"""DPS1: writes DPS1.lean and DPS1_MUTATE.lean from dps1_grade.json (p x 1e6, rounded toward the word NOT read:
up for cells read EXCLUDED, down for cells read NOT EXCLUDED). python3 -I dps1_make_lean.py
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
g = json.load(open(os.path.join(HERE, "dps1_grade.json")))
P = g["PRIMARY|printed errors"]; O = g["orbital only (calibration-independent)|printed errors"]
up = lambda ps: "[" + ", ".join(str(math.ceil(p * 1e6)) for p in ps) + "]"
dn = lambda ps: "[" + ", ".join(str(math.floor(p * 1e6)) for p in ps) + "]"
def body(mutant):
    s = ["-- DPS1: kill-only words from the integer table (p x 1e6; line 2700 = p 0.0027). Written by dps1_make_lean.py",
         "-- from dps1_grade.json. Certifies the step from the quoted p values to the words only. kappa = 1/2 FITTED. Adopts nothing.",
         "def pLine : Int := 2700"]
    for f in ("canonical", "alt"):
        for r in ("RMv", "RMphi", "EF", "H"):
            s.append(f"def {r}_{f} : List Int := {up(P[f][r]['p'])}")
        s.append(f"def orbEF_{f} : List Int := {dn(O[f]['EF']['p'])}")
    s.append("def excl (xs : List Int) : Bool := xs.all (fun p => decide (p < pLine))")
    for f in ("canonical", "alt"):
        s.append(f"theorem bracket_excluded_{f} : (excl RMv_{f} && excl RMphi_{f} && excl EF_{f}) = true := by decide")
        s.append(f"theorem halo_excluded_{f} : excl H_{f} = true := by decide   -- with the bracket: FAILS, SHARED FAIL")
        s.append(f"theorem orbital_subset_EF_not_excluded_{f} : orbEF_{f}.all (fun p => decide (p ≥ pLine)) = true := by decide")
    if mutant:
        s.append("-- planted false: the exact field NOT excluded on the canonical word set")
        s.append("theorem planted_false : EF_canonical.all (fun p => decide (p ≥ pLine)) = true := by decide")
    return "\n".join(s) + "\n"
open(os.path.join(HERE, "DPS1.lean"), "w").write(body(False))
open(os.path.join(HERE, "DPS1_MUTATE.lean"), "w").write(body(True))
