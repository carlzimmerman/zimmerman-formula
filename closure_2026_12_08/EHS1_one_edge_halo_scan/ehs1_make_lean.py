#!/usr/bin/env python3
"""EHS1: write EHS1.lean (certificate: printed nsig and charges -> words, per footing, field and variant) and
EHS1_MUTATE.lean (one planted false number that changes a word), run lean on both, record exit codes.
Certifies the bookkeeping only, not the physics, the data or the code."""
import json, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "ehs1.json")))
FG = ["0.15", "0.2", "0.3", "0.4", "0.5", "0.6", "0.75", "0.9", "1.1", "1.3", "1.5"]; GR = ["G100", "G200", "G300", "G1M", "G3M"]
CODE = {"ONE EDGE FITS ALL FIVE GROUPS": 1, "FITS INSIDE 1.1 MPC ONLY": 2, "NO EDGE FITS": 3, "NOT EVALUABLE": 0}
SUP = {"WITHIN SUPPLY": 1, "EXCEEDS SUPPLY": 2}
def lean(mutate):
    L = ["-- EHS1: from the printed numbers (ehs1.json) to the words. Bookkeeping only.",
         "-- Rows: per f, nsig x 1000 for G100 G200 G300 G1M G3M; inside the line |n| <= 2000.",
         "-- Words: 1 ONE EDGE FITS ALL FIVE, 2 FITS INSIDE 1.1 MPC ONLY, 3 NO EDGE FITS, 0 NOT EVALUABLE; supply 1 WITHIN, 2 EXCEEDS.",
         "def inside (n : Int) : Bool := n.natAbs ≤ 2000",
         "def all5 : List Int → Bool | [a, b, c, d, e] => inside a && inside b && inside c && inside d && inside e | _ => false",
         "def in4 : List Int → Bool | [a, b, c, d, _] => inside a && inside b && inside c && inside d | _ => false",
         "def anyL (p : List Int → Bool) : List (List Int) → Bool | [] => false | r :: t => p r || anyL p t",
         "def word (ctl : Bool) (rows : List (List Int)) : Nat :=",
         "  if !ctl then 0 else if anyL all5 rows then 1 else if anyL in4 rows then 2 else 3",
         "def allLe (X : Int) : List Int → Bool | [] => true | q :: t => decide (q ≤ X) && allLe X t",
         "def supply (X : Int) (qs : List Int) : Nat := if allLe X qs then 1 else 2",
         f"def controls : Bool := {'true' if R['controls']['all_pass'] else 'false'}"]
    first = True
    for key, W in R["words"].items():
        f, g, var = key.split("|"); nm = f"{f}_{g.replace('.', 'p')}_{var}"
        rows = [[round(1000 * R["runs"][f"S|{key}|{fe}"]["groups"][gg]["nsig"]) for gg in GR] for fe in FG]
        if mutate and first:
            rows = [[0] * 5] + rows[1:] if W["word"] != "ONE EDGE FITS ALL FIVE GROUPS" else [[99999] * 5 for _ in rows]
            first = False
        X = round(100 * R["charges"][f][0]["X"]); qs = [round(100 * c["q"][f"{W['best_f']:g}"][g]) for c in R["charges"][f]]
        L.append(f"def rows_{nm} : List (List Int) := {rows}")
        L.append(f"theorem w_{nm} : word controls rows_{nm} = {CODE[W['word']]} := by decide")
        L.append(f"theorem s_{nm} : supply {X} {qs} = {SUP[W['supply_at_field']]} := by decide")
    return "\n".join(L) + "\n"
out = {}
for mut, name in ((False, "EHS1"), (True, "EHS1_MUTATE")):
    p = os.path.join(HERE, name + ".lean"); open(p, "w").write(lean(mut))
    r = subprocess.run(["/opt/homebrew/bin/lean", name + ".lean"], capture_output=True, text=True, cwd=HERE)
    txt = (r.stdout + r.stderr).strip(); open(os.path.join(HERE, name + "_lean.out"), "w").write(txt + f"\nexit {r.returncode}\n")
    out[name] = r.returncode; print(name, "exit", r.returncode)
print("certificate exit 0 and mutant exit 1:", out["EHS1"] == 0 and out["EHS1_MUTATE"] == 1)
