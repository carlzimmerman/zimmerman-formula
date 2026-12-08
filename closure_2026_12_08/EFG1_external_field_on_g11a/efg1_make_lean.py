#!/usr/bin/env python3
"""EFG1: write EFG1.lean (certificate: printed numbers -> words, per footing) and EFG1_MUTATE.lean (one number flipped),
run lean on both, record exit codes. Certifies the bookkeeping only, not the physics, the data or the code."""
import json, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "efg1.json")))
BR = ["0.005", "0.01", "0.02", "0.03", "0.05"]; FOOTS = ("canonical", "alt")
CODE = {"EFE TURNS G11a": 1, "EFE CUTS THE OUTER ONLY": 2, "EFE RAISES THE INNER ONLY": 3, "EFE DOES NOT HELP": 4, "NOT EVALUABLE": 0}
def ilist(f, gg, mutate=False):
    v = [round(1000 * R["runs"][f"R1|{f}|g{g}"]["groups"][gg]["nsig"]) for g in BR]
    if mutate:                    # the mutant moves both bands at g_ext 0.05: onto the data, or far out if the word is TURNS
        v[-1] = 99999 if R["words"][f]["reading1_GRADED"] == "EFE TURNS G11a" else 0
    return v
def lean(mutate):
    L = ["-- EFG1: from the printed numbers (efg1.out, Reading 1, CENTRAL) to the words, per footing.",
         "-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.",
         "-- Words: 1 TURNS, 2 CUTS THE OUTER ONLY, 3 RAISES THE INNER ONLY, 4 DOES NOT HELP, 0 NOT EVALUABLE.",
         "-- Band offsets in sigma x 1000 at g_ext/a0 = 0.005, 0.01, 0.02, 0.03, 0.05; inside the line: |n| <= 2000.",
         "def inside (n : Int) : Bool := n.natAbs ≤ 2000",
         "def anyB : List Bool → Bool | [] => false | b :: t => b || anyB t",
         "def zipIn : List Int → List Int → List Bool | a :: s, b :: t => (inside a && inside b) :: zipIn s t | _, _ => []",
         "def word (ctl : Bool) (g1 g3 : List Int) : Nat :=",
         "  if !ctl then 0 else if anyB (zipIn g1 g3) then 1 else if anyB (g3.map inside) then 2",
         "  else if anyB (g1.map inside) then 3 else 4",
         f"def controls : Bool := {'true' if R['log'][-1].find('controls all pass: True') >= 0 else 'false'}"]
    thms = []
    for f in FOOTS:
        g1, g3 = ilist(f, "G1M", mutate and f == "canonical"), ilist(f, "G3M", mutate and f == "canonical")
        L.append(f"def g1_{f} : List Int := {g1}")
        L.append(f"def g3_{f} : List Int := {g3}")
        thms.append(f"word controls g1_{f} g3_{f} = {CODE[R['words'][f]['reading1_GRADED']]}")
    L.append("theorem words : " + " ∧ ".join(thms) + " := by decide")
    return "\n".join(L) + "\n"
out = {}
for mut, name in ((False, "EFG1"), (True, "EFG1_MUTATE")):
    p = os.path.join(HERE, name + ".lean"); open(p, "w").write(lean(mut))
    r = subprocess.run(["/opt/homebrew/bin/lean", name + ".lean"], capture_output=True, text=True, cwd=HERE)
    txt = (r.stdout + r.stderr).strip(); open(os.path.join(HERE, name + "_lean.out"), "w").write(txt + f"\nexit {r.returncode}\n")
    out[name] = r.returncode; print(name, "exit", r.returncode)
print("certificate exit 0 and mutant exit 1:", out["EFG1"] == 0 and out["EFG1_MUTATE"] == 1)
