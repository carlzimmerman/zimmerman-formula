#!/usr/bin/env python3
"""WEB1: write WEB1.lean (certificate: printed group moves and row flags -> words, per reading and footing) and
WEB1_MUTATE.lean (the control gate flipped), run lean on both, record exit codes. Certifies the bookkeeping only,
not the physics, the data or the code."""
import json, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "web1_grade.json")))
FOOTS = ("canonical", "alt"); EN = {"canonical": "0.00016", "alt": "0.00011"}
CODE = {"NONLINEARITY CLOSES G11a": 1, "NONLINEARITY MOVES G11a": 2, "NONLINEARITY DOES NOT MOVE G11a": 3, "NOT EVALUABLE": 0}
def mv(d): return [round(1e6 * d[g]) for g in ("G100", "G200", "G300", "G1M", "G3M")]
def lean(mutate):
    L = ["-- WEB1: from the printed numbers (web1_grade.out) to the words, per reading and footing (primary e).",
         "-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.",
         "-- Words: 1 CLOSES, 2 MOVES, 3 DOES NOT MOVE, 0 NOT EVALUABLE. Moves in 1e-6 dex; line 20000 (0.02 dex).",
         "def big (n : Int) : Bool := decide (20000 ≤ n.natAbs)",
         "def anyB : List Bool → Bool | [] => false | b :: t => b || anyB t",
         "def word (ctl before after : Bool) (m : List Int) : Nat :=",
         "  if !ctl then 0 else if (!before && after) then 1 else if anyB (m.map big) then 2 else 3"]
    thms = []
    c = R["controls"]; ctl1 = all([c["K0"], c["K1"], c["K2"], bool(c["MUTATE"]), c["convergence"]["R1_n192"]["pass_"] is True])
    L.append(f"def ctl1 : Bool := {'true' if (ctl1 != mutate) else 'false'}")   # the mutant flips the control gate
    for f in FOOTS:
        r = R["reading1"][f"{f}|e{EN[f]}"]
        mA, mC = mv(r["moves_A"]), mv(r["moves_C"])
        mm = mA if max(map(abs, mA)) >= max(map(abs, mC)) else mC
        aft = (r["A"] if mm is mA else r["C"])["row_pass"]
        L.append(f"def m1_{f} : List Int := {mm}")
        thms.append(f"word ctl1 false {'true' if aft else 'false'} m1_{f} = {CODE[r['word']]}")
    L.append("theorem words : " + " ∧ ".join(thms) + " := by decide")
    return "\n".join(L) + "\n"
out = {}
for mut, name in ((False, "WEB1"), (True, "WEB1_MUTATE")):
    open(os.path.join(HERE, name + ".lean"), "w").write(lean(mut))
    r = subprocess.run(["/opt/homebrew/bin/lean", name + ".lean"], capture_output=True, text=True, cwd=HERE)
    txt = (r.stdout + r.stderr).strip(); open(os.path.join(HERE, name + "_lean.out"), "w").write(txt + f"\nexit {r.returncode}\n")
    out[name] = r.returncode; print(name, "exit", r.returncode)
print("certificate exit 0 and mutant exit 1:", out["WEB1"] == 0 and out["WEB1_MUTATE"] == 1)
