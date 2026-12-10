#!/usr/bin/env python3
"""GPC1: write GPC1.lean (printed numbers -> the G11a-DATA word per footing and side) and GPC1_MUTATE.lean (one pass
flag flipped, the stated word must then fail), run lean on both, record exit codes. Certifies the word logic only."""
import json, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "gpc1.json")))
WN = {"DOES NOT MOVE": 0, "PARTIAL": 1, "CLOSES": 2, "NOT EVALUABLE": 3}

def build(mutate):
    L = ["-- GPC1: from gpc1.json to the words. Word codes: 0 DOES NOT MOVE, 1 PARTIAL, 2 CLOSES, 3 NOT EVALUABLE.",
         "def anyT : List Bool → Bool | [] => false | b :: t => b || anyT t",
         "def allT : List Bool → Bool | [] => true | b :: t => b && allT t",
         "-- moved: G1M toward 0 by >= 20000 micro-dex, or chi2 ratio <= 0.8 (in milli-units: <= 800)",
         "def moved (l : List (Int × Nat)) : Bool := anyT (l.map (fun p => decide (20000 ≤ p.1) || decide (p.2 ≤ 800)))",
         "def word (ctrl : Bool) (closes hot : List Bool) (mv : List (Int × Nat)) : Nat :=",
         "  if !ctrl then 3 else if anyT closes then 2 else if anyT hot || moved mv then 1 else 0"]
    ctrl = all(v["pass_"] for v in R["checks"].values())
    L.append(f"def ctrl : Bool := {'true' if ctrl else 'false'}")
    first = True
    for key, w in R["words"].items():
        n = key.replace("|", "_")
        cl = [True] * len(w.get("closes", [])) or [False]
        hot = [True] * len(w.get("hot_passes", [])) or [False]
        mv = [(round(1e6 * x["dG1M_toward0"]), max(0, round(1e3 * x["chi2_ratio"]))) for x in w.get("moves", [])]
        if mutate and first:
            cl = [False] * len(cl) if any(cl) else [True]; first = False   # flips the CLOSES flag of the first row
        L.append(f"def cl_{n} : List Bool := [{', '.join('true' if b else 'false' for b in cl)}]")
        L.append(f"def hot_{n} : List Bool := [{', '.join('true' if b else 'false' for b in hot)}]")
        L.append(f"def mv_{n} : List (Int × Nat) := [{', '.join(f'({a}, {b})' for a, b in mv)}]")
        L.append(f"theorem t_{n} : word ctrl cl_{n} hot_{n} mv_{n} = {WN[w['word']]} := by decide")
    return "\n".join(L) + "\n"

for name, mut in (("GPC1", False), ("GPC1_MUTATE", True)):
    p = os.path.join(HERE, name + ".lean"); open(p, "w").write(build(mut))
    r = subprocess.run(["lean", p], capture_output=True, text=True)
    open(os.path.join(HERE, name + "_lean.out"), "w").write((r.stdout + r.stderr).replace(HERE + os.sep, "") + f"exit {r.returncode}\n")
    print(name, "exit", r.returncode)
