#!/usr/bin/env python3
"""G11R1: write G11R1.lean (printed numbers -> the three words, per footing) and G11R1_MUTATE.lean (one number flipped),
run lean on both, record exit codes in G11R1_lean.out / G11R1_MUTATE_lean.out. Certifies the word logic only, not the
physics, the data or the code."""
import json, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "g11r1.json")))
FOOTS = ("canonical", "alt")

def build(mutate):
    L = ["-- G11R1: from g11r1.json to the words. Certifies the word logic only, not the numbers or the physics.",
         "-- Words: reconciled 1 / not 0; record 1 ERRATUM CANDIDATE / 0 CORRECT AS FROZEN; joint 1 EXISTS / 0 DOES NOT.",
         "def allT : List Bool → Bool | [] => true | b :: t => b && allT t",
         "def anyT : List Bool → Bool | [] => false | b :: t => b || anyT t",
         "-- reconciled: every K0 passes",
         "def reconciled (k0 : List Bool) : Nat := if allT k0 then 1 else 0",
         "-- erratum: the counts swap moves some group by >= 20000 micro-dex (KRR1's MU1 line 0.02 dex)",
         "def erratum (moves : List Int) : Nat := if anyT (moves.map (fun m => decide (20000 ≤ m.natAbs))) then 1 else 0",
         "-- joint: some scaling passes the G11a grade (rowpass) and |Z_out| <= 2 (zout in micro-units)",
         "def jointOne (rowpass : Bool) (zout : Int) : Bool := rowpass && decide (zout.natAbs ≤ 2000000)",
         "def joint (l : List (Bool × Int)) : Nat := if anyT (l.map (fun p => jointOne p.1 p.2)) then 1 else 0"]
    k0 = [v["pass_"] for k, v in R["checks"].items() if k.startswith("K0_")]
    rec = 1 if all(k0) else 0                       # the word from the real numbers
    if mutate: k0 = [not k0[0]] + k0[1:]           # the mutant flips one K0 flag; the stated word must then fail
    L.append(f"def k0 : List Bool := [{', '.join('true' if x else 'false' for x in k0)}]")
    L.append(f"theorem t_rec : reconciled k0 = {rec} := by decide")
    for f in FOOTS:
        W0, W1 = R["walk"][f]["W0"], R["walk"][f]["W1"]
        mv = [round(1e6 * (W1[g]["logA"] - W0[g]["logA"])) for g in ("G100", "G200", "G300", "G1M", "G3M")]
        e = 1 if any(abs(m) >= 20000 for m in mv) else 0
        L.append(f"def mv_{f} : List Int := {mv}")
        L.append(f"theorem t_err_{f} : erratum mv_{f} = {e} := by decide")
        for ch in ("W1", "W0"):
            pts = []
            for sc in ("L", "T"):
                for key in ("joint", "G11a_constrained", "G11a_nnls"):
                    J = R["joint"][f"{ch}|{sc}|{f}"][key]; pts.append((J["grade"]["row_pass"], round(1e6 * J["Z_out"])))
            j = 1 if any(p and abs(z) <= 2000000 for p, z in pts) else 0
            L.append(f"def pts_{ch}_{f} : List (Bool × Int) := [{', '.join(f'({str(p).lower()}, {z})' for p, z in pts)}]")
            L.append(f"theorem t_joint_{ch}_{f} : joint pts_{ch}_{f} = {j} := by decide")
    return "\n".join(L) + "\n"

for name, mut in (("G11R1", False), ("G11R1_MUTATE", True)):
    p = os.path.join(HERE, name + ".lean"); open(p, "w").write(build(mut))
    r = subprocess.run(["lean", p], capture_output=True, text=True)
    open(os.path.join(HERE, name + "_lean.out"), "w").write((r.stdout + r.stderr).replace(HERE + os.sep, "") + f"exit {r.returncode}\n")
    print(name, "exit", r.returncode)
