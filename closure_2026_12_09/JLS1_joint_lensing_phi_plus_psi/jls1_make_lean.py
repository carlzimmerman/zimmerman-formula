#!/usr/bin/env python3
"""JLS1: write JLS1.lean (certificate: printed row flags and moves -> words; card rows -> tallies, per candidate and footing)
and JLS1_MUTATE.lean (one tally entry flipped), run lean on both, record exit codes. Certifies the bookkeeping only, not the
physics, the data or the code."""
import json, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(os.path.join(HERE, "jls1_grade.json")))
FOOTS = ("canonical", "alt"); GR = ("G100", "G200", "G300", "G1M", "G3M")
CODE = {"CLOSES G11a AND G13a": 1, "CLOSES ONE (G11a)": 2, "CLOSES ONE (G13a)": 3, "DOES NOT MOVE": 5, "NOT EVALUABLE": 0}
def code(w): return 4 if w.startswith("MOVES") else CODE[w]
RW = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3}
def lean(mutate):
    L = ["-- JLS1: from the printed numbers (jls1_grade.out) to the words and the card tallies, per candidate and footing.",
         "-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.",
         "-- Words: 1 CLOSES BOTH, 2 CLOSES ONE (G11a), 3 CLOSES ONE (G13a), 4 MOVES, 5 DOES NOT MOVE, 0 NOT EVALUABLE.",
         "-- Moves: G11a group logA changes in 1e-6 dex (line 20000); G13a Z_out change in 1e-6 (line 200000).",
         "def bigD (n : Int) : Bool := decide (20000 ≤ n.natAbs)",
         "def bigZ (n : Int) : Bool := decide (200000 ≤ n.natAbs)",
         "def anyB : List Bool → Bool | [] => false | b :: t => b || anyB t",
         "def word (ctl p11 p13 : Bool) (m : List Int) (dz : Int) : Nat :=",
         "  if !ctl then 0 else if p11 && p13 then 1 else if p11 then 2 else if p13 then 3",
         "  else if anyB (m.map bigD) || bigZ dz then 4 else 5",
         "def cnt (k : Nat) : List Nat → Nat | [] => 0 | x :: t => (if x = k then 1 else 0) + cnt k t",
         "def tally (c : List Nat) : List Nat := [cnt 0 c, cnt 1 c, cnt 2 c, cnt 3 c]"]
    rec = R["record"]; thms = []; first = True
    for k, (name, per) in enumerate(R["candidates"].items()):
        for f in FOOTS:
            pt = per[f]; hk = "h0672" if f == "canonical" else "h0686"
            m = [round(1e6 * (pt["g11"]["groups"][g]["logA"] - rec["g11"][f]["groups"][g]["logA"])) for g in GR]
            dz = round(1e6 * (pt["Zout"] - rec["g13"][hk]["out"])); nm = f"c{k}_{f}"
            L.append(f"def m_{nm} : List Int := {m}")
            ctl = 'true' if pt["evaluable"] else 'false'  # per point: the controls bearing on this candidate's rows (D3)
            thms.append(f"word {ctl} {'true' if pt['g11']['row_pass'] else 'false'} {'true' if pt['g13_pass'] else 'false'} m_{nm} ({dz}) = {code(pt['word'])}")
            rows = [RW[v] for v in pt["card_formB"]["rows"].values()]; t = list(pt["card_formB"]["tally"])
            if mutate and first: t[0] += 1; first = False
            L.append(f"def card_{nm} : List Nat := {rows}")
            thms.append(f"tally card_{nm} = {t}")
    for i in range(0, len(thms), 12):
        L.append(f"theorem words_{i // 12} : " + " ∧ ".join(thms[i:i + 12]) + " := by decide")
    return "\n".join(L) + "\n"
out = {}
for mut, name in ((False, "JLS1"), (True, "JLS1_MUTATE")):
    open(os.path.join(HERE, name + ".lean"), "w").write(lean(mut))
    r = subprocess.run(["lean", name + ".lean"], capture_output=True, text=True, cwd=HERE)
    txt = (r.stdout + r.stderr).strip(); open(os.path.join(HERE, name + "_lean.out"), "w").write(txt + f"\nexit {r.returncode}\n")
    out[name] = r.returncode; print(name, "exit", r.returncode)
print("certificate exit 0 and mutant exit 1:", out["JLS1"] == 0 and out["JLS1_MUTATE"] == 1)
