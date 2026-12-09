"""Writes MUT1.lean (bookkeeping certificate from mut1_main.json) and MUT1_MUTATE.lean (a member planted at 17/0/0/0,
which must make the word's theorem fail).  Lean checks the bookkeeping (tallies, funnel arithmetic, the word's
condition over every carded tally the runs stored), not the physics."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "mut1_main.json")))
CODE = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3}
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
def lst(xs): return "[" + ", ".join(str(x) for x in xs) + "]"
def write(path, plant):
    L = ["-- MUT1 bookkeeping, written by mut1_lean.py from mut1_main.json. Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.",
         "-- Lean checks the funnel arithmetic, the tallies and the word's condition, not the physics.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
         "def beats (t : Nat × Nat × Nat × Nat) : Bool := t.1 ≥ 11 && t.2.1 ≤ 5 && t.2.2.2 == 0",
         "def full17 (t : Nat × Nat × Nat × Nat) : Bool := t == (17, 0, 0, 0)",
         "def tup (l : List Nat) : Nat × Nat × Nat × Nat := (count 0 l, count 1 l, count 2 l, count 3 l)"]
    for f, S in R["footings"].items():
        F = f.capitalize(); E = S["evolved"]; N = S["null"]
        tl = sorted({tuple(json.loads(k.replace("(", "[").replace(")", "]"))) for k in E["hist"]}, reverse=True)
        if plant: tl = [(17, 0, 0, 0)] + tl
        best = [CODE[S["best"]["result"]["row"][g]] for g in ROWS]; bt = tuple(S["best"]["result"]["tally"])
        fu, fn = E["funnel"], N["funnel"]
        L += [f"def tallies{F} : List (Nat × Nat × Nat × Nat) := [" + ", ".join(f"({a}, {b}, {c}, {d})" for a, b, c, d in tl) + "]",
              f"def best{F} : List Nat := {lst(best)}",
              f"def funnel{F} : List Nat := {lst([fu['total'], fu['stop_i'], fu['stop_ii'], fu['stop_iii'], fu['stop_iv'], fu['card']])}",
              f"def null{F} : List Nat := {lst([fn['total'], fn['stop_i'], fn['stop_ii'], fn['stop_iii'], fn['stop_iv'], fn['card']])}",
              f"theorem best_tally_{f} : tup best{F} = ({bt[0]}, {bt[1]}, {bt[2]}, {bt[3]}) := by decide",
              f"theorem best_in_list_{f} : (tallies{F}.any (fun t => t == tup best{F})) = true := by decide",
              f"theorem funnel_adds_{f} : funnel{F}.getD 0 0 = funnel{F}.getD 1 0 + funnel{F}.getD 2 0 + funnel{F}.getD 3 0 + funnel{F}.getD 4 0 + funnel{F}.getD 5 0 := by decide",
              f"theorem null_adds_{f} : null{F}.getD 0 0 = null{F}.getD 1 0 + null{F}.getD 2 0 + null{F}.getD 3 0 + null{F}.getD 4 0 + null{F}.getD 5 0 := by decide",
              f"theorem no_full_card_{f} : (tallies{F}.all (fun t => !full17 t)) = true := by decide"]
        if S["n_beats"] == 0:
            L.append(f"theorem no_member_beats_{f} : (tallies{F}.all (fun t => !beats t)) = true := by decide")
        else:
            L.append(f"theorem a_member_beats_{f} : (tallies{F}.any (fun t => beats t)) = true := by decide")
            if plant: L.append(f"theorem planted_breaks_{f} : (tallies{F}.all (fun t => t.1 ≤ 16)) = true := by decide")
    open(path, "w").write("\n".join(L) + "\n")
write(os.path.join(HERE, "MUT1.lean"), False)
write(os.path.join(HERE, "MUT1_MUTATE.lean"), True)
print("written MUT1.lean, MUT1_MUTATE.lean")
