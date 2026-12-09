"""Writes ASG1.lean (bookkeeping certificate from asg1_main.json) and ASG1_MUTATE.lean (a group planted at 11/4/2/0,
which must make the no-beat theorem fail).  Lean checks the bookkeeping, not the physics."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "asg1_main.json")))
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
CODE = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3}
FRZ = [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]     # FRZ1 CLOSURE_SHEET, seventeen words
def lst(xs): return "[" + ", ".join(str(x) for x in xs) + "]"
def write(path, plant):
    L = ["-- ASG1 bookkeeping, written by asg1_lean.py from asg1_main.json. Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.",
         "-- Lean checks the funnel arithmetic, the tallies and the verdict word's condition, not the physics.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
         "def beats (t : Nat × Nat × Nat × Nat) : Bool := t.1 ≥ 11 && t.2.1 ≤ 5 && t.2.2.2 == 0",
         f"def frz1 : List Nat := {lst(FRZ)}"]
    for f, S in R["footings"].items():
        F = f.capitalize()
        # groups are stored sorted by (PASSES, -FAILS, -NOT GRADED), best first; a beating group would rank above every
        # stored group, so the stored head (60 of n_groups) carries the no-beat statement
        assert S["groups"][0]["tally"][0] <= 10 or plant
        tl = [tuple(g["tally"]) for g in S["groups"]]
        if plant: tl = [(11, 4, 2, 0)] + tl
        top = S["groups"][0]["row"]; top = [CODE[top[g]] for g in ROWS]
        fu = S["funnel"]
        L += [f"def groups{F} : List (Nat × Nat × Nat × Nat) := [" + ", ".join(f"({a}, {b}, {c}, {d})" for a, b, c, d in tl) + "]",
              f"def top{F} : List Nat := {lst(top)}",
              f"def funnel{F} : List Nat := {lst([fu['total'], fu['stop_i'], fu['stop_ii'], fu['stop_iii'], fu['graded']])}",
              f"def carriers{F} : List Nat := {lst([S['per_carrier'][c]['total'] for c in ('K', 'D', 'Q', 'A', 'N')])}",
              f"theorem top_is_frz1_{f} : top{F} = frz1 := by decide",
              f"theorem tally_top_{f} : count 0 top{F} = 10 ∧ count 1 top{F} = 5 ∧ count 2 top{F} = 2 ∧ count 3 top{F} = 0 := by decide",
              f"theorem no_member_beats_{f} : (groups{F}.all (fun t => !beats t)) = true := by decide",
              f"theorem a_tie_exists_{f} : (groups{F}.any (fun t => t == (10, 5, 2, 0))) = true := by decide",
              f"theorem funnel_adds_{f} : funnel{F}.getD 0 0 = funnel{F}.getD 1 0 + funnel{F}.getD 2 0 + funnel{F}.getD 3 0 + funnel{F}.getD 4 0 := by decide",
              f"theorem carriers_add_{f} : carriers{F}.foldl (· + ·) 0 = funnel{F}.getD 0 0 := by decide",
              f"theorem tie_members_{f} : {S['ties'][0]['n'] if S['ties'] else 0} > {S['n_formb_exact']} := by decide"]
    open(path, "w").write("\n".join(L) + "\n")
write(os.path.join(HERE, "ASG1.lean"), False)
write(os.path.join(HERE, "ASG1_MUTATE.lean"), True)
print("written ASG1.lean, ASG1_MUTATE.lean")
