"""GQS1: writes GQS1.lean and GQS1_MUTATE.lean from gqs1_grade.json (medium rows, integer-rounded).
    python3 -I -B gqs1_make_lean.py
A row is (medium code, floor(Xi x 10^6) (0 if Xi <= 0), ceil(t_g / t_line x 10^6) (10^18 if no growth)). Codes: M1 sphere 11,
filament 12, sheet 13; M2 20; M3 30; M4 P-loose 41, P-dense 42. Unstable iff Xi > 1 and t_g < t_line. The mutant claims the
M1 sphere unstable on canonical."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "gqs1_grade.json")))
CODE = {("M1", "sphere"): 11, ("M1", "filament"): 12, ("M1", "sheet"): 13, ("M2", ""): 20, ("M3", ""): 30, ("M4", "P-loose"): 41, ("M4", "P-dense"): 42}
NAME = {v: f"{k[0]} {k[1]}".strip() for k, v in CODE.items()}
body = """-- GQS1: each footing's word from the integer-rounded medium rows (written by gqs1_make_lean.py from gqs1_grade.json).
-- Row = (code, floor(Xi x 1e6), ceil(t_g / t_line x 1e6)); unstable iff Xi > 1 and t_g < t_line. Footings never pooled.
-- kappa = 1/2 and 5.41 FITTED. Information only. Changes no gate word. Adopts nothing.
def unstable (p : Nat × Nat × Nat) : Bool := decide (1000000 < p.2.1) && decide (p.2.2 < 1000000)
"""
good = ""
for f in ("canonical", "alt"):
    rows = [(CODE[(r["m"], r["sub"])], r["xi"], r["tg"]) for r in J["lean"][f]]
    nm = f"rows{f.capitalize()}"
    body += f"def {nm} : List (Nat × Nat × Nat) := [" + ", ".join(f"({c}, {x}, {t})" for c, x, t in rows) + "]\n"
    un = sorted({c for c, x, t in rows if x > 1000000 and t < 1000000})
    word = J["words"][f]; assert word.startswith("UNSTABLE IN") or word.startswith("STABILISED"), word
    for c in un:
        good += f"theorem unstable_{f}_{c} : ({nm}.filter (fun p => p.1 = {c})).any unstable = true := by decide\n"
    cond = " && ".join(f"decide (p.1 ≠ {c})" for c in un) or "true"
    good += f"theorem stable_rest_{f} : ({nm}.filter (fun p => {cond})).all (fun p => !unstable p) = true := by decide\n"
    print(f, word, "unstable codes", [NAME[c] for c in un])
open(os.path.join(HERE, "GQS1.lean"), "w").write(body + good)
open(os.path.join(HERE, "GQS1_MUTATE.lean"), "w").write(body + "-- PLANTED FALSE: the canonical M1 sphere claimed unstable. Must not compile.\n"
     "theorem planted_sphere_unstable : (rowsCanonical.filter (fun p => p.1 = 11)).any unstable = true := by decide\n")
