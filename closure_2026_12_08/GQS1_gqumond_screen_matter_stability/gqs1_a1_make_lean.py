"""GQS1 A1: writes GQS1_A1.lean and GQS1_A1_MUTATE.lean from gqs1_a1_grade.json.
Row = (sigma_NT x 10, B in microgauss, orientation 0 B-par / 1 B-perp-exact / 2 B-in-plane, ceil(t_g / t_ff x 1e6), 10^18 if no growth).
A row is unstable iff t_g < t_ff. The mutant claims canonical's (sigma 0.5, B 10, B-par) unstable.
    python3 -I -B gqs1_a1_make_lean.py"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "gqs1_a1_grade.json")))
body = """-- GQS1 addendum A1: M1 sheet support rows (written by gqs1_a1_make_lean.py). Footings never pooled.
-- kappa = 1/2 and 5.41 FITTED. Information only. Changes no gate word. Adopts nothing.
def unstable (p : Nat × Nat × Nat × Nat) : Bool := decide (p.2.2.2 < 1000000)
def sub (s b o : Nat) (p : Nat × Nat × Nat × Nat) : Bool := decide (p.1 = s) && decide (p.2.1 = b) && decide (p.2.2.1 = o)
"""
good = ""
for f in ("canonical", "alt"):
    rows = [tuple(r[:3]) + (r[4],) for r in J["lean"][f]]; nm = f"rows{f.capitalize()}"
    body += f"def {nm} : List (Nat × Nat × Nat × Nat) := [" + ", ".join(f"({a}, {b}, {c}, {d})" for a, b, c, d in rows) + "]\n"
    un = sorted({r[:3] for r in rows if r[3] < 1000000})
    for s, b, o in un: good += f"theorem unstable_{f}_{s}_{b}_{o} : ({nm}.filter (sub {s} {b} {o})).any unstable = true := by decide\n"
    cond = " && ".join(f"!(sub {s} {b} {o} p)" for s, b, o in un) or "true"
    good += f"theorem stable_rest_{f} : ({nm}.filter (fun p => {cond})).all (fun p => !unstable p) = true := by decide\n"
open(os.path.join(HERE, "GQS1_A1.lean"), "w").write(body + good)
open(os.path.join(HERE, "GQS1_A1_MUTATE.lean"), "w").write(body + "-- PLANTED FALSE. Must not compile.\ntheorem planted : (rowsCanonical.filter (sub 5 10 0)).any unstable = true := by decide\n")
