"""TSS1: writes TSS1.lean and TSS1_MUTATE.lean from tss1_grade.json (the graded grid, integer-rounded).

  python3 -I -B tss1_make_lean.py
Each graded point is (chi2 x 10^4 floored, Q2 / Hees x 10^6 ceiled, worst planet / line x 10^6 ceiled, T* / SPARC primary floor x 10^6
floored). A point passes iff chi2 <= crit, Q2 <= 10^6, planet <= 10^6, SPARC >= 10^6. The mutant flips the canonical word.
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "tss1_grade.json"))); L = J["lean"]; W = J["words"]
crit = int(J["crit95"] * 1e4)
def tup(p): return f"({p['chi2']}, {p['hees']}, {p['pl']}, {p['sp']})"
def thm(f):
    nmv = f"pts{f.capitalize()}"; w = W[f]["word"]
    if w == "A SMOOTH SCREEN FITS": return f"theorem smooth_screen_fits_{f} : {nmv}.any passes = true := by decide", f"theorem planted_no_fit_{f} : {nmv}.all (fun p => !passes p) = true := by decide"
    if w == "NO SMOOTH SCREEN FITS": return f"theorem no_smooth_screen_fits_{f} : {nmv}.all (fun p => !passes p) = true := by decide", f"theorem planted_fits_{f} : {nmv}.any passes = true := by decide"
    raise SystemExit(f"word {w}: no certificate")
body = f"""-- TSS1: each footing's word from the integer-rounded graded grid (written by tss1_make_lean.py from tss1_grade.json).
-- A point is (chi2 x 10^4, Q2 / Hees x 10^6, worst planet / line x 10^6, T* / SPARC primary floor x 10^6), for
-- n in {{0.5, 1, 1.5, 2, 3, 4, 6}} and TWR1's T* grid plus the SPARC floors and TWS1's points. The footings are never pooled.
-- kappa = 1/2 and 5.41 FITTED. Changes no gate word. Adopts nothing.
set_option maxRecDepth 100000
def crit : Nat := {crit}
def passes (p : Nat × Nat × Nat × Nat) : Bool :=
  decide (p.1 ≤ crit) && decide (p.2.1 ≤ 1000000) && decide (p.2.2.1 ≤ 1000000) && decide (1000000 ≤ p.2.2.2)
"""
for f in ("canonical", "alt"):
    body += f"def pts{f.capitalize()} : List (Nat × Nat × Nat × Nat) := [" + ", ".join(tup(p) for p in L[f]) + "]\n"
    body += f"theorem size_{f} : pts{f.capitalize()}.length = {len(L[f])} := by decide\n"
good = "\n".join(thm(f)[0] for f in ("canonical", "alt"))
open(os.path.join(HERE, "TSS1.lean"), "w").write(body + good + "\n")
open(os.path.join(HERE, "TSS1_MUTATE.lean"), "w").write(body + "-- PLANTED FALSE: the canonical word flipped. Must not compile.\n" + thm("canonical")[1] + "\n")
print("crit", crit, {f: (W[f]["word"], len(L[f])) for f in L})
