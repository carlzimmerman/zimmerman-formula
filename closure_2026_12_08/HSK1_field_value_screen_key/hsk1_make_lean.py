"""HSK1: writes HSK1.lean and HSK1_MUTATE.lean from hsk1_grade.json (R1, the graded reading).

  python3 -I -B hsk1_make_lean.py
The certified word is the substantive one (the literal word is NOT EVALUABLE on failed controls and convergence, D4, D5).
Each converged graded point is a list of 0/1 flags [healthy, b, c, d, e, f, g, h]. The word logic of criteria section 4:
HEALTHY SCREEN, ROWS PASS iff some point is healthy with every row flag 1; HEALTHY, ROWS FAIL iff some point is healthy
and no healthy point has every row flag 1; UNHEALTHY iff no point is healthy. The mutant claims the opposite word for
the canonical footing and must fail to compile.
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "hsk1_grade.json"))); L = J["lean"]; W = J["words"]
def lst(rows): return "[" + ", ".join("[" + ", ".join(str(v) for v in r) + "]" for r in rows) + "]"
def thm(f, flip=False):
    w = W[f"R1|{f}"]["substantive_word"]; nm = f"pts{f.capitalize()}"
    if flip: w = {"HEALTHY, ROWS FAIL": "HEALTHY SCREEN, ROWS PASS", "HEALTHY SCREEN, ROWS PASS": "HEALTHY, ROWS FAIL", "UNHEALTHY": "HEALTHY, ROWS FAIL"}[w]
    if w == "HEALTHY, ROWS FAIL":
        return f"theorem healthy_rows_fail_{f} : {nm}.any healthy = true ∧ {nm}.all (fun p => !(healthy p && rowsOk p)) = true := by decide"
    if w == "HEALTHY SCREEN, ROWS PASS":
        return f"theorem healthy_rows_pass_{f} : {nm}.any (fun p => healthy p && rowsOk p) = true := by decide"
    if w == "UNHEALTHY":
        return f"theorem unhealthy_{f} : {nm}.all (fun p => !(healthy p)) = true := by decide"
    raise SystemExit(f"word {w}: no certificate")
body = """-- HSK1: each footing's R1 word from the per-point flags (written by hsk1_make_lean.py from hsk1_grade.json).
-- A point is [healthy, b, c, d, e, f, g, h] (1 = passes), over 1/m in {3, 10, 20, 50} kAU, n in {1, 2, 3, 4, 6} and
-- R = 10^(k/4) AU, k = 4 ... 18, at alpha_max. The footings are never pooled.
-- kappa = 1/2 and 5.41 FITTED. Changes no gate word. Adopts nothing.
set_option maxRecDepth 100000
def healthy (p : List Nat) : Bool := p.head? == some 1
def rowsOk (p : List Nat) : Bool := p.tail.all (fun v => v == 1)
"""
for f in ("canonical", "alt"):
    body += f"def pts{f.capitalize()} : List (List Nat) := {lst(L['R1|' + f])}\n"
    body += f"theorem size_{f} : pts{f.capitalize()}.length = {len(L['R1|' + f])} := by decide\n"
open(os.path.join(HERE, "HSK1.lean"), "w").write(body + "\n".join(thm(f) for f in ("canonical", "alt")) + "\n")
open(os.path.join(HERE, "HSK1_MUTATE.lean"), "w").write(body + "-- PLANTED FALSE: the canonical word flipped. Must not compile.\n" + thm("canonical", flip=True) + "\n")
print("wrote HSK1.lean, HSK1_MUTATE.lean")
