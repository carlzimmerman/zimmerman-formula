"""BHS1 A11 diff audit: every changed line of the repaired copies against the record files.
Allowed: namespace/end/open/import names, the ContDiff level (top -> smooth), the 1 <= smooth step, the A11 header.
Run from the repository root: python3 closure_2026_12_10/BHS1_black_hole_solution/bhs1_a11_diff.py"""
import difflib, json, re, sys
B = "fable_independent_2026/lean_2026/"
pairs = [("BHS1/Stationary.lean", "BHS1/R/Stationary.lean"),
         ("BHS1/H/Stationary.lean", "BHS1/RH/Stationary.lean"),
         ("BHS1/H/Interior.lean", "BHS1/RH/Interior.lean")]
allowed = [r"^namespace BHS1R?H?\.A\d+$", r"^end BHS1R?H?\.A\d+$", r"^open ", r"^import BHS1\.",
           r"ContDiff ℝ (⊤|∞)", r"of_le (le_top|\(by simp\))", r"^/- BHS1 A11 repaired copy", r"^   ContDiff ℝ ⊤ \(analytic",
           r"BHS1RH?\.A7"]
out, bad, total = [], 0, 0
for a, b in pairs:
    A = open(B + a).read().splitlines(); Bf = open(B + b).read().splitlines()
    for line in difflib.unified_diff(A, Bf, lineterm="", n=0):
        if line.startswith(("---", "+++", "@@")):
            continue
        total += 1
        ok = any(re.search(p, line[1:]) for p in allowed)
        bad += not ok
        out.append({"pair": b, "line": line, "allowed": ok})
for o in out:
    print(("OK  " if o["allowed"] else "UNEXPECTED ") + o["pair"] + ": " + o["line"])
print(f"changed lines (- and +): {total}; unexpected: {bad}")
json.dump({"changes": out, "total": total, "unexpected": bad}, open(sys.argv[0].replace(".py", ".json"), "w"), indent=1, ensure_ascii=False)
sys.exit(1 if bad else 0)
