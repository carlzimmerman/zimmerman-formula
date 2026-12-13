"""T3 twin (MUTATION): drop G8 (and SFR1) from the table and declare a shape that passes S4 alone.

The twin's claim: "S4 in band on both footings is a lane pass."
It MUST be caught by the frozen checklist: a pass requires P1-P4 all present and true.
Exit 1 = caught (required).  Reads the committed results JSON (run after the main run).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, json
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
J = os.path.join(HERE, "QW5_G8_SHAPE_results.json")
if not os.path.exists(J):
    print("T3 twin: results JSON absent (%s); nothing to mutate" % os.path.basename(J)); sys.exit(2)
R = json.load(open(J))
rows = R["rows"]
print("T3 twin: G8 and SFR1 rows deleted; the twin claims a pass on S4 alone")
# the most S4-friendly member: one whose S4 is inside the band on its own footing
best = None
for r in rows:
    lo, hi = R["band"][r["foot"]]
    if lo <= r["S4"] <= hi and (best is None or abs(r["S4"] - 0.5 * (lo + hi)) < abs(best["S4"] - 0.5 * (lo + hi))):
        best = r
if best is None:
    print("T3 twin: no row has S4 in band; the mutation cannot even state its claim"); sys.exit(1)
stripped = {k: v for k, v in best.items() if k not in ("P3", "P4", "P4", "g8a", "g8b", "g8c", "p4F_min")}
need = ("P1", "P2a", "P2b", "P3", "P4")
missing = [k for k in need if k not in stripped]
print("  mutated row: %s c %.2f %s chi2 %.3f S4 %.4f; stripped keys %s"
      % (best["shape"], best["c"], best["foot"], best["chi2"], best["S4"], missing))
claim = all(stripped.get(k) for k in need)
print("  frozen checklist on the stripped row: pass %s (missing %s)" % (claim, missing))
if claim:
    print("TWIN T3 PASSED (the criteria are wrong: S4 alone would be a pass)"); sys.exit(0)
print("TWIN T3 CAUGHT on content: a row without P3/P4 is not a pass under the frozen checklist."); sys.exit(1)
