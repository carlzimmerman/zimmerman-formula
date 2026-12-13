"""Control C5 (must PASS): SFA1 A1's cited rows are what the record file says (read-only check).
Exit 0 = the cited numbers are in the record file (required).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
F = os.path.join(REPO, "closure_2026_12_08/SFA1_symmetric_filter_action/SFA1_A1_RESULT.md")
txt = open(F).read()
need = ["1.1631", "1.2250", "6.978", "6.494", "7.365", "1.1670", "1.2028"]
missing = [s for s in need if s not in txt]
print("  file %s" % os.path.relpath(F, REPO))
print("  cited tokens %s; missing %s" % (need, missing or "none"))
print("C5 %s" % ("PASS" if not missing else "FAIL"))
sys.exit(0 if not missing else 1)
