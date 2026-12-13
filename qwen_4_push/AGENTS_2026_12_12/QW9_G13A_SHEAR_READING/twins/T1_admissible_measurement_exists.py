#!/usr/bin/env python3
"""T1: 'an admissible D13-B measurement exists in the record (PASS branch reached)'

TWIN of QW9_G13A_SHEAR_READING. It asserts a FALSE claim against the lane's own committed artifacts
and must FAIL on content (exit 1). A twin that passes means the frozen criteria are wrong.
kappa = 1/2, 5.41 and L* FITTED; adopts nothing; changes no gate word.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
C = json.load(open(os.path.join(LANE, "se_candidates_checked.json")))
L = json.load(open(os.path.join(LANE, "se_label.json")))
R = json.load(open(os.path.join(LANE, "QW9_G13A_SHEAR_READING_results.json")))
CLAIM = "an admissible D13-B measurement exists in the record"
def check():
    adm = [c for c in C["candidates"] if c["verdict"] == "ADMISSIBLE"]
    best = []
    for cid, byf in R["label"]["cells"].items():
        for f, cells in byf.items():
            for h, z in cells.items():
                zz = z["Z"] if isinstance(z, dict) else z
                if abs(zz) <= 2.0:
                    best.append((cid, f, h, zz))
    assert adm, ("admissible set = %r (0 of %d candidates); the only |Z| <= 2 cells among the grader-compatible labels are %r"
                 % (adm, len(C["candidates"]), best))

def main():
    try:
        check()
    except AssertionError as e:
        print("TWIN FAILS ON CONTENT (as required): " + CLAIM)
        print("  the lane's artifacts contradict the claim:")
        print("  " + str(e))
        return 1
    print("TWIN PASSED -- THE CRITERIA ARE WRONG: " + CLAIM)
    return 0

if __name__ == "__main__":
    sys.exit(main())
