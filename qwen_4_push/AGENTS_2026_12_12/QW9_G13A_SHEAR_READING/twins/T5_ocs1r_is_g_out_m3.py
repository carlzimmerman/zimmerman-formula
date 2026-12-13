#!/usr/bin/env python3
"""T5: 'the ACT x HSC-Y3 stack (OCS1R) is a G-OUT-M3 measurement'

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
CLAIM = "the ACT x HSC-Y3 stack (OCS1R) is a G-OUT-M3 measurement"
def check():
    e = [c for c in C["candidates"] if c["id"] == "HSC_ACT_OCS1R"][0]
    assert e["tests"]["A4"], (
        "A4 fails for HSC_ACT_OCS1R: it is a dex level at 2-3 Mpc on ACT DR5 SZ clusters, not the grader's band amplitude on the 109 clusters; failing tests %r"
        % (e["failing"],))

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
