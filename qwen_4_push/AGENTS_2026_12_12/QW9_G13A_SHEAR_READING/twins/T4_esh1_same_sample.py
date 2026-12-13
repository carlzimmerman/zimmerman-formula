#!/usr/bin/env python3
"""T4: 'the independent HSC measurement (ESH1) is on the same 109-cluster sample'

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
CLAIM = "the independent HSC measurement (ESH1) is on the same 109-cluster sample"
def check():
    e = [c for c in C["candidates"] if c["id"] == "HSC_ESH1"][0]
    assert e["tests"]["A1a"], (
        "A1a fails for HSC_ESH1: 63 clusters, 41 in M3's MGAS500 range, not the 109; failing tests %r"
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
