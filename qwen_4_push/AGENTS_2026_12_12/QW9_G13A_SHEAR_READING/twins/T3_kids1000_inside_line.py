#!/usr/bin/env python3
"""T3: 'the KiDS-1000 profile reads |Z| <= 2 in both h cells'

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
CLAIM = "the KiDS-1000 profile reads |Z| <= 2 in both h cells"
def check():
    z = L["cells"]["KIDS1000_ZN4"]["canonical"]
    assert abs(z["h0672"]["Z"]) <= 2.0 and abs(z["h0686"]["Z"]) <= 2.0, (
        "Z(h0672) = %+.6f and Z(h0686) = %+.6f" % (z["h0672"]["Z"], z["h0686"]["Z"]))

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
