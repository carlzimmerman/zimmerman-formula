#!/usr/bin/env python3
"""T6: 'an independent measurement of the same eRASS1 cluster population sits within 2 sigma of form B's amplitude'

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
CLAIM = "an independent measurement of the same eRASS1 cluster population sits within 2 sigma of form B's amplitude"
def check():
    e = R["absence"]["precision_independent_own_statistic"]
    short = {h: e[h]["shortfall_sigma"] for h in e}
    ocs = R["record_nearest"]["OCS1R_Z_out"]
    same_pop = min(short["h0672"], short["h0686"])
    assert same_pop <= 0.0, (
        "the only independent measurement of the same eRASS1 population (HSC-SSP, ESH1) is %+.3f / %+.3f sigma"
        " PAST the 2-sigma edge (Z_L %+.3f / %+.3f); the OCS1R Planck stack, which is %.2f sigma from form B on"
        " DIFFERENT clusters, is not a same-population reading; OCS1R ACT |Z_out|-2 = %s"
        % (short["h0672"], short["h0686"], short["h0672"] + 2.0, short["h0686"] + 2.0,
           min(abs(v) for v in ocs["Planck"].values()),
           ["%+.2f" % (abs(v) - 2.0) for v in sorted(ocs["ACT"].values())]))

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
