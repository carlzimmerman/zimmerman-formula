#!/usr/bin/env python3
"""WBM13, before the rules, no real speed: what can the readings do?
python3 -B wbm13_known.py numbers FOOT CASE CUT     -> _external_data/wbm13/val_FOOT_CASE_CUT.npz   the two readings of every made-up sky, kept pairs only
CUTS: all; p20, p50 (no pair whose probability of a showing double is above 0.2, 0.5); red05, red10 (no star too red by 0.05, 0.10); p20ruwe (p20 and both RUWE below 1.05)"""
import sys
from wbm13_lib import *


def keep(cutname):
    Z = np.load(os.path.join(O13, "showing.npz")); C = np.load(os.path.join(O13, "red.npz")); K = {}
    for z in ZA:
        p, r = Z[z + "any"], C[z + "_red"]; k = {"all": p < 2, "p20": p < .2, "p50": p < .5, "p80": p < .8, "red05": r < .05, "red10": r < .10, "p20ruwe": (p < .2) & (C[z + "_ruwe"] < 1.05), "p20faint": (p < .2) & (C[z + "_MGmin"] > 4)}[cutname]; K[z] = k
    return K


if __name__ == "__main__":
    _, _, f, case, cu = sys.argv; P = props(); K = keep(cu); out = {}
    for z in ZA:
        p = cut(P[z], K[z]); s = sets(p, z, f); out[z + "|n"] = np.array([len(s["all"]), len(s["b"]), s["eff"], s["found"]])
        for h in ("N", "B_" + f):
            for st, v in values(p, s, sky(case, z, h)[:, K[z]], f).items(): out["%s|%s|%s" % (z, h[0], st)] = v
    np.savez(os.path.join(O13, "val_%s_%s_%s.npz" % (f, case, cu)), **out); print(f, case, cu, "weak, strong, effective partners, found:", {z: out[z + "|n"].round(2).tolist() for z in ZA})
