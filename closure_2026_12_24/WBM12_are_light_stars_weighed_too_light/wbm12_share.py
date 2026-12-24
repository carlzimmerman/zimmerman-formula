#!/usr/bin/env python3
"""WBM12, afterwards: how many strong pairs, light and heavy, hold a star more than 0.05 (0.1) mag too red; and how much faster those are than the others of the same half.   python3 -B wbm12_share.py"""
from wbm12_lib import *
tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz"))
for l in LISTS:
    p = pairs(tr, l, S); k = p["strong"]; R = np.fmax(*(p["st"]["bp_rp" + n] - tr(p["MG" + n]) for n in "12")); y = np.log(p["v"] / p["vc"]); h = np.quantile(p["M"][k], .5); o = []
    for nm, j in (("light half", k & (p["M"] < h)), ("heavy half", k & (p["M"] >= h))): a, b = np.median(y[j & (R > .05)]), np.median(y[j & (R <= .05)]); o.append("%s: %.2f over 0.05, %.2f over 0.1; those run %+.3f faster" % (nm, (R[j] > .05).mean(), (R[j] > .1).mean(), a - b))
    print("%-16s" % L11.NAME[l], " | ".join(o))
