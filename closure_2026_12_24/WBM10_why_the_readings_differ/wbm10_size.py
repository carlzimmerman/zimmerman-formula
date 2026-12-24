#!/usr/bin/env python3
"""WBM10, before any real speed: what a kind of plausible size can do.  Five functions of kind planted with a spread of 0.10 in ln speed among the strong pairs (20 per cent in mass; WBM9's correction has 0.075 in ln speed), plus or minus.
And the scatter of the first part on the known skies.   python3 -B wbm10_size.py FOOT"""
from wbm10_read import *
f = sys.argv[1]; X = Foot(f); D = Data(); sd = X.sd(); lists = ("U", "R", "cU", "cR"); base = {l: D.r(l, D.sky("main", l, "N")[:48]) for l in lists}; H = kinds(D, X.S, f); c0 = contrasts(X.S, base)
print(f, "spread of r among strong pairs on one Newton sky", {z: round(float(base[z][:, X.S[z, "strong"]["b"]].std(1).mean()), 3) for z in "UR"})
for part in ("first", "second", "whole"): print("   scatter of the other pairs' contrast, %s: main skies %.4f, known skies %.4f" % (part, X.all(X.J["main", "N"], part, sd)[1].std(ddof=1), X.all(X.J["known", "N"], part, sd)[1].std(ddof=1)))
for nm in H["U"]:
    for sign in (1, -1):
        a = {z: sign * .1 / H[z][nm][X.S[z, "strong"]["b"]].std() for z in "UR"}; c = contrasts(X.S, {l: base[l] - a[l[-1]] * H[l][nm] for l in lists}); q = {k: (c[k] - c0[k]).mean() for k in c if len(k) == 3}
        print("   %-32s sign %+d " % (nm, sign), "  ".join("%s: strong %+.3f others %+.3f" % (p, *X.all(q, p, sd)) for p in ("first", "second", "whole")), flush=True)
