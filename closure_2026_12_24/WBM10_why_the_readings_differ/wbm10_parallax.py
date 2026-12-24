#!/usr/bin/env python3
"""WBM10, after everything, no vote: are the stated PARALLAX errors of the same stars too small as well?  Half the width of the middle 68 per cent of (parallax difference over its stated error), in the steps of the ratio of wbm10_cause.py.
1.00 = the stated errors are right. (Pairs whose parallaxes differ too much were cut, which lowers it a little.)   python3 -B wbm10_parallax.py"""
from wbm10_new import *
D = New(); E = np.log([.005, .01, .02, .03, .045, .07, .12, .2]); print("steps of the ratio, per cent: 0.5-1 1-2 2-3 3-4.5 4.5-7 7-12 12-20")
for nm, l, Z, ext, p in (("old wide, near", "U", D.Z, W.EXT["U"], D.P["U"]), ("old wide, far", "R", D.Z, W.EXT["R"], D.P["R"]), ("new wide", "N", D.N, EX, D.S7["N"]), ("new close", "cN", D.N, EX, D.S7["cN"])):
    s = np.load(os.path.join(ext, "stage_A.npz")); o = np.argsort(s["source_id"]); g = lambda n: o[np.searchsorted(s["source_id"][o], Z[l + "_main|source_id" + n])]; a, b = g("1"), g("2"); q = (s["parallax"][a] - s["parallax"][b]) / np.hypot(s["parallax_error"][a], s["parallax_error"][b])
    rel = p["lnerr"] + np.log(4.74047 * p["dist"] / 1e3) - np.log(29.7847 * np.sqrt(p["M"] / (p["sep"] * 1e3))); i = np.digitize(rel, E); print("   %-15s" % nm, " ".join("%.2f" % (np.subtract(*np.quantile(q[i == j], [.84, .16])) / 2) if (i == j).sum() > 80 else "  - " for j in range(1, 8)))
