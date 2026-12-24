#!/usr/bin/env python3
"""The pairs on the sky for the map page: galactic l, b (0.1 degree), distance (pc), separation (kAU), pull over a0 (canonical), set. No star numbers.
  python3 -B sky_points.py PAIRS.npz    -> pairs.csv        PAIRS.npz is made by WBM2's wbm2_data.py"""
import csv, sys
import numpy as np
Z = np.load(sys.argv[1]); A0 = 9.3603e-11; w = csv.writer(open("pairs.csv", "w")); w.writerow("set l b d sep y".split()); n = {}
for s, nm in (("U", "near"), ("R", "far")):
    c = {k: Z["%s_main|%s" % (s, k)] for k in ("l_gal", "b_gal", "d_pc", "sep_kAU", "M1_msun", "M2_msun")}; y = 1.32712e20 * (c["M1_msun"] + c["M2_msun"]) / (c["sep_kAU"] * 1.495979e14) ** 2 / A0; n[nm] = len(y)
    for i in range(len(y)):
        w.writerow([nm[0], "%.1f" % c["l_gal"][i], "%.1f" % c["b_gal"][i], "%.0f" % c["d_pc"][i], "%.1f" % c["sep_kAU"][i], "%.2g" % y[i]])
print(n)
