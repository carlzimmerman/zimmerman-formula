#!/usr/bin/env python3
"""WBM11, after the readings, no vote: which strong pairs carry the rise?  k^2 from speeds (as wbm11_need.py, hidden stars as let through) in parts of the never-used pairs.   python3 -B wbm11_who.py PART"""
import sys
from wbm11_need import *
sl0 = track(); red = lambda p: np.maximum(*(p["st"]["bp_rp" + n] - sl0(p["st"]["phot_g_mean_mag" + n] - 5 * np.log10(p["d"] / 10)) for n in "12")); rw = lambda p: np.fmax(p["st"]["ruwe1"], p["st"]["ruwe2"]); G = lambda p: np.maximum(p["st"]["phot_g_mean_mag1"], p["st"]["phot_g_mean_mag2"]); th = lambda p: p["sep"] * 1e3 / p["d"]
PART = {"all": lambda p: p["M"] > 0, "notred": lambda p: red(p) < .05, "blue": lambda p: red(p) < 0, "lowruwe": lambda p: rw(p) < 1.05, "notred_lowruwe": lambda p: (red(p) < .05) & (rw(p) < 1.05), "beyond5arcsec": lambda p: th(p) > 5, "within5arcsec": lambda p: th(p) <= 5, "bright": lambda p: G(p) < 17.7, "faint": lambda p: G(p) >= 17.7, "heavy": lambda p: p["M"] > 1.05, "light": lambda p: p["M"] <= 1.05}
nm = sys.argv[1]; k = PART[nm]; old = load


def loadpart(l, S=None):
    p = old(l, S); p["strong"] &= k(p) if l[-1] == "N" else True; return p


import wbm11_need as Z; Z.load = loadpart; N = Need(("N", "cN"), "central", 6); g = np.random.default_rng(3); D, E = {}, {}
for l in N.P: s = N.P[l]["v"] / N.P[l]["vc"]; D[l] = N.mid(l, s); E[l] = N.errors(l, s, g, 30)
k2, c, d, L = N.fit(D, E); x = [N.fit({l: N.mid(l, N.draw(l, k2 ** .5, g)) for l in N.P}, E)[0] for _ in range(8)]
print("%-16s k^2 from speeds %.2f +- %.2f  chi2 %.1f for %d  level over made-up pairs wide %+.3f close %+.3f  pairs %d %d" % (nm, k2, np.std(x, ddof=1), c, d, L["N"], L["cN"], len(N.P["N"]["M"]), len(N.P["cN"]["M"])))
