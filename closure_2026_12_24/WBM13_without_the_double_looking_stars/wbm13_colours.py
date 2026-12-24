#!/usr/bin/env python3
"""WBM13, before the rules, no speed: how the two stars of a pair stand to the middle colour line, by brightness and list; do they share their excess (as common metals would make them)?   python3 -B wbm13_colours.py"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "WBM12_are_light_stars_weighed_too_light"))
from wbm12_lib import *
tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); ed = (0, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 11.1); X = {}
for l in LISTS:
    p = L11.load(l, S); st = p["st"]; m = [st["phot_g_mean_mag" + n] - 5 * np.log10(p["d"] / 10) for n in "12"]; x = [st["bp_rp" + n] - tr(q) for n, q in zip("12", m)]; X[l] = (m, x, p["gN"] / L11.A0C, p["d"], [st["phot_g_mean_mag" + n] for n in "12"])
    print(l, L11.NAME[l], "pairs", len(p["d"]), "below a0", int((p["gN"] < L11.A0C).sum()), "above 4", int(p["strong"].sum()), "no colour", int((~np.isfinite(x[0] + x[1])).sum()))
for nm, ls in (("old wide", "UR"), ("old close", ("cU", "cR")), ("new wide", ("N",)), ("new close", ("cN",))):
    M = np.concatenate([np.concatenate(X[l][0]) for l in ls]); E = np.concatenate([np.concatenate(X[l][1]) for l in ls])
    for a, b in zip(ed, ed[1:]):
        k = (M >= a) & (M < b) & np.isfinite(E); e = np.sort(E[k])
        if k.sum() < 200: continue
        w = int(.3 * len(e)); i = np.argmin(e[w:] - e[:-w]); mode = np.median(e[i:i + w]); lo = mode - e[e < mode]; print("%-10s MG %4.1f-%4.1f n %6d  mode %+.3f  blue side 50/68/90/97%%: %s   red side: %s   share above 0.05/0.1/0.2/0.3: %s" % (nm, a, b, k.sum(), mode, np.percentile(lo, (50, 68, 90, 97)).round(3), np.percentile(e[e > mode] - mode, (50, 68, 90, 97)).round(3), [round(float((e > c).mean()), 3) for c in (.05, .1, .2, .3)]))
print("do the two stars share their excess? both stars at MG 4.5 to 8.5")
for l in LISTS:
    m, x, *_ = X[l]; k = np.isfinite(x[0] + x[1]) & (m[0] > 4.5) & (m[1] > 4.5) & (m[0] < 8.5) & (m[1] < 8.5); a, b = x[0][k], x[1][k]; q = (abs(a) < .3) & (abs(b) < .3); core = (abs(a) < .1) & (abs(b) < .1); bl = (a < 0)
    rk = lambda v: np.argsort(np.argsort(v)); print("  %-16s n %5d  correlation %.2f (rank %.2f, both within 0.1: %.2f)  middle of the partner's excess when a star is < -0.1: %+.3f, -0.1 to -0.05 %+.3f, 0.05 to 0.1 %+.3f, 0.1 to 0.2 %+.3f, > 0.2 %+.3f" % (L11.NAME[l], k.sum(), np.corrcoef(a[q], b[q])[0, 1], np.corrcoef(rk(a), rk(b))[0, 1], np.corrcoef(a[core], b[core])[0, 1], *[np.median(np.r_[b[(a >= u) & (a < w)], a[(b >= u) & (b < w)]]) for u, w in ((-9, -.1), (-.1, -.05), (.05, .1), (.1, .2), (.2, 9))]))
