#!/usr/bin/env python3
"""WBM12: BP and RP apart for main-sequence stars, from the EDR3 pair catalogue on disk (first 400,000 rows): median G - RP as a function of BP - RP, so that the colour of two stars seen as one can be computed.   python3 -B wbm12_colours.py"""
import gzip, os
import numpy as np
from astropy.io import fits
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(H)); f = os.path.join(ROOT, "real_research/data/widebinaries/all_columns_catalog.fits.gz")
g = gzip.open(f); fits.Header.fromfile(g); h = fits.Header.fromfile(g)
n, w = 400000, h["NAXIS1"]; off, t = {}, 0
SZ = {"D": 8, "E": 4, "K": 8, "J": 4, "I": 2, "L": 1, "B": 1, "A": 1}; DT = {"D": ">f8", "E": ">f4", "K": ">i8", "J": ">i4", "I": ">i2"}
for i in range(1, h["TFIELDS"] + 1):
    q = h["TFORM%d" % i].strip(); r = int(q[:-1] or 1); off[h["TTYPE%d" % i]] = (t, q[-1], r); t += SZ[q[-1]] * r
assert t == w, (t, w)
b = np.frombuffer(g.read(n * w), np.uint8).reshape(-1, w); c = lambda k: b[:, off[k][0]:off[k][0] + SZ[off[k][1]]].copy().view(DT[off[k][1]])[:, 0].astype(float)
G, BP, RP, plx = (np.concatenate([c(k + m) for m in "12"]) for k in ("phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "parallax")); MG = G + 5 * np.log10(np.maximum(plx, 1e-3) / 100); x, y = BP - RP, G - RP
k = np.isfinite(x + y) & (plx > 4) & (G < 18) & (MG > 1) & (MG < 12) & (MG > 3 * x + 1 - 0.5) & (MG < 3.4 * x + 5.5); e = np.arange(.2, 3.6, .1); m = np.array([np.median(y[k & (abs(x - a) < .05)]) for a in e]); s = np.array([(k & (abs(x - a) < .05)).sum() for a in e])
np.savez(os.path.join(H, "wbm12_colours.npz"), bp_rp=e, g_rp=m, n=s)
for a, u, v in zip(e, m, s): print("BP-RP %.1f  G-RP %.3f  stars %d" % (a, u, v))
