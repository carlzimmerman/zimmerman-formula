"""Extras: no freedom in c and t; half the step in ln r. Same grid as the page. python3 -W ignore -B extra.py"""
import review as R, numpy as np, math
Vi = np.linalg.inv(R.C13); YY = np.arange(-.12, .17, .04)
def fv(L): q = R.D13 - L[..., :13]; return np.einsum("...i,ij,...j->...", q, Vi, q)
h, rc = 67.4e-3, 3 * 67.4e-3 ** 2 / (8 * math.pi * R.G); nf = lambda x: np.log1p(x) - x / (1 + x); LM = np.linspace(11.5, 12.7, 61); CC = np.exp(np.linspace(1., 4., 61))
nfw = min(float(fv(np.log((R.Mb(R.RALL) * math.exp(y) + 10 ** l * nf(R.RALL * c / (3 * 10 ** l / 800 / math.pi / rc) ** (1 / 3)) / nf(c)) / 1e11))) + (y / .1) ** 2 for y in np.arange(-.1, .11, .05) for l in LM for c in CC)
for f in R.AK:
    lw = min(fv(R.law_ln(f, y)) + (y / .1) ** 2 for y in np.arange(-.3, .3, .01)); print(f, "c = t = 0: chi-square ordinary halo %.1f, law %.1f" % (nfw, lw), flush=True)
    for mu, th in ((6.3, .95), (6.3, .5), (8, .5), (10, .8)):
        b = {}; K = R.K
        for y in YY:
            M, L, I = R.sample(f, mu, th, y, 0); q = R.fixes(f, y, M, L)["page"]; b.setdefault("fv", []).append((fv(q) + (y / .1) ** 2).min())
            e0 = K.ends; K.ends = lambda w, m, t, fr, h: e0(w, m, t, fr, .005, 2000); M, L, I = R.sample(f, mu, th, y, 0); K.ends = e0; q = R.fixes(f, y, M, L)["page"]; b.setdefault("h", []).append((R.chi("in", q) + (y / .1) ** 2).min())
        print("  mu %g theta %g: S with c = t = 0: %.2f; S at half the radial step: %.2f" % (mu, th, math.sqrt(max(min(b["fv"]) - min(nfw, lw), 0)), math.sqrt(max(min(b["h"]) - 3.33, 0))), flush=True)
