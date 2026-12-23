#!/usr/bin/env python3
"""OGW1, second look, AFTER THE FACT: at equal ordinary mass, does the law's miss follow what matter is made of (gas share) or how it is packed?
Packing a field can see: half-mass radius, central density and central depth of stars AND gas. Packing it cannot see: density of the stars alone.
Each is put beside gas share in one robust fit. Made-up discs that obey the law, with GSH1's mass errors, give the false trends, which are taken off.
  python3 -B ogw1_packing.py      Information only; adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
for d in ("GSH1_gas_share_of_equal_discs", "DSC2_line_width_ladder", "DSC1_disc_ladder_fair_halos", "APF1_apertif_fresh_outer_speeds"): sys.path.insert(0, os.path.join(UP, d))
import gsh1 as S, numpy as np
L10, G = np.log10, 4.30091e-6; rng = np.random.default_rng(22); t = S.sample(); T = dict(np.load(S.B.OUT))
i = np.array([np.nan] * len(t["ms"])); key = {}                     # find each disc's row again, by its listed masses and distance
for n, (a, b, c) in enumerate(zip(T["msS"], T["mhi"] + S.HE, T["D"])): key[(round(float(a), 6), round(float(b), 6), round(float(c), 4))] = n
j = np.array([key.get((round(float(a), 6), round(float(b), 6), round(float(c), 4)), -1) for a, b, c in zip(t["ms"], t["mg"], t["D"])]); print("discs", len(j), "found again", int((j >= 0).sum()))
Re = T["a50"][j] * t["D"] * 1e3 / 206265; gr = T["gr"][j]; k = (j >= 0) & np.isfinite(Re) & (Re > 0.3) & (Re < 40) & np.isfinite(gr); print("with a size and colour", int(k.sum()))
def pack(ms, mg, Re):
    hs, RH = Re / 1.678, 10 ** (0.506 * (mg - S.HE) - 3.293) / 2; hg = 0.55 * RH / 1.678; s, g = 10 ** ms, 10 ** mg; r = np.geomspace(0.05, 80, 90); f = lambda h: 1 - (1 + r[None] / h[:, None]) * np.exp(-r[None] / h[:, None])
    M = s[:, None] * f(hs) + g[:, None] * f(hg); M /= M[:, -1:]; a = (M >= 0.5).argmax(1); return {"half-mass radius, stars and gas": L10(r[a]), "central density, stars and gas": L10(s / hs ** 2 + g / hg ** 2), "central depth, stars and gas": L10(G * (s / hs + g / hg)), "density of the stars alone": L10(s / Re ** 2)}
def fit(y, cols, mb, w0=None):
    j = np.floor((mb - 9) / 0.25).astype(int); w0 = np.ones(len(y)) if w0 is None else w0; w = w0.copy(); p = 0
    for _ in range(25):
        c = np.maximum(np.bincount(j, w), 1e-12); q = lambda a: a - (np.bincount(j, w * a) / c)[j]; A = np.stack([q(z) for z in (*cols, mb)], 1); yy = q(y); p = np.linalg.solve((A.T * w) @ A, (A.T * w) @ yy); r = yy - A @ p; sc = 1.4826 * np.median(abs(r)); w = w0 * np.minimum(1, 1.5 * sc / np.maximum(abs(r), 1e-9))
    return p[:len(cols)]
mb, x, Re, gr = t["mb"][k], t["x"][k], Re[k], gr[k]; P = pack(t["ms"][k], t["mg"][k], Re); P["colour g - r"] = gr; n = len(mb)
for ft, a0 in S.P.A0.items():
    y = (t["v"] - S.fore(t, "law", a0))[k]; a, b = t["sl"]; e = 0.12; null = []
    for _ in range(12):                                             # the law true: true masses behind the listed ones, then this program
        m = dict(t); m["ms"] = t["ms"] + e * e * a + e * rng.normal(size=len(a)); m["mg"] = t["mg"] + t["eg"] ** 2 * b + t["eg"] * rng.normal(size=len(a)); m["sl"] = (np.zeros(len(a)), np.zeros(len(a)))
        yy = (S.fore(m, "law", a0, e=1e-6) + rng.normal(0, 0.08, len(a)) - S.fore(t, "law", a0))[k]; null.append([fit(yy, (x,), mb)[0]] + [v for c in P.values() for v in fit(yy, (x, c), mb)])
    null = np.mean(null, 0); red = [np.bincount(rng.integers(0, n, n), minlength=n).astype(float) for _ in range(40)]
    one = fit(y, (x,), mb)[0] - null[0]; print(f"--- {ft}: gas share alone {one:+.3f} +- {np.std([fit(y, (x,), mb, w)[0] for w in red]):.3f} (chance only; false trend taken off {null[0]:+.4f})")
    for q, (nm, c) in enumerate(P.items()):
        p = fit(y, (x, c), mb) - null[1 + 2 * q:3 + 2 * q]; s = np.std([fit(y, (x, c), mb, w) for w in red], 0); al = fit(y, (c,), mb)[0]; cc = np.corrcoef(x - np.poly1d(np.polyfit(mb, x, 2))(mb), c - np.poly1d(np.polyfit(mb, c, 2))(mb))[0, 1]
        print(f"  beside {nm:34s}: gas share {p[0]:+.3f} +- {s[0]:.3f} ({p[0] / one:4.0%} left) | its own slope {p[1]:+.3f} +- {s[1]:.3f}, alone {al:+.3f} | tie with gas share {cc:+.2f}", flush=True)
