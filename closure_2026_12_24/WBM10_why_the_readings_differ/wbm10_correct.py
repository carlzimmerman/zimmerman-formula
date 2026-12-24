#!/usr/bin/env python3
"""WBM10 correction: addendum B's reading of the never-used pairs again, against their OWN Newton skies (WBM7's engine) instead of a formula learned from the old pairs.   python3 -B wbm10_correct.py N|cN
Everything else as frozen: the same r, slope and errors; the slope the same steps give on the pairs' own Newton skies is taken off."""
import glob
from wbm10_predict import *
O = os.path.join(L9.EXT, "wbm11"); l = sys.argv[1]
S = np.concatenate([np.load(f) for f in sorted(glob.glob(os.path.join(O, "wide_sky7_*.npy")))]) if l == "N" else np.load(os.path.join(L9.EXT, "wbm7/close_sky7.npy"))
D = New(); p, k = table(D.S7[l]); v = W.arr({c: D.N["%s_main|%s" % (l, c)] for c in W.COLS})[1][k]; f = D.base(p) @ D.co; r = np.log(v) - f; Y = np.log(np.maximum(S[:, k], 1e-3)).astype(float); g = np.random.default_rng(3); red = np.maximum(p["xb"], p["xf"]) < .05
print("new", "wide" if l == "N" else "close", "pairs, strong pull:", len(r), " own Newton skies:", len(S))
for nm, m in (("all", np.ones(len(r), bool)), ("no red star", red)):
    q = {a: b[m] for a, b in p.items()}
    for kind in (True, False):
        s = slope([q], r[m], None, kind); e = np.std([slope([q], r[m], g.exponential(size=int(m.sum())), kind) for _ in range(20)], ddof=1); z = [slope([q], y[m] - f[m], None, kind) for y in Y[:12]]
        print("   %-12s %-26s slope as read %+.3f, on own skies %+.3f, corrected %+.3f +- %.3f" % (nm, "freed of the kind of star" if kind else "as it is", s, np.mean(z), s - np.mean(z), np.hypot(e, np.std(z, ddof=1) / len(z) ** .5)), flush=True)
E_ = np.log([.01, .02, .03, .045, .07, .12, .20]); i = np.digitize(p["rel"], E_); d = np.arange(1, 10) / 10; ln = np.log(v)
print("   ln of middle speed over the same in own skies, steps 1-2 2-3 3-4.5 4.5-7 7-12 12-20 per cent:", " ".join("%+.3f(%.3f)" % (np.median(ln[i == j]) - np.median(Y[:, i == j]), .8 / (i == j).sum() ** .5) for j in range(1, 7)))
hi, lo = i >= 5, (i >= 1) & (i <= 3); print("   deciles over own skies, 7 to 20 minus 1 to 4.5 per cent:", " ".join("%+.2f" % x for x in np.quantile(ln[hi], d) - np.quantile(Y[:, hi], d) - np.quantile(ln[lo], d) + np.quantile(Y[:, lo], d)))
