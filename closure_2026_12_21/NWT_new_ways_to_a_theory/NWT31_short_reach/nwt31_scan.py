#!/usr/bin/env python3
"""NWT31 steps 1 and 2, five fast rows on the frozen grid.  nwt31_scan.py FOOT VARIANT -> cache/scan_FOOT_VARIANT.npy
Variants: main (budget a, contracted, cut at R200: sets the word), ext (carried on to 4 R200), nocon (not contracted), own (NWT28R's count)."""
from nwt31_lib import *
VAR = dict(main=dict(bud="a", con=True, ext=False), ext=dict(bud="a", con=True, ext=True), nocon=dict(bud="a", con=False, ext=False), own=dict(bud="own", con=True, ext=False))
SG = [0.36] + [round(0.4 + 0.05 * i, 2) for i in range(17)] + [1.3, 1.4, 1.6, 1.8, 2.1, 2.5]; CF = (0.67, 0.8, 1.0); W_ = (3e3, 1e4, 2e4, 5e4, 1e5, 2e5, 5e5, 1.5e6)
RUL = dict(kpc=(5, 7, 10, 14, 20, 30, 40, 60), rM=(0.5, 1, 1.5, 2, 3, 4, 6, 10), w=W_, g=(0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2.5)); COR = dict(none=(0,), kpc=(0.5, 1, 2, 3, 5, 8, 12, 20), rs=(0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5), rM=(0.1, 0.2, 0.4, 0.7, 1, 1.5, 2.5, 4), w=W_)
def cells():
    for a, R in (("F", RUL), ("D", RUL), ("M", dict(none=(0,))), ("N", COR)):
        for ru, vs in R.items():
            for v in vs:
                for cf in CF:
                    for s in SG: yield a, ru, float(v), s, cf
def rows(S, f):
    k = kids(S, f); g, gl = grow_(S, f), grow_(S, f, "L"); return [g10a(S, f), k[0], k[1], li(S, f)[0], xcop(S, f), g[0], g[1], float(g[2]), xcop(S, f, "L"), gl[0], gl[1], float(gl[2])]
if __name__ == "__main__":
    f, v = sys.argv[1:3]; o = []
    for a, ru, val, s, cf in cells(): o.append((a, ru, val, s, cf, *rows(dict(arm=a, ruler=ru, val=val, s=s, cf=cf, **VAR[v]), f)))
    json.dump(o, open(os.path.join(CACHE, f"scan_{f}_{v}.json"), "w")); print(f, v, len(o))
