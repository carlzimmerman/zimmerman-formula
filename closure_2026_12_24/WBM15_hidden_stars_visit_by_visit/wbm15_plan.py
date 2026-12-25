#!/usr/bin/env python3
"""WBM15 step 4: what the search should find, from made-up skies only.   python3 -B wbm15_plan.py"""
import glob, os
import numpy as np
O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../_external_data/wbm15"); P = np.load(os.path.join(O, "plan.npz")); have = (P["at"] >= 0).all(1); LINE = 13.816; ED = [LINE, 20, 30, 50, 100, 300, 1e9]


def load(k): Z = [np.load(f) for f in sorted(glob.glob(os.path.join(O, "sky_%s_[0-9][0-9][0-9].npz" % k)))]; return {q: np.concatenate([z[q] for z in Z])[:, have] for q in Z[0].files}


def ang(a, b): return (a * b).sum(-1) / np.maximum(np.hypot(*np.moveaxis(a, -1, 0)) * np.hypot(*np.moveaxis(b, -1, 0)), 1e-12)


base = None
for k in ("none", "lawc", "lawa") + tuple(a + b for a in ("C", "slow", "LO", "HI") for b in ("", "_L200", "_L100", "_L50", "_L30")):
    try: D = load(k)
    except (IndexError, ValueError): print(k, "missing"); continue
    n = len(D["v"]); d1, d2 = D["D1"], D["D2"]; b = d1.max(2) > LINE; f = D["v"] > 1.2; s = D["v"] < .8; h = [(d1.max(2) > a).sum() / n - (d1.max(2) > c).sum() / n for a, c in zip(ED, ED[1:])]
    if k == "none": base = b.mean()
    q = np.argmax(d1, 2); t = lambda x: np.take_along_axis(x, q[..., None, None], 2)[:, :, 0]; sg = np.where(q == 0, -1, 1)[..., None]; w = D["xy"] * sg; m = b & f; c1, c2 = ang(w, t(D["g"])), ang(w, t(D["j"])); j2 = np.take_along_axis(d2, q[..., None], 2)[..., 0] > 6
    N = b.sum() / n; Nf = (b & f).sum() / n; noise = base * have.sum(); Pf = (Nf - base * f.sum() / n) / max(N - noise, 1e-9)
    print("%-9s fast %3.0f | bend in a pair: all %.4f, slow %.4f, fast %.3f +- %.3f | pairs a sky with bend chi square %s: %s | of the pairs with a true bend, fast: %.3f | also changing bend over 13.8 fast %.3f" % (k, f.sum() / n, b.mean(), b[s].mean(), b[f].mean(), np.sqrt(b[f].mean() * (1 - b[f].mean()) / (f.sum() / n)), "14-20,-30,-50,-100,-300,more", np.round(h, 1), Pf if N - noise > 5 else np.nan, (d2.max(2) > LINE)[f].mean()))
    if m.sum() / n > 5: print("          fast pairs with a bend, %.0f a sky: direction of the pair's motion against the bend, mean cos^2 %.3f (0.5 by chance, error %.3f); against the change of bend, mean cos %.2f (0 by chance), n %.0f; median inner orbit %.0f years (%.0f to %.0f)" % (m.sum() / n, (c1[m] ** 2).mean(), np.sqrt(.125 / (m.sum() / n)), c2[m & j2].mean(), (m & j2).sum() / n, *np.percentile(t(D["P"][..., None])[..., 0][m], [50, 16, 84])))
