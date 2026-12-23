#!/usr/bin/env python3
"""MFG2 second hand, after the blind result: is my search for the best start rule fine enough? The same likelihoods (B, Bc, C, and Bc with less noise) searched with the main lane's refined search
(its rule has a break at 1e8 Msun; k=0 switches it off) and compared with my coarse grid. python3 -B refine2.py FOOT      Reads the main lane's mfg2_words.py, changes nothing."""
import os, sys
os.environ["MFG_CACHE"] = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cache"); os.environ["ERR"] = "table"; sys.dont_write_bytecode = True
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import compare2 as C; import mfg2_words as M; import numpy as np
W = "LEHS"; P3 = [("L", "S"), ("L", "H"), ("E", "S"), ("E", "H"), ("H", "S")]; D = lambda t: " ".join("%s-%s %+.1f" % (a, b, t[W.index(b)] - t[W.index(a)]) for a, b in P3)
KK = [np.exp(-0.5 * ((C.LS[:, None] - M.QG[None]) / x) ** 2) for x in M.TAU]; KK = [k / k.sum(0) for k in KK]
def T_of(f, w, y, ix):
    """-2 ln chance of y for every galaxy (main lane's order) and usual start on its fine list, for each scatter"""
    if f.full: b = np.clip(((y - C.ED[0]) / 0.1).astype(int), 0, len(C.C_) - 1); g = f.pdf[w][np.arange(len(y)), :, b] * f.det[w]; dn = f.det[w]; return np.stack([-2 * np.log((g @ k) / np.maximum(dn @ k, 1e-4) + 1e-12)[ix] for k in KK])
    g = np.exp(-0.5 * ((y[:, None] - f.mu[w]) / f.sg[:, None]) ** 2) / (2.5066282746 * f.sg[:, None]); return np.stack([-2 * np.log(g @ k + 1e-12)[ix] for k in KK])
def fits(f, y, ix, brk=True, sel=None):
    F = M.Fit(y[ix], f.sg[ix], sel=sel); lo, hi = M.LO.copy(), M.HI.copy(); TH = M.TH
    if not brk: lo[3], hi[3] = 0, 0; TH = TH[abs(TH[:, 3]) < 1e-9]
    return [M.mfg2_fast.fit(T_of(f, w, y, ix)[:, F.sel], F.X, TH, F.lt, False, M.QG[0], M.QG[1] - M.QG[0], lo, hi) for w in range(4)]
if __name__ == "__main__":
    for foot in sys.argv[1:]:
        for nm, o in (("B", dict(full=1)), ("Bc", dict(full=1, cutoff=55)), ("Bc x0.8", dict(full=1, cutoff=55, quiet=80)), ("Bc x0.65", dict(full=1, cutoff=55, quiet=65)), ("C", dict(plain=1))):
            f = C.Fit(foot, **o); ix = np.array([[g["id"] for g in f.S].index(g["id"]) for g in M.S]); a = np.array([f.like(w, f.y).sum(1).min() for w in range(4)]); b0 = fits(f, f.y, ix, False); b1 = fits(f, f.y, ix)
            print(f"{foot} {nm:8s} my grid: {np.round(a, 1)} {D(a)}\n{'':18s} refined: {np.round([q[0] for q in b0], 1)} {D([q[0] for q in b0])}\n{'':18s} refined, with a break: {np.round([q[0] for q in b1], 1)} {D([q[0] for q in b1])} | rules " + " ".join("%s [%s, scatter %.2f]" % (w, ", ".join("%.2f" % v for v in np.r_[np.exp(q[1][0]), q[1][1:]]), M.TAU[q[2]]) for w, q in zip(W, b1)), flush=True)
