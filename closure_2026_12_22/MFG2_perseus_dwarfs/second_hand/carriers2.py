#!/usr/bin/env python3
"""MFG2 second hand, after the blind result: which galaxies carry D with the refined search, and what taking out the five heaviest does to any D of this size. Information only. python3 -B carriers2.py FOOT"""
from refine2 import *
foot = sys.argv[1]; P2 = [("L", "H"), ("L", "S"), ("E", "H"), ("E", "S")]; f1, f2 = C.Fit(foot, full=1, cutoff=55, quiet=80), C.Fit(foot, plain=1); ix = np.array([[g["id"] for g in f1.S].index(g["id"]) for g in M.S]); rng = np.random.default_rng(2)
def parts(f, y):
    F = M.Fit(y[ix], f.sg[ix]); o = []
    for w, b in enumerate(fits(f, y, ix)): o.append(T_of(f, w, y, ix)[b[2]].ravel()[F.at(b[1][None])[0]])
    return np.array(o)
for nm, f in (("Bc x0.8", f1), ("C", f2)):
    p = parts(f, f.y)
    for a, b in P2:
        d = p[W.index(b)] - p[W.index(a)]; k = np.argsort(d)[:5]; D0 = d.sum(); keep = np.setdiff1d(np.arange(len(d)), k); r = np.array([t[0] for t in fits(f, f.y, ix, sel=keep)]); print(f"{foot} {nm} {a}-{b} {D0:+.1f}; most for {b}: " + " ".join("%s %.1f" % (M.S[i]["id"][5:], d[i]) for i in k) + f"; without them, fitted anew {r[W.index(b)] - r[W.index(a)]:+.1f}")
    if nm == "C": continue
    for w in "SH":
        z = []; 
        for _ in range(60):
            y = f.draw(W.index(w), (np.log(1.6), 0, 0, 0.3, 0), rng); q = parts(f, y); d = q[W.index(w)] - q[0]
            if d.sum() <= -4: z.append((d.sum(), np.sort(d)[:5].sum()))
        z = np.array(z); print(f"   made-up samples, {w} true, L behind by 4 or more ({len(z)} of 60): median D {np.median(z[:, 0]):+.1f}, of which the five heaviest {np.median(z[:, 1]):+.1f}") if len(z) else print("   none")
