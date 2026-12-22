#!/usr/bin/env python3
"""XCS1 post hoc, written after the answer was read; sets no word. python3 -W ignore -B xcs1_after.py power <c> | more | tie. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import sys, numpy as np
from xcs1 import data, design, fit, run, word, LINE
d = data(); g = np.isfinite(d["v"]); LB, v, y, lim = d["LB"][g], d["v"][g], d["LX"][g], d["lim"][g]; X = design(LB, v); w = fit(X, y, lim); lv = np.log10(v); pf = np.polyfit(LB, lv, 1); rs = lv - np.polyval(pf, LB); mode = sys.argv[1]
def plant(X, y, lim, c, rng):
    t = 40.4 + 2.24 * X[:, 1] + c * X[:, 2] + rng.normal(0, .75, len(y)); f = np.where(lim, y, np.minimum(y, t)); l = t < f; return np.where(l, f, t), l
if mode == "power":
    c = float(sys.argv[2]); rng = np.random.default_rng(int(10 * c) + 5); C, W = [], []
    while len(C) < 100:
        t, l = plant(X, y, lim, c, rng)
        if (~l).sum() > 6: r = run(X, t, l, 40, rng); C.append(r[0][2]); W.append(word(r[0][2], r[1]))
    C = np.array(C); print(f"planted c {c:.1f} with the real scatter 0.75: back {C.mean():.2f}, scatter {C.std():.2f}; as low as the real {w[2]:.2f} or lower in {np.mean(C <= w[2]):.2f}; words {({x: round(W.count(x) / len(W), 2) for x in sorted(set(W))})}")
if mode == "more":
    rng = np.random.default_rng(9); A = np.isfinite(d["LB"]) & np.isfinite(d["LX"])
    for nm, s in (("all 424 of the table", A), ("a random half", A & (rng.random(len(A)) < .5))):
        L, Y, M = d["LB"][s], d["LX"][s], d["lim"][s]
        for c in (0., LINE):
            C = []
            for _ in range(60): V = 10 ** (np.polyval(pf, L) + rng.choice(rs, s.sum())); Z = design(L, V); t, l = plant(Z, Y, M, c, rng); C.append(fit(Z, t, l)[2])
            print(f"if {nm} had central speeds ({s.sum()} galaxies), planted c {c:.1f}: back {np.mean(C):.2f}, error of c {np.std(C):.2f}, line 3.8 away from 0 by {LINE / np.std(C):.1f} errors")
if mode == "tie":
    print(f"log v against log L_B: correlation {np.corrcoef(LB, lv)[0, 1]:.2f}, scatter of log v left at equal starlight {rs.std():.3f} dex = {100 * (10 ** rs.std() - 1):.0f} per cent in speed"); hi = rs > np.median(rs); print(f"X-ray light beyond the trend with starlight alone, detections only: faster half {np.mean((y - X[:, :2] @ fit(X[:, :2], y, lim)[:2])[hi & ~lim]):+.2f} (n {(hi & ~lim).sum()}), slower half {np.mean((y - X[:, :2] @ fit(X[:, :2], y, lim)[:2])[~hi & ~lim]):+.2f} (n {(~hi & ~lim).sum()}); detected share {np.mean(~lim[hi]):.2f} against {np.mean(~lim[~hi]):.2f}")
    print(f"c = {w[2]:.2f}: line 3.8 lies {(LINE - w[2]) / 2.30:.1f} errors above it, 6.6 lies {(6.6 - w[2]) / 2.30:.1f} errors above it")
