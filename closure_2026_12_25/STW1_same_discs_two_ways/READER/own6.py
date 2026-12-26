"""STW1, the reader's own check: the new discs by ordinary mass, measured and with halos of light, own solver, the lane's own loader. Writes nothing."""
import os, sys, json, math; sys.dont_write_bytecode = True
LN = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/"; sys.path.insert(0, LN)
import numpy as np, own1 as W, one_scale as O, stw1_a1 as A
e = lambda a: 10 ** (a + 10); g = np.random.default_rng(4); H = W.halos("all"); T = A.T
def solve(y, gn, w):
    lo, hi = -12.5, -8.5
    for _ in range(26):
        m = (lo + hi) / 2; lo, hi = (m, hi) if W.wmed(y - O.law(gn, m), w) > 0 else (lo, m)
    return (lo + hi) / 2
V = A.radio(H=T.H0, other=T.H0); k0 = A.in_range(V); mb = np.log10(10 ** V["ms"] + 1.33 * 10 ** V["hi"]); md = 10.368 + 1.354 * (V["ms"] - 10.4); gn = V["own"] / V["r"]; Y = {"measured": 2 * V["lv"] - np.log10(V["r"])}
for n, (a, b) in H.items():
    v = O.halo_v2(a + b * (md - 10.4), V["r"]); s = v * (.45 + .38 * (5.41 * V["own"] / v + 1.16) ** .53); Y[n, 0], Y[n, 1] = np.log10((V["own"] + v) / V["r"]), np.log10((V["own"] + s) / V["r"])
EO = [9.7, 10., 10.2, 10.4, 10.6, 10.8, 11.05, 11.4]; ES = [9.3, 9.7, 10., 10.3, 10.6, 10.9, 11.2]
for cut in (8., 12., 20.):
    k = k0 & A.safe(V, cut); print(f"\ncut {cut:.0f}: {k.sum()} new discs, a0 measured {e(solve(Y['measured'][k], gn[k], V['wt'][k])):.3f}")
    for t, x, E in (("ordinary mass", mb, EO), ("own star mass", V["ms"], ES)):
        J = [np.flatnonzero(k & (x >= a) & (x < b)) for a, b in zip(E[:-1], E[1:])]; xm = np.array([W.wmed(mb[j], V["wt"][j]) for j in J]); sl = lambda y: np.polyfit(xm, y, 1)[0]; m = np.array([solve(Y["measured"][j], gn[j], V["wt"][j]) for j in J]); b = np.std([sl(np.array([solve(Y["measured"][i], gn[i], V["wt"][i]) for i in (g.choice(j, len(j)) for j in J)])) for _ in range(20)], ddof=1)
        print(f"   by {t:14s} measured " + " ".join(f"{e(v):.2f}" for v in m) + f" climb {sl(m):+.3f} +- {b:.3f}")
        for n in ("three", "frozen"): h = np.mean([[solve(Y[n, q][j], gn[j], V["wt"][j]) for j in J] for q in (0, 1)], 0); print(f"      halos, {n:7s}       " + " ".join(f"{e(v):.2f}" for v in h) + f" climb {sl(h):+.3f}, gap {sl(h) - sl(m):+.3f}")
