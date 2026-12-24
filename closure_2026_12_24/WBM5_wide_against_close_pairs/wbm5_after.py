#!/usr/bin/env python3
"""WBM5, afterwards, no vote (written after the word was read): why does this reading lie nearer the boost than WBM3's reading of the same pairs?
  python3 -B wbm5_after.py SHARED OUT     -> wbm5_after.json
(a) the frozen pipeline's fit and the matched ratio on the same skies: how often do they differ as much as on the real pairs; (b) other ways to match; (c) the excess step by step in pull.
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
from wbm5_read import Lane, FOOTS, HERE, GAM, SYS, logs, quant
from wbm5_match import props, joined, group, ALL, A0, W
N = 96


def main(shared, out):
    K = Lane(shared, out); W.H.models(); J = {"a": {}, "b": {}, "c": {}}; P = {s: props(K.Z, s) for s in ALL}; real = {z: K.speeds(z) for z in "UR"}
    sky = {(z, g): K.sky("main", z, g)[:N].astype(float) for z in "UR" for g in ("N", "B_canonical", "B_alt")}; fit = lambda gN, v, f, i: W.H.gamma_fit(gN, v, f, np.random.default_rng([7, i]))[0]
    for f in FOOTS:
        D = {}
        for z in "UR":
            n = len(P[z]["M"]); gN = P[z]["gN"]; G = {h: np.array([np.mean([fit(gN, v[:n], f, i) for i in range(2)]) for v in sky[z, "N" if h == "N" else "B_" + f]]) for h in "NB"}; r = np.mean([fit(gN, real[z][:n], f, i) for i in range(32)])
            L = {h: K.L("main", z, f, "main", h)[:N, 4] for h in "NB"}; l = logs(real[z], K.g[z, f, "main"])[0][4]; a = lambda x, S: (x - S["N"].mean()) / (S["B"].mean() - S["N"].mean())
            D[z] = dict(fit=a(r, G), ratio=a(l, L), sf=a(G["N"], G), sr=a(L["N"], L), sfB=a(G["B"], G), srB=a(L["B"], L))
        w = {z: 1 / D[z]["sr"].var(ddof=1) for z in "UR"}; t = sum(w.values()); c = lambda k: sum(w[z] / t * D[z][k] for z in "UR"); d = c("ratio") - c("fit"); s = c("sr") - c("sf"); sB = c("srB") - c("sfB")
        J["a"][f] = dict(fit=round(float(c("fit")), 3), ratio=round(float(c("ratio")), 3), near=[round(float(D["U"][k]), 3) for k in ("fit", "ratio")], far=[round(float(D["R"][k]), 3) for k in ("fit", "ratio")], difference=round(float(d), 3), scatter_newton=round(float(s.std(ddof=1)), 3), scatter_law=round(float(sB.std(ddof=1)), 3),
                         mean_newton=round(float(s.mean()), 3), alike=round(float(np.corrcoef(c("sr"), c("sf"))[0, 1]), 2), skies_as_far=round(float(np.mean(abs(s - s.mean()) >= abs(d - s.mean()))), 3)); print("a", f, J["a"][f], flush=True)
    names = ("MGb", "MGf", "colb", "colf", "dist", "lnerr", "ruwe"); every = dict(k=3)
    WAYS = {"as frozen": every, "1 partner": dict(k=1), "5 partners": dict(k=5), "10 partners": dict(k=10), "two magnitudes and distance only": dict(k=3, use=[0, 1, 4]), "without colours": dict(k=3, use=[0, 1, 4, 5, 6]), "limit 2 units": dict(k=3, cal=2.0), "strong above 3 a0": dict(lim=3), "strong above 6 a0": dict(lim=6), "strong above 10 a0": dict(lim=10), "no matching": None}
    STEP = ((0, .3), (.3, .6), (.6, 1), (1, 1.6), (1.6, 2.5), (2.5, 4))
    for f in FOOTS:
        def share(sel):
            """share of the boost, near and far together, errors of statistics and shapes only"""
            x, e, ln = [], [], []
            for z in "UR":
                g = sel(z); q = {h: logs(sky[z, "N" if h == "N" else "B_" + f], g)[:, 4] for h in "NB"}; r = logs(real[z], g)[0][4]; d = q["B"].mean() - q["N"].mean(); x.append((r - q["N"].mean()) / d); e.append(q["N"].std(ddof=1) / abs(d)); ln.append((r - q["N"].mean(), q["N"].std(ddof=1), d))
            u = 1 / np.array(e) ** 2; u2 = 1 / np.array([y[1] for y in ln]) ** 2; av = lambda i: float((u2 * np.array([y[i] for y in ln])).sum() / u2.sum())
            return dict(A=round(float((u * x).sum() / u.sum()), 3), error=round(float(u.sum() ** -.5), 3), near=round(float(x[0]), 2), far=round(float(x[1]), 2), excess=round(av(0), 4), excess_error=round(float(u2.sum() ** -.5), 4), law=round(av(2), 4))
        for nm, kw in WAYS.items():
            def sel(z, kw=kw):
                p = P[z]; y = p["gN"] / A0[f]; q = dict(kw or {}); lim = q.pop("lim", 4); a, b = np.flatnonzero(y < 1), np.flatnonzero(y > lim)
                return dict(ni=a, nw=np.ones(len(a)), di=b, dw=np.ones(len(b))) if kw is None else group(p, a, 1.0, y > lim, z, **q)
            J["b"]["%s: %s" % (f, nm)] = share(sel); print("b", f, nm, J["b"]["%s: %s" % (f, nm)], flush=True)
        for lo, hi in STEP:
            def sel(z, lo=lo, hi=hi):
                p = P[z]; y = p["gN"] / A0[f]; return group(p, np.flatnonzero((y >= lo) & (y < hi)), 1.0, y > 4, z)
            J["c"]["%s: %.1f to %.1f a0" % (f, lo, hi)] = share(sel); print("c", f, lo, hi, J["c"]["%s: %.1f to %.1f a0" % (f, lo, hi)], flush=True)
    json.dump(J, open(os.path.join(HERE, "wbm5_after.json"), "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:3])
