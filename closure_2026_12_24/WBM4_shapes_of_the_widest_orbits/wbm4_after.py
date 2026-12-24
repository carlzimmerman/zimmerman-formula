#!/usr/bin/env python3
"""WBM4, afterwards, no vote. (1) Do the angles themselves prefer one kind of orbit? -2 ln L with Newton's and with integrated boosted orbits, by range of separation, same freedom, against
the same difference on made-up Newton and boosted skies. (2) The two parts "circular, very eccentric" by sample. (3) Close pairs by brightness: why own and fresh differ below 2 thousand au.
  python3 -B wbm4_after.py    -> wbm4_after.json     Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wbm4 as T
ID = ("IN", "Icanonical", "Ialt"); J = {}


def fits(N):
    """N[s]: counts. best curve and -2 ln L of sub-bins below 2, 2 to 4.5, beyond 4.5 kAU, for each kind of orbit"""
    o = {}
    for v in ID:
        D = T.Data([(N[s], TP[v, s], T.lnsub(s)) for s in T.OWN]); x, C, b = T.free(D); p = T.pred(D.H, D.curve(x)); m = -2 * (D.N * np.log(p)).sum(1); o[v] = (x, [float(m[D.g == g].sum()) for g in range(3)])
    return o


TP = {(v, s): T.template(v, s) for v in ID for s in T.OWN}
R = fits({s: T.counts(s, T.real(s)["q"]) for s in T.OWN}); S = {"IN": [], "Icanonical": [], "Ialt": []}
for v in S:
    for k in range(30):
        o = fits({s: T.fake_counts(s, T.curve_of(s, R[v][0]), v, k, rng=np.random.default_rng([6, k])) for s in T.OWN}); S[v].append([[o["IN"][1][g] - o[f][1][g] for g in range(3)] for f in ID[1:]])
for i, f in enumerate(ID[1:]):
    r = [R["IN"][1][g] - R[f][1][g] for g in range(3)]; J["(1) " + f] = dict(real=np.round(r + [sum(r)], 1).tolist())
    for v in ("IN", f):
        a = np.array(S[v])[:, i]; t = a.sum(1); J["(1) " + f][v] = dict(mean=np.r_[a.mean(0), t.mean()].round(1).tolist(), scatter=np.r_[a.std(0), t.std()].round(1).tolist())
    print("gain in -2 ln L of", f, "over Newton, below 2 / 2 to 4.5 / beyond 4.5 kAU / all:", J["(1) " + f], flush=True)
for s, ss in (("cU", ("cU",)), ("cR", ("cR",)), ("U", ("U",)), ("R", ("R",))):
    D = T.sets(ss); x, C, b = T.free(D); g, z = T.extra(D, x); J["(2) " + s] = [np.round(g, 1).tolist(), np.round([q[:2] for q in z], 3).tolist()]; print(s, "alpha", x.round(2), "gain", *J["(2) " + s], flush=True)
edges = [0, 10, 12, 13.5, 20]
for nm, ss in (("own", ("cU", "cR")), ("fresh", ("F",))):
    for a, b in zip(edges[:-1], edges[1:]):
        P = []
        for s in ss:
            m = (T.real(s)["bright"] >= a) & (T.real(s)["bright"] < b) & (T.real(s)["sep_kAU"] < 2); P.append((T.counts(s, T.real(s)["q"], m), T.template("N", s, m), T.lnsub(s)))
        D = T.Data(P); D.use &= D.H.sum((1, 2)) > 0; f = lambda al: D.m2(np.full(len(D.l), al)); g = np.arange(-.4, 3, .02); y = np.array([f(q) for q in g]); k = y.argmin(); e = np.ptp(g[y < y.min() + 1]) / 2; J["(3) %s %s-%s" % (nm, a, b)] = [round(float(g[k]), 2), round(float(e), 2), int(D.N.sum())]; print("close pairs", nm, "brighter star G %s to %s: one alpha %.2f +- %.2f (%d)" % (a, b, g[k], e, D.N.sum()), flush=True)
json.dump(J, open(os.path.join(T.E.DD.HERE, "wbm4_after.json"), "w"), indent=1)
