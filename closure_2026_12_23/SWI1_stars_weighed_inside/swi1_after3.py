#!/usr/bin/env python3
"""SWI1, AFTER THE FACT, third look, after the blind report.   python3 -B swi1_after3.py
1. The joined error with the shifts that both samples share moving both, as the blind program has it. swi1.py joined them as if independent, and it left SPARC out of "star sizes wrong".
2. Do star sizes lean with gas share? SPARC's disc lengths (3.6 micron) against the atlas's half-light axes (r band), for the galaxies in both.
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys, json, os
sys.dont_write_bytecode = True
import swi1 as S, numpy as np
E, P, L10, LI = S.E, S.P, S.L10, S.E.LI
G = S.sample("sparc"); rng = np.random.default_rng(31)


def load(w, ft):
    return json.load(open(os.path.join(S.HERE, "swi1_%s_s0.json" % w)))[ft]


def leaning(G, lean):
    """SPARC with star sizes wrong in step with gas share: the stars' part stretched in radius at the same mass"""
    o = []
    for g in G:
        k = 10 ** (lean * g["x"]); r, st = np.r_[0, g["r"]], np.r_[0, g["st"]]; new = np.interp(g["r"] / k, r, st) / k
        o.append(dict(g, st=new))
    return o


for ft, a0 in S.A0.items():
    a, b = load("sparc", ft), load("fresh", ft)
    o = S.pack(G); b0 = S.slope(S.edge(o, a0)[0], o)[0]; q = S.pack(leaning(G, 0.10)); a["shifts"]["false trend, sizes wrong"] = float(S.slope(S.edge(q, a0)[0], q)[0] - b0)
    w = np.array([a["e"] ** -2, b["e"] ** -2]); w = w / w.sum(); j = float(w @ [a["b"], b["b"]]); ch = float(np.hypot(w[0] * a["chance"], w[1] * b["chance"]))
    sh = {k: float(w @ [abs(a["shifts"][k]), abs(b["shifts"][k])]) for k in b["shifts"]}
    err = lambda skip=(): float(np.sqrt(ch ** 2 + sum(v * v for k, v in sh.items() if k not in skip)))
    lean = "false trend, sizes wrong"
    print("[%s] joined b %+.3f +- %.3f (%+.1f errors), chance %.3f; shared: %s" % (ft, j, err(), j / err(), ch, ", ".join("%s %.3f" % kv for kv in sh.items())))
    print("    without 'stars lighter at the edge' (it only deepens the slope) %+.1f; without the size lean %+.1f; without both %+.1f" % (j / err(("gradient",)), j / err((lean,)), j / err(("gradient", lean))))

D = {}
for a in E.atlas():
    if a.get("name") and a["a50"] > 0:
        D[LI.key(a["name"])] = a
mt = P.meta(); y, x, mb = [], [], []
for g in G:
    a = D.get(LI.key(g["n"]))
    if a is None or abs(a["tot"]) > 0.15:
        continue
    y.append(L10(a["a50"] * mt[g["n"]]["D"] * 1e3 / 206264.8 / g["Rd"])); x.append(g["x"]); mb.append(g["mb"])
y = np.array(y); o = dict(x=np.array(x), mb=np.array(mb)); b = S.slope(y, o)[0]; s = np.std([S.slope(y, o, w)[0] for w in S.draws(len(y), rng, 400)])
print("sizes: %d galaxies in SPARC and in the atlas; atlas size over SPARC size goes with gas share by %+.3f +- %.3f dex per factor ten at one mass; scatter %.3f" % (len(y), b, s, 1.4826 * np.median(abs(y - np.median(y)))))
print(S.TAIL)
