#!/usr/bin/env python3
"""EVP1, a second look at the rows that decide: which reading, if wrong, lets one set through? No vote; the word comes from the frozen page and addendum A1.
Row 1c, new here: NONE of the 45 gas-rich dwarfs of row 1b is faster than the rule by over 3 errors (the law's own worst: 2.5 / 2.1). Row 1b lets four of them go, however far off.
    python3 -W ignore -B evp1_second_look.py canonical|alt   (needs that footing's finished search)   -> evp1_second_look_<foot>.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math, time; T0 = time.time(); import evp1_lib as E, numpy as np; from multiprocessing import get_context
F = sys.argv[1]; K = ["p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19", "p1b", "p1c"]; Z = np.load(os.path.join(E.REPO, "_external_data", "evp1", f"search_{F}.npz")); U0, V0 = Z["U"].astype(float), Z["V"].astype(float); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def unpack(u, hold):
    u = np.clip(u, 0, 1); d = dict(X0=10 ** (np.log10(2) + u[0] * np.log10(150)), a=-.6 + 1.2 * u[1], b=2 * u[2], s0=0. if u[3] < .15 else 10 ** (-2 + 2 * (u[3] - .15) / .85), k=3 * u[4], p=15 ** u[5], w=1. if u[6] > .6 else .4 + u[6], q=float(u[7]), reads=int(u[8] > .5))
    if u[9] > .97: d["X0"] = np.inf
    if u[9] < .03: d["X0"] = 0.
    d.update(hold); return d
LOW, HIGH = ((8.5, .15), (9.5, .35), (10.5, .7), (11.5, .9)), ((8.5, .45), (9.5, .65), (10.5, .9), (11.5, .96)); D = E.D3[F]; thick = (dict(canonical=-.215, alt=-.252)[F], D[1])
#    name                                                              parts asked for                    held       sky          lens star shares
W = lambda *x: [k for k in K if k not in x]; Q1 = dict(q=1.); FL = dict(floor=5.41)
VAR = [("everything but the light as printed", W("p7"), {}, None, None), ("the same without row 1c (the page with addendum A1)", W("p7", "p1c"), {}, None, None), ("AGC 114905 also left out", W("p7", "p4"), {}, None, None), ("the same, calm part at rest on the disc (flat share 1)", W("p7", "p4"), Q1, None, None),
       ("the same, ultra-diffuse galaxies with thicker discs (HBM5's own row)", W("p7", "p4"), {}, thick, None), ("the same, lens galaxies with more gas", W("p7", "p4"), {}, None, LOW), ("the same, lens galaxies with less gas", W("p7", "p4"), {}, None, HIGH), ("all gas-rich ultra-diffuse galaxies left out", W("p7", "p3", "p4"), {}, None, None),
       ("supply 5.41 or more everywhere, AGC 114905 left out", W("p7", "p4"), FL, None, None), ("the same, all gas-rich ultra-diffuse galaxies left out", W("p7", "p3", "p4"), FL, None, None), ("the light as printed is right and our lone galaxies' far light wrong, AGC 114905 left out", W("p6", "p4"), {}, None, None), ("both far lights left out, nothing else", W("p6", "p7"), {}, None, None),
       ("supply 5.41 or more, gas counts in full in the law, all gas-rich ultra-diffuse galaxies left out", W("p7", "p3", "p4"), dict(FL, w=1.), None, None), ("the same, calm part at rest on the disc", W("p7", "p3", "p4"), dict(FL, w=1., q=1.), None, None), ("the same, without part 2 (gas-rich against star-rich discs)", W("p7", "p2", "p3", "p4"), dict(FL, w=1., q=1.), None, None)]
def add(g, p): m = E.part1b(p, F)[0]; g["p1c"] = max(0., float((m / E.EB).max())) / 3; return g
def one(u, v):
    p = unpack(u, v[2]); g = add(E.grade(p, F, tab=v[4], sl=slice(2, None, 5)), p)
    if v[3]: g["p3"] = abs(E.part3(unpack(u, v[2]), F) - v[3][0]) / (2 * v[3][1])
    return [min(float(g[k]), 99.) if np.isfinite(g[k]) else 99. for k in K]
def cost(x, ix): x = np.asarray(x)[ix]; return float(np.sum(np.minimum(np.maximum(x - 1, 0), 3)) + .02 * np.sum(np.minimum(x, 3)))
def climb(a):
    n, m = a; v = VAR[n]; ix = [K.index(k) for k in v[1]]; c0 = np.array([cost(x, ix) for x in V0]); u = U0[np.argsort(c0)[m * 3]].copy(); rg = np.random.default_rng(991 + 31 * n + m); x = one(u, v); c = cost(x, ix); st, miss = .15, 0
    for i in range(170):
        if i > 25 and all(np.asarray(x)[ix] <= 1): break
        w = np.clip(u + st * rg.normal(size=len(u)) * (rg.random(len(u)) < .5), 0, 1); y = one(w, v); d = cost(y, ix)
        if d < c: u, x, c, miss = w, y, d, 0
        else: miss += 1
        if miss > 10: st, miss = max(st * .6, .004), 0
    return n, c, u.tolist(), x
if __name__ == "__main__":
    P(f"EVP1 second look [{F}]: which reading, if wrong, lets one set through? Best of 6 local searches each, by the coarse graders of the search"); J = {}
    V0 = np.c_[V0, [add({}, unpack(u, {}))["p1c"] for u in U0]]
    with get_context("fork").Pool(6) as Q: R = Q.map(climb, [(n, m) for n in range(len(VAR)) for m in range(6)], chunksize=1)
    for n, v in enumerate(VAR):
        ix = [K.index(k) for k in v[1]]; b = min((r for r in R if r[0] == n), key=lambda r: (int((np.array(r[3])[ix] > 1).sum()), r[1])); p = unpack(np.array(b[2]), v[2]); bad = [k for k in v[1] if b[3][K.index(k)] > 1]; J[v[0]] = dict(set=p, values=dict(zip(K, b[3])), over=bad)
        P(f"  {'ALL MET' if not bad else str(len(bad)) + ' over'}  {v[0]}: " + " ".join("[%s] %.2f%s" % (k[1:], x, "" if k in v[1] else " (not asked)") for k, x in zip(K, b[3]))); P("          " + ", ".join(f"{k} {x:.3g}" for k, x in p.items()))
    P("Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(E.HERE, f"evp1_second_look_{F}.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(E.HERE, f"evp1_second_look_{F}.json"), "w"), indent=1, default=float); print("%.0f s" % (time.time() - T0))
