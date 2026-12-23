#!/usr/bin/env python3
"""MFG2 second hand, after the blind result: parts exchanged between the two programs. Reads the main lane's mfg2_words.py and mfg2_radii.npz, changes neither.
  1  the main lane's own comparison, with its forecasts and with mine (true half-number radius; usual radius of my made-up skies)
  2  my comparison C with the main lane's forecasts, with a start rule without and with a bend
  3  how the two forecasts of a radius differ, by world and start
  4  made-up samples with the noise and the choice of galaxies of my made-up skies, graded with the main lane's program: how often is the true world beaten?     python3 -B exchange2.py FOOT [n]"""
import os, sys
os.environ["MFG_CACHE"] = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cache"); os.environ["ERR"] = "table"; sys.dont_write_bytecode = True
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import compare2 as C; import mfg2_words as M; import json, numpy as np
foot = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 100; W = "LEHS"; P3 = [("L", "S"), ("L", "H"), ("E", "S"), ("E", "H"), ("H", "S")]
d = json.load(open(M.DATA)); y = np.array([np.log(d["R"][g["id"]][0] / g["Re"]) for g in M.S]); err = M.errors(); D = lambda t: " ".join("%s-%s %+.1f" % (a, b, t[W.index(b)] - t[W.index(a)]) for a, b in P3)
def theirs(y, var, sel=None, **k): F = M.Fit(y, err, sel=sel, **k); return np.array([F.best(F.terms(M.forecast(w, foot, var)))[0] for w in W])
f0, fA = C.Fit(foot, plain=1), C.Fit(foot); ix = [[g["id"] for g in f0.S].index(g["id"]) for g in M.S]
for nm, f in (("mytrue", f0), ("myfit", fA)):
    for w in range(4): M.Z[f"{W[w]}_{foot}_{nm}"] = np.array([np.interp(M.ls, C.LS, f.mu[w, i]) for i in ix])
z = np.load(os.path.join(C.H, "cache", f"tab_{foot}_base.npz"))
for r in (2,):
    g = C.Fit(foot, read=r)
    for w in range(4): M.Z[f"{W[w]}_{foot}_myfit2"] = np.array([np.interp(M.ls, C.LS, g.mu[w, i]) for i in ix])
print("==", foot); print("1 main lane's comparison: ", " | ".join("%s: %s" % (t, D(theirs(y, v))) for t, v in (("its forecasts", "base"), ("its, 448 orbits", "more"), ("its, arrived kept apart", "apart"), ("my half-number radii", "mytrue"), ("usual radius of my skies", "myfit"), ("the same, one nucleus", "myfit2"))), flush=True)
for q in (0, 1):
    t = []
    for v in ("base", "more", "apart"):
        f = C.Fit(foot, plain=1, quad=q)
        for w in range(4):
            for i, g in enumerate(M.S): f.mu[w, ix[i]] = np.interp(C.LS, M.ls, M.Z[f"{W[w]}_{foot}_{v}"][i])
        t.append("%s: %s" % (v, D(np.array([f.like(w, f.y).sum(1).min() for w in range(4)]))))
    print("2 my comparison C, bend %d, main lane's forecasts: " % q, " | ".join(t), "| mine:", D(np.array([(lambda f: f.like(w, f.y).sum(1).min())(C.Fit(foot, plain=1, quad=q)) for w in range(4)])), flush=True)
print("3 usual radius over effective radius, light / heavy galaxies, starts", M.Z["SS"])
for w in W:
    for nm, v in (("main", "base"), ("main, kept apart", "apart"), ("mine, half-number", "mytrue"), ("mine, skies", "myfit")): a = M.Z[f"{w}_{foot}_{v}"]; print("   %s %-18s" % (w, nm), np.round(np.exp(np.nanmedian(a[M.light], 0)), 2), "/", np.round(np.exp(np.nanmedian(a[~M.light], 0)), 2))
F = C.Fit(foot, full=1, cutoff=55); rng = np.random.default_rng(4); real = theirs(y, "base"); print("4 my made-up skies graded with the main lane's program; real:", D(real), "| scatter of y %.2f" % y.std())
for qt in (100, 65):
    F = C.Fit(foot, full=1, cutoff=55, quiet=qt)
    for w in range(4):
        for nm, ru in (("own best rule", F.G[F.like(w, F.y).sum(1).argmin()]), ("1.6 R_e", (np.log(1.6), 0, 0, 0.3, 0))):
            Y = [F.draw(w, ru, rng)[ix] for _ in range(n)]; X = np.array([theirs(q, "base") for q in Y]); E = lambda a, b: X[:, W.index(b)] - X[:, W.index(a)]
            print("  skies' spread x %.2f, truth %s, %-13s " % (qt / 100, W[w], nm) + " | ".join("%s-%s median %+.1f, <=-6 %.2f, >=6 %.2f, as far as real %.3f" % (a, b, np.median(E(a, b)), (E(a, b) <= -6).mean(), (E(a, b) >= 6).mean(), (E(a, b) <= real[W.index(b)] - real[W.index(a)]).mean()) for a, b in P3) + " | scatter %.2f" % np.median([q.std() for q in Y]), flush=True)
