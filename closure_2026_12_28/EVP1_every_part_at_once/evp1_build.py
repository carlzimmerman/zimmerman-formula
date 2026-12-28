#!/usr/bin/env python3
"""EVP1 tables, built once (FROZEN_CRITERIA.md). python3 -W ignore -B evp1_build.py light | milky
light: near and far light of our lone galaxies (WLS1, repaired) as a linear answer to mass in shells round a lens of given ordinary mass -> evp1_light.json
milky: MWF1's own fit with a flat share q of the calm part and a free halo beside it -> evp1_milky.json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time
for v_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v_] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(HERE, "..", ".."); mode = sys.argv[1]; T0 = time.time()
import numpy as np
LGM = np.arange(8.5, 11.51, .5); EDGE = np.geomspace(3., 3000., 23); RS = np.sqrt(EDGE[1:] * EDGE[:-1])
if mode == "light":
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_23", "GWP16_light_of_lone_galaxies")); import gwp16_lib as Q; from gwp16_lib import heights, bfit, jack, lawmass, ring, proj, NEAR, OUT, ALL, RM
    F = Q.Field(); m = F.tm(); s = F.s; d = .06; RES = {}; print("field", round(time.time() - T0), "s", flush=True)
    def shell(a, b): r = np.geomspace(a, b, 13); r = np.sqrt(r[1:] * r[:-1]); w = np.full(12, 1 / 12); f = lambda x: proj(r, w, x); u, v = RM * np.exp(-d), RM * np.exp(d); return ring((f(RM) / (np.pi * RM ** 2) - (f(v) - f(u)) / (np.pi * (v ** 2 - u ** 2)))[None] / 1e6)[0]
    gr = np.arange(9.5, 11.31, .05); KS = []
    for q in (F.rad, ~F.rad): K = np.exp(-.5 * ((s.lmd.values[q][None] - gr[:, None]) / .07) ** 2); K /= K.sum(1, keepdims=True); KS.append((q, K, K @ s.lmd.values[q]))
    XL = np.clip((F.lm - gr[0]) / .05, 0, len(gr) - 1.001); IL = XL.astype(int); FL = (XL - IL)[:, None]
    def lin(T):
        """LSP1's spread over discs of like star mass without its logarithms: a sum of shells can be negative, and it must stay a sum"""
        t = 0
        for q, K, mu in KS: y = K @ T[q]; t = t + (y + np.gradient(y, mu, axis=0) * (gr - mu)[:, None]) / 2
        return (1 - FL) * t[IL] + FL * t[IL + 1]
    S = [shell(a, b) for a, b in zip(EDGE[:-1], EDGE[1:])]; PT = ring((1 / (np.pi * RM ** 2) / 1e6)[None])[0]; old = None
    for ft in ("canonical", "alt"):
        lm = lawmass(s, ft); M = 10 ** lm; x = np.clip((lm - LGM[0]) / .5, 0, len(LGM) - 1.001); i = x.astype(int); f = x - i; law = "law " + ft
        if old is None or not np.allclose(old[0], lm):
            tot = []
            for b in range(len(LGM)):
                w = np.where(i == b, 1 - f, 0) + np.where(i + 1 == b, f, 0); nm = ["p%d" % b] + ["s%d" % k for k in range(len(S))]
                for n, y in zip(nm, [PT] + S): F.T[n] = lin((M * w)[:, None] * y[None])
                B = F.sums([law] + nm).sum(0); tot.append(B[..., 8:])
                for n in nm: del F.T[n]
            old = (lm, np.stack(tot, -2))                        # set, class, ring, mass node, point and shells
        B = F.sums(Q.WG.names(ft)); g = lambda q: jack(lambda y: heights(y, m, q, bfit(y, q), 0, ALL, (NEAR, OUT)), B); a, _, c = g((0,)); n, en, _ = g((0, 1)); L = B.sum(0)[..., 7]; o = {}
        for tag, st, rg in (("near01", (0, 1), NEAR), ("near0", (0,), NEAR), ("far0", (0,), OUT)): o[tag] = (np.einsum("cr,ScrbK->bK", m[:, slice(*rg)], old[1][list(st)][:, :, slice(*rg)]) / np.einsum("cr,Scr->", m[:, slice(*rg)], L[list(st)][:, :, slice(*rg)])).tolist()
        RES[ft] = dict(resp=o, near=float(a[0]), far=float(a[1]), cov=c.tolist(), height=float(n[0]), eheight=float(en[0]), lgm_median=float(np.median(lm))); print(ft, {k: (np.round(v, 3).tolist() if isinstance(v, list) else v) for k, v in RES[ft].items() if k != "resp"}, round(time.time() - T0), "s", flush=True)
    json.dump(dict(LGM=LGM.tolist(), EDGE=EDGE.tolist(), SYS=float(Q.SYS), feet=RES), open(os.path.join(HERE, "evp1_light.json"), "w"))
if mode == "milky":
    from multiprocessing import get_context
    p_ = os.path.join(REPO, "closure_2026_12_24", "MWF1_milky_way_with_free_ordinary_matter", "mwf1.py"); src = open(p_).read(); ns = {"__file__": p_, "__name__": "mwf1_read"}; exec(compile(src.split('if __name__ == "__main__":')[0], p_, "exec"), ns)
    QS, FS = (0., .25, .5, .75, 1.), (0., 3e9, 1e10, 3e10, 7e10); old_pred = ns["pred"]; ball, nfw, RIN, ROFF, ZK = (ns[k] for k in ("ball", "nfw", "RIN", "ROFF", "ZK"))
    h = nfw((12.1, 0.)); H20 = float(h(np.array([20.]))[0])
    def pred(kind, foot, p, q=None, eps=.003):
        if isinstance(kind, tuple): w, f = kind; n = old_pred(float(w), foot, p, None, eps); k = f / H20; return n if f == 0 else ball(n, k * h(RIN), k * h(np.hypot(ROFF, ZK)))
        return old_pred(kind, foot, p, q, eps)
    ns["pred"] = pred
    def job(a): foot, w, f = a; o = ns["fit"]((w, f), foot); return dict(foot=foot, q=w, free20=f, chi2=o["chi2"], p=o["p"], word=o["word"], V=o["V"], dV=o["dV"], par=o["par"], t=o["t"])
    with get_context("fork").Pool(4) as P: R = P.map(job, [(f, w, x) for f in ("canonical", "alt") for w in QS for x in FS], chunksize=2)
    json.dump(dict(Q=QS, F=FS, H20=H20, fits=R), open(os.path.join(HERE, "evp1_milky.json"), "w"))
    for r in R: print("%-9s flat share %.2f free mass inside 20 kpc %7.0e: chi-square %5.1f, %s; misses %s" % (r["foot"], r["q"], r["free20"], r["chi2"], r["word"], " ".join("%+.1f" % x for x in r["dV"])))
print(round(time.time() - T0), "s")
