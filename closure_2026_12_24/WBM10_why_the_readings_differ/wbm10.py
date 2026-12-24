#!/usr/bin/env python3
"""WBM10 (rules: FROZEN_CRITERIA.md, 79ca906bfa).  Run per footing (canonical | alt), one process each:
  python3 -B wbm10.py skies FOOT     sets, contrasts, joined reading and planted kinds on made-up skies -> _external_data/wbm10/skies_FOOT.pkl   (no real speed)
  python3 -B wbm10.py fits FOOT      the frozen fit on made-up skies, with and without the middle pairs -> _external_data/wbm10/fits_FOOT.pkl    (no real speed)
  python3 -B wbm10.py checks         C1 to C4                                                           -> wbm10_checks.json
  python3 -B wbm10.py real           the one reading                                                    -> wbm10.json"""
from wbm10_lib import *
import pickle, time
OUT = os.path.join(L9.EXT, "wbm10"); POOLS = ("strong", "middle", "close"); PART = {"first": ("all", "mix"), "second": ("near", "all"), "whole": ("near", "mix"), "raw": ("raw", "mix")}; GAPSIZE = .45


def wmeds(R, w):
    """weighted middles of every row of R; w one row of weights or one for each row"""
    o = np.argsort(R, 1); v = np.take_along_axis(R, o, 1); q = w[o] if w.ndim == 1 else np.take_along_axis(w, o, 1); c = np.cumsum(q, 1); h = c[:, -1] / 2; t = c - q / 2; i = np.clip((t < h[:, None]).sum(1), 1, R.shape[1] - 1); j = np.arange(len(R)); f = (h - t[j, i - 1]) / (t[j, i] - t[j, i - 1]); return v[j, i - 1] + f * (v[j, i] - v[j, i - 1])


def tomix(p, a, b):
    """weights on the pairs b with the means, squares and colour tails of the pairs a"""
    C = [(p[k] - p[k][a].mean()) / p[k][a].std() for k in PROP]; C = C + [np.minimum(c, 5) ** 2 for c in C] + [t(p[k]).astype(float) for k in ("xb", "xf") for t in (lambda x: x > .1, lambda x: x < -.1, lambda x: x > .2)]
    C = np.stack([c for c in C if c[a].std() > 0 and c[b].std() > 0], 1); G = C[b] - C[a].mean(0); lam = np.zeros(C.shape[1])
    for _ in range(400):
        u = G @ lam; w = np.exp(u - u.max()); w /= w.sum(); g = w @ G; H = (G * w[:, None]).T @ G - np.outer(g, g) + 1e-9 * np.eye(len(g)); d = np.linalg.solve(H, g); lam -= d * min(1, 2 / max(1e-9, np.abs(G @ d).max()))
        if np.max(abs(g)) < 1e-8: break
    return w, float(np.max(abs(g)))


def everyset(D, f):
    S = {}
    for z in "UR":
        for pool in POOLS:
            s = D.sets(z, f, pool); p, n0 = D.joined(z, "close" if pool == "close" else "wide"); y = p["gN"] / A0[f]; wide = np.arange(len(y)) < (n0 or len(y))
            s["mix"], off = (s["one"], 0) if pool == "strong" else tomix(p, np.flatnonzero((y > 4) & wide), s["b"] + (n0 or 0)); s["off"] = max(s["off"], off); s["eff"]["mix"] = round(1 / float((s["mix"] ** 2).sum())); S[z, pool] = s
        p = D.P[z]; s = S[z, "strong"]; a, b = s["a"], s["b"]; d, j = cKDTree(M5.feats(p, b, z)).query(M5.feats(p, a, z), k=10); q = np.bincount(j.ravel(), minlength=len(b)).astype(float); i = np.flatnonzero(q); w, _ = balance(p, a, b[i], q[i]); s["ten"] = np.zeros(len(b)); s["ten"][i] = w; T = D.m5(z, f); s["wbm5"] = T
    return S


def m5(self, z, f):
    x = L9.Lane.sets(self, z, f, way="wbm5"); return dict(a=x["ni"], b=x["di"], w=x["dw"] / x["dw"].sum())


Data.m5 = m5


def contrasts(S, R):
    """R[list]: rows of r. Returns [zone, pool, part] -> one number for each row, and the middle of the weak pairs and of the strong mix"""
    o = {}
    for (z, pool), s in S.items():
        x = R[s["list"]][:, s["b"]]; L = {k: wmeds(x, s[k]) for k in ("mix", "all", "near", "raw")}
        for k, (a, b) in PART.items(): o[z, pool, k] = L[a] - L[b]
        if pool == "strong": o[z, "ref"] = L["mix"]; o[z, "weak"] = wmeds(R[z][:, s["a"]], np.ones(len(s["a"])))
    return o


def walk(S, V):
    """steps 3 to 7 on speeds: ln ratio of the middle speed of the weak pairs over their partners"""
    o = {}
    for z in "UR":
        s = S[z, "strong"]; x = np.log(V[z]); wk = wmeds(x[:, s["a"]], np.ones(len(s["a"]))); T = s["wbm5"]
        for n, k in (("3 all strong", "one"), ("4 all, balanced", "all"), ("5 ten nearest", "ten"), ("6 three nearest, balanced", "near")): o[n, z] = wk - wmeds(x[:, s["b"]], s[k])
        o["7 three nearest, WBM5", z] = wmeds(x[:, T["a"]], np.ones(len(T["a"]))) - wmeds(x[:, T["b"]], T["w"])
    return o


def kinds(D, S, f):
    """five smooth functions of kind for every pair of every list, in spreads of the strong pairs of its zone"""
    H = {}
    for z in "UR":
        s = S[z, "strong"]; p = D.P[z]; ks = ("MGb", "MGf", "xb", "xf", "dist", "lnerr", "ruwe"); m = {k: (p[k][s["b"]].mean(), p[k][s["b"]].std()) for k in ks}; c = {k: (p[k][s["a"]].mean() - m[k][0]) / m[k][1] for k in ks}
        for l in (z, "c" + z):
            q = {k: np.clip((D.P[l][k] - m[k][0]) / m[k][1], -4, 4) for k in ks}; H[l] = {"faint star's brightness squared": q["MGf"] ** 2, "colour times brightness": q["xf"] * q["MGf"], "distance times error": q["dist"] * q["lnerr"], "image quality squared": q["ruwe"] ** 2, "bump at the weak pairs' kind": np.exp(-.5 * sum((q[k] - c[k]) ** 2 for k in ks) / 1.5 ** 2)}
    return H


def skies(f):
    t = time.time(); D = Data(); S = everyset(D, f); J = dict(S=S); lists = ("U", "R", "cU", "cR"); R = lambda case, g, n=None: {l: D.r(l, D.sky(case, l, g)[:n]) for l in lists}
    for case in ("main", "known", "published", "nohidden"):
        for h, g in (("N", "N"), ("B", "B_" + f)):
            J[case, h] = contrasts(S, R(case, g)); J[case, h, "walk"] = walk(S, {z: D.sky(case, z, g) for z in "UR"}); print(f, case, h, "%.0f s" % (time.time() - t), flush=True)
    H = kinds(D, S, f); base = R("main", "N", 48); c0 = contrasts(S, base); gap = {z: J["main", "B", "walk"]["7 three nearest, WBM5", z].mean() - J["main", "N", "walk"]["7 three nearest, WBM5", z].mean() for z in "UR"}; J["gap"] = gap
    for nm in H["U"]:                                                    # planted: slower by amp * h; amp found by two rounds so that the strong pairs show GAPSIZE of the boost, near and far apart
        amp = {}; out = {}
        for z in "UR":
            s = S[z, "strong"]; e = float((s["near"] - s["mix"]) @ H[z][nm][s["b"]]); a = GAPSIZE * gap[z] / e if e else 0.
            for _ in range(3):
                x = base[z][:, s["b"]] - a * H[z][nm][s["b"]]; g = -(wmeds(x, s["near"]) - wmeds(x, s["mix"]) - c0[z, "strong", "whole"]).mean(); a *= GAPSIZE * gap[z] / g
            amp[z] = a
        c = contrasts(S, {l: base[l] - amp[l[-1]] * H[l][nm] for l in lists}); J["planted", nm] = dict(amp=amp, spread={z: float(amp[z] * H[z][nm][S[z, "strong"]["b"]].std()) for z in "UR"}, c={k: float(-(c[k] - c0[k]).mean() / gap[k[0]]) for k in c if len(k) == 3}); print(f, nm, "%.0f s" % (time.time() - t), flush=True)
    pickle.dump(J, open(os.path.join(OUT, "skies_%s.pkl" % f), "wb"))


FITS = {"1 frozen fit": lambda y: np.ones(len(y), bool), "2 fit without middle pairs": lambda y: (y < 1) | (y > 4)}


def fits(f, n=128):
    D = Data(); o = {}; t = time.time()
    for h, g in (("N", "N"), ("B", "B_" + f)):
        for z in "UR":
            V = D.sky("main", z, g); y = D.P[z]["gN"] / A0[f]
            for nm, k in FITS.items(): o[h, nm, z] = np.array([D.fit(z, V[i], np.zeros(len(y)), f, keep=k(y))[0] for i in range(n)]); print(f, h, z, nm, "%.0f s" % (time.time() - t), flush=True)
    pickle.dump(o, open(os.path.join(OUT, "fits_%s.pkl" % f), "wb"))


if __name__ == "__main__":
    if sys.argv[1] in ("skies", "fits"): globals()[sys.argv[1]](sys.argv[2])
    else:
        import wbm10_read as Q; getattr(Q, sys.argv[1])()
