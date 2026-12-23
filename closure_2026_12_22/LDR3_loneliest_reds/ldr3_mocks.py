#!/usr/bin/env python3
"""LDR3 invented skies for the one-line fit, before any real speed. law: real hosts and places, speeds from the law with one level 0.76 for all sizes, over a floor as large as pairs moved by 6000 km/s say. halo: hosts and companions drawn from the simulated samples, as many per bin of star mass as the real ones. python3 -W ignore -B ldr3_mocks.py <B|C> <law|halo> <noise> <seed> -> tmp/lm_*.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr3_line import *
if __name__ == "__main__":
    nm, tr, no, sd = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); rng = np.random.default_rng(1000 * sd + "BCDE".index(nm) + 10 * (tr == "law")); f = "canonical"; R = real(nm); LH = heldln(R, f, nb=0)[0]; o = []; e = EB[list(USE[nm]) + [USE[nm][-1] + 1]]
    if tr == "law":
        Mv = real(nm + "_moved"); bn = lambda S: np.clip(np.searchsorted(MC, S["lm"][S["i"]], side="right"), 0, 2) * 10 + np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9); fl = np.clip(np.bincount(bn(Mv), minlength=30) / np.maximum(np.bincount(bn(R), minlength=30), 1), 0, .9)[bn(R)]; w = weights(R); r = np.clip(np.searchsorted(ED, R["R"], side="right") - 1, 0, 9); npf = nprof(np.bincount(r, w * (1 - fl), 10), ED); T = table(npf, f, "plant"); s = np.sqrt(width(R["lm"][R["i"]] * LN10 + LH[R["i"]] + np.log(.76), np.clip(R["R"], 30, 450), T) ** 2 + ZERR[nm] ** 2)
    else: S = simlone(nm, float(no)); LS = simheld(R, S, f); own = np.split(np.argsort(S["i"], kind="stable"), np.cumsum(np.bincount(S["i"], minlength=len(S["lm"])))[:-1]); want = [int((R["has"] & (R["lm"] >= a) & (R["lm"] < b)).sum()) for a, b in zip(e[:-1], e[1:])]; pool = [np.flatnonzero(S["has"] & (S["lm"] >= a) & (S["lm"] < b)) for a, b in zip(e[:-1], e[1:])]
    for m in range(12):
        if tr == "law": X = dict(R); bg = rng.random(len(s)) < fl; X["dv"] = np.where(bg, rng.uniform(-WW, WW, len(s)), rng.standard_normal(len(s)) * s); L = LH
        else:
            h = np.concatenate([rng.choice(p, n, p=S["hw"][p] / S["hw"][p].sum()) for p, n in zip(pool, want)]); I, K = [], []
            for t, x in enumerate(h): k = own[x]; p = np.minimum(S["c"][k] / (10 * S["hw"][x]), 1.); u = rng.random(len(k)) < p; u = u if u.any() else np.arange(len(k)) == rng.choice(len(k), p=p / p.sum()); I.append(np.full(u.sum(), t)); K.append(k[u])
            k = np.concatenate(K); X = ready(dict(lm=S["lm"][h], ok=np.ones(len(h), bool), i=np.concatenate(I), R=S["R"][k], dv=S["dv"][k], dl=S["dl"][k])); L = LS[h]
        npf = places(X, weights(X)) if m == 0 else npf; q = peak(surface(X, L, f, nm, multi(X, 0), npf, "fit"))[0]; o.append([float(q[0]), float(q[1]), int(((X["R"] < 300) & (X["lm"][X["i"]] >= e[0])).sum())])
    json.dump(o, open(os.path.join(T3, f"lm_{nm}_{tr}_{no}_{sd}.json"), "w")); q = np.array(o); print(nm, tr, no, sd, "a %+.2f +- %.2f b %+.2f +- %.2f pairs %d" % (q[:, 0].mean(), q[:, 0].std(), q[:, 1].mean(), q[:, 1].std(), q[:, 2].mean()), flush=True)
