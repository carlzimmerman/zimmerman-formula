#!/usr/bin/env python3
"""LDR3 a fairer rival (post hoc, after the word of A1 was read): simulated halos whose masses are set by the REAL number of companions. In each bin of star mass the simulated lonely galaxies are weighted by halo mass to the power t, t chosen so that companions per host (inside 300 kpc, floor off, heavier than 10^9.3 on both sides) are as many as really seen; then the one-line fit. No speed enters t beyond taking the floor off. python3 -W ignore -B ldr3_count.py <A|B> <noise> -> tmp/count_*.json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from ldr3_line import *; from scipy.optimize import brentq; CM = 9.3
if __name__ == "__main__":
    nm, no = sys.argv[1], sys.argv[2]; R = real(nm, True); S = simlone(nm, float(no)); lone = np.concatenate([np.load(os.path.join(T3, f"sim_{nm}_{x}_{no}_2650_-11.npz"))["lone"] for x in range(3)]); rng = np.random.default_rng(3)
    def cnt(X, k, w, nh): i = X["i"]; q = k[i] & (X["R"] < 300) & (X["lm"][i] + X["dl"] > CM); d = np.abs(X["dv"][q]); ww = w[i][q] * (X["c"][q] / 10. if "c" in X else 1.); return (ww[d < 800].sum() - ww[(d >= 1200) & (d < 2000)].sum()) / nh
    tl = np.ones(len(S["lm"])); info = []; sh = np.ones((9, len(S["lm"])))
    for b in USE[nm]:
        kr = (R["lm"] >= EB[b]) & (R["lm"] < EB[b + 1]); ks = (S["lm"] >= EB[b]) & (S["lm"] < EB[b + 1]); one = np.ones(len(R["lm"])); n0 = cnt(R, kr, one, kr.sum()); q = kr[R["i"]] & (R["R"] < 300) & (R["lm"][R["i"]] + R["dl"] > CM); e = q.sum() ** .5 / kr.sum(); mv = S["mv"]; m0 = np.average(mv[ks], weights=lone[ks]); f = lambda t: np.exp(np.clip(t * (mv - m0), -30, 30)); g = lambda t: cnt(S, ks, f(t), (f(t) * lone)[ks].sum()); G = np.linspace(-8, 8, 33); y = np.array([g(t) for t in G])
        def solve(n): u = np.flatnonzero((y[:-1] - n) * (y[1:] - n) <= 0); u = u[np.argmin(np.abs(G[u]))] if len(u) else None; return brentq(lambda t: g(t) - n, G[u], G[u + 1]) if u is not None else float(G[np.argmin(np.abs(y - n))])
        t = solve(n0); tl[ks] = f(t)[ks]
        for j in range(8): sh[j + 1][ks] = f(solve(n0 + e * rng.standard_normal()))[ks]
        w = lone * f(t); med = lambda w: float(np.interp(.5, np.cumsum(w[ks][np.argsort(mv[ks])]) / w[ks].sum(), np.sort(mv[ks]))); info.append(dict(real=n0, err=e, sim=g(0.), t=t, reach=g(t), m0=med(lone), m1=med(w)))
    print(nm, no, "companions per host real (error) / simulated / after weighting; median log halo mass before -> after: " + "  ".join(f"{x['real']:.3f} ({x['err']:.3f}) / {x['sim']:.3f} / {x['reach']:.3f}; {x['m0']:.2f} -> {x['m1']:.2f}" for x in info), flush=True); hw = S["hw"].copy(); o = dict(info=info)
    for f in FT:
        L = simheld(R, S, f); S["hw"] = hw * tl; q = line3(S, L, f, nm, nb=8, key="c"); r = []
        for j in range(8): S["hw"] = hw * sh[j + 1]; r.append(line3(S, L, f, nm, nb=0, key="c")[0])
        o[f] = dict(q=q.tolist(), counts=np.array(r).tolist()); r = np.array(r); print(f"{nm} {no} [{f}] halos weighed by companions: level {np.exp(q[0, 0]):.2f} +- {np.hypot(q[1:, 0].std(), r[:, 0].std()):.2f} slope {q[0, 1]:+.2f} +- {q[1:, 1].std():.2f} (draws) +- {r[:, 1].std():.2f} (counts)", flush=True)
    json.dump(o, open(os.path.join(T3, f"count_{nm}_{no}.json"), "w"))
