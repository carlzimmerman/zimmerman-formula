#!/usr/bin/env python3
"""SWI1, section 10 (printed, no word) and AFTER THE FACT: the same test for halos. Every galaxy weighs its stars inside with THAT model true, then the model forecasts its edge.   python3 -B swi1_halos.py sparc | fresh
Two questions at once: does the edge miss go with gas share at one mass (slope), and is it zero on the mean at every mass (level)?
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import swi1 as S, numpy as np, math
E, P, D, A, L10, A0, U = S.E, S.P, S.D, S.A, S.L10, S.A0, S.U
def edge(G, m, a0, own=0.03):
    n = [len(g["r"]) for g in G]; c = lambda k: np.concatenate([g[k] for g in G]); e = lambda k: np.repeat([float(g[k]) for g in G], n); r, V, eV, st, gs, i = (c(k) for k in ("r", "V", "eV", "st", "gs", "i")); Ms, Mg = e("Ms"), e("Mg"); j = np.repeat(np.arange(len(G)), n); last = np.cumsum(n) - 1; s2 = (eV / V / math.log(10)) ** 2 + own ** 2; C, R = [], []
    for u in U:
        q = 10 ** u; b = st * q + gs; f = S.speed(st * q, gs, r, a0, 1.0 if m == "law" else 0.0) if m in ("law", "gas0") else D.fore(dict(r=r, Ms=Ms * q, Mg=Mg, st=np.where(b > 1, st * q, 1.0), gs=np.where(b > 1, gs, 0.0)), m, a0); y = L10(V) - f; C.append(np.bincount(j, np.where(i, y * y / s2, 0))); R.append(y[last])
    C, R = np.array(C), np.array(R); w = np.exp(-0.5 * (C - C.min(0))); w /= w.sum(0); return (w * R).sum(0), (w * U[:, None]).sum(0)
w = sys.argv[1]; G = S.sample(w); full = G
if w == "sparc":
    full = []
    for g in E.sparc():
        i = E.pick(g["r"], g["Rd"], "half"); i = i if i.any() else (g["r"] <= 0.5 * g["r"][-1]); mb = L10(g["Ms"] + g["Mg"])
        if i.any(): full.append(dict(g, i=i, mb=mb, x=L10(g["Mg"] / g["Ms"]) - A.mid(np.clip(mb, 8.5, 11.5))))
o, O = S.pack(G), S.pack(full); W = S.draws(len(G), np.random.default_rng(2), 200); T = ((7, 9), (9, 9.75), (9.75, 10.4), (10.4, 12)); rng = np.random.default_rng(3); a0 = A0["canonical"]; mk = [edge(S.fake(G, rng, a0), "law", a0)[0] for _ in range(20)]; z = np.mean([S.slope(v, o)[0] for v in mk])
print(f"[{w}, canonical] slope: false trend {z:+.3f} (law true) taken off, chance error; level: middle edge miss in dex by log ordinary mass " + ", ".join(f"{a} to {b} (n {((O['mb'] >= a) & (O['mb'] < b)).sum()})" for a, b in T))
for m in ("law", "gas0", "count", "moster", "behroozi", "lensing"):
    y, u = edge(G, m, a0); Y, _ = edge(full, m, a0); b = S.slope(y, o)[0]; s = np.std([S.slope(y, o, v)[0] for v in W]); lv = [(np.median(Y[k]), 1.25 * np.std(Y[k]) / max(k.sum(), 1) ** .5) if (k := (O["mb"] >= a) & (O["mb"] < c)).sum() > 4 else (np.nan, np.nan) for a, c in T]; r = y - np.median(y); print(f"  {m:9s} slope {b - z:+.3f} +- {s:.3f} | level " + ", ".join(f"{a:+.3f} +- {c:.3f}" for a, c in lv) + f" | spread of single edges {1.4826 * np.median(abs(r)):.3f} | star factor {np.median(u):+.2f}", flush=True)
print(S.TAIL)
