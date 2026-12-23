#!/usr/bin/env python3
"""SWI1, AFTER THE FACT, changes no word.   python3 -B swi1_after.py weight | what
weight: which gas weight f the LEVEL of the edges asks for, by mass and gas share, dwarfs below 10^9 included; and how often made-up samples with the law true give an f as low as seen
what:   what the edge miss goes with, stars weighed inside: gas share, size, density, reach, pull at the edge; and age and colour where a spectrum exists
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import swi1 as S, numpy as np
E, A, P, L10, A0, F = S.E, S.A, S.P, S.L10, S.A0, S.F
def all_masses(G, lo=7.0):
    o = []
    for g in G:
        i = E.pick(g["r"], g["Rd"], "half"); mb = L10(g["Ms"] + g["Mg"]); i = i if i.any() else (g["r"] <= 0.5 * g["r"][-1])
        if mb >= lo and i.any(): o.append(dict(g, i=i, mb=mb, x=L10(g["Mg"] / g["Ms"]) - A.mid(np.clip(mb, 8.5, 11.5))))
    return o
if sys.argv[1] == "weight":
    G = all_masses(E.sparc()); o = S.pack(G); gs = L10(o["Mg"] / o["Ms"]); FF = np.arange(-0.5, 2.01, 0.1); rng = np.random.default_rng(5)
    for ft, a0 in A0.items():
        for lab, pr in (("stars weighed inside", None), ("stars held to 0.5 per unit light within 0.1 dex", 0.1)):
            Y = np.array([S.edge(o, a0, f, prior=pr)[0] for f in FF]); print(f"SPARC [{ft}], {lab}: edge miss (dex) at f = 1 and f = 0, and the f that makes the middle miss zero")
            for a, b in ((7, 8.5), (8.5, 9.25), (9.25, 10), (10, 10.6), (10.6, 12)):
                k = (o["mb"] >= a) & (o["mb"] < b); med = np.median(Y[:, k], 1); at = lambda m: float(np.interp(0, -m, FF)) if (np.diff(m) < 0).any() else np.nan; bt = [at(np.median(Y[:, k][:, rng.integers(0, k.sum(), k.sum())], 1)) for _ in range(200)]; print(f"   log mass {a:5.2f} to {b:5.2f}, n {k.sum():3d}, gas over stars {10 ** np.median(gs[k]):.2f}: f=1 {med[np.argmin(abs(FF - 1))]:+.3f}, f=0 {med[np.argmin(abs(FF))]:+.3f} (each +- {1.25 * np.std(Y[15, k]) / k.sum() ** .5:.3f}); f wanted {at(med):+.2f} ({np.percentile(bt, 16):+.2f} to {np.percentile(bt, 84):+.2f})")
    a0 = A0["canonical"]; T = {w: S.sample(w) for w in ("sparc", "fresh")}; e = {"sparc": 0.14, "fresh": 0.18}; n = 0; R = []
    for _ in range(100):
        f = {}
        for w in T: q = S.pack(S.fake(T[w], rng, a0)); f[w] = S.weight([S.edge(q, a0, v)[0] for v in F], q)
        R.append(sum(f[w] / e[w] ** 2 for w in f) / sum(e[w] ** -2 for w in f))
    print(f"law true, 100 made-up pairs of samples (chance only): f of both joined {np.mean(R):+.2f} +- {np.std(R):.2f}; as low as +0.06 in {np.mean(np.array(R) <= 0.06):.0%}")
if sys.argv[1] == "what":
    for w in ("sparc", "fresh"):
        G = S.sample(w); o = S.pack(G); l = (np.arange(len(G)), o["last"]); a0 = A0["canonical"]; y, u = S.edge(o, a0); q = S.pack(S.fake(G, np.random.default_rng(1), a0)); ms = L10(o["Ms"]) + u; b = np.maximum(o["st"][l] * 10 ** u + o["gs"][l], 1)
        C = {"gas share": o["x"], "star size": L10(o["Rd"]), "density of all ordinary matter": o["mb"] - 2 * L10(o["Rd"]), "last ring in kpc": L10(o["r"][l]), "last ring in disc lengths": L10(o["r"][l] / o["Rd"]), "ordinary pull at the edge": L10(b / o["r"][l] / a0), "slope of the curve inside to edge": np.array([L10(g["V"][-1] / np.median(g["V"][g["i"]])) for g in G])}; W = S.draws(len(y), np.random.default_rng(2), 200)
        for nme, c in C.items():
            z = dict(o, x=c); p = S.slope(y, z)[0]; s = np.std([S.slope(y, z, v)[0] for v in W]); p2 = S.slope(y, o, cols=(c,)) if nme != "gas share" else None; s2 = np.std([S.slope(y, o, v, cols=(c,)) for v in W], 0) if p2 is not None else None; print(f"[{w}] edge miss on {nme:34s}: alone {p:+.3f} +- {s:.3f} ({p / s:+.1f}, per spread {p * np.std(c):+.3f})" + (f" | with gas share: gas share {p2[0]:+.3f} +- {s2[0]:.3f}, this {p2[1]:+.3f} +- {s2[1]:.3f}" if p2 is not None else ""), flush=True)
print(S.TAIL)
