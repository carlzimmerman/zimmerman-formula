#!/usr/bin/env python3
"""SWI1, AFTER THE FACT, second look, changes no word.   python3 -B swi1_after2.py size | age
size: is the trend of the edge miss with star size made by the method? made-up samples through the same fit; and the blur of the beam
age:  the fresh galaxies with an SDSS spectrum (GSP2's match): does age go with the edge miss when star masses are free?
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True
import swi1 as S, numpy as np
E, P, L10, A0 = S.E, S.P, S.L10, S.A0; a0 = A0["canonical"]
def two(o, y, W=None):
    f = lambda w: S.slope(y, o, w, cols=(L10(o["Rd"]),)); p = f(None); return p if W is None else (p, np.std([f(w) for w in W], 0))
if sys.argv[1] == "size":
    for w in ("sparc", "fresh"):
        G = S.sample(w); o = S.pack(G); W = S.draws(len(G), np.random.default_rng(2), 200); rng = np.random.default_rng(12); p, s = two(o, S.edge(o, a0)[0], W); pl, sl = two(o, S.edge(o, a0, weigh=False)[0], W); print(f"[{w}] real, both in one fit: weighed inside: gas share {p[0]:+.3f} +- {s[0]:.3f}, star size {p[1]:+.3f} +- {s[1]:.3f} | listed stars: gas share {pl[0]:+.3f} +- {sl[0]:.3f}, star size {pl[1]:+.3f} +- {sl[1]:.3f}")
        first = np.array([g["r"][0] / g["Rd"] for g in G]); k = np.array([g["r"][g["i"]][0] >= 2 * (g["r"][1] - g["r"][0]) for g in G]); H = [g for g, a in zip(G, k) if a]
        if len(H) > 40: q = S.pack(H); W2 = S.draws(len(H), np.random.default_rng(3), 200); p, s = two(q, S.edge(q, a0)[0], W2); print(f"   weighing rings at least two ring steps out, n {len(H)}: gas share {p[0]:+.3f} +- {s[0]:.3f}, star size {p[1]:+.3f} +- {s[1]:.3f}")
        def smear(g, by): r = g["r"]; h = (r[1] - r[0]); return dict(g, V=g["V"] * (1 - by * np.exp(-(r / h) / 1.0) * np.clip(2 * g["Rd"] / h, 0.5, 2) ** -1))
        for lab, t, kw, by in (("law true", "law", {}, 0), ("law true, inner rings blurred by the beam", "law", {}, 0.5), ("halos, Moster", "moster", {}, 0), ("halos, lensing", "lensing", {}, 0), ("gas without extra pull", "gas0", {}, 0)):
            R = []
            for _ in range(30):
                Q = S.fake(G, rng, a0, t, **kw); q = S.pack([smear(g, by) for g in Q] if by else Q); R.append(two(q, S.edge(q, a0)[0]))
            print(f"   made-up, {lab:42s}: gas share {np.mean(R, 0)[0]:+.3f} +- {np.std(R, 0)[0]:.3f}, star size {np.mean(R, 0)[1]:+.3f} +- {np.std(R, 0)[1]:.3f}", flush=True)
if sys.argv[1] == "age":
    sys.path.insert(0, os.path.join(S.HERE, "..", "GSP2_ages_from_spectra")); import gsp2 as Q; old = E.mk; E.mk = lambda n, D_, a, *r: dict(old(n, D_, a, *r), at=(a["ra"], a["dec"], a["z"] * Q.C_ if a["z"] > 0 else np.nan), gr=a["gr"]); G = S.sample("fresh"); at = np.array([g["at"] for g in G]); T = Q.spectra(); m = Q.fibres(at[:, 0], at[:, 1], at[:, 2], T); H = [g for g, i in zip(G, m) if i >= 0]; d = T[m[m >= 0], 4]; o = S.pack(H); W = S.draws(len(H), np.random.default_rng(4), 300); c = np.array([g["gr"] for g in H]); s_ = L10(o["Rd"]); rng = np.random.default_rng(6)
    for ft, a in A0.items():
        y, u = S.edge(o, a); yl = S.edge(o, a, weigh=False)[0]; mk = [S.edge(S.pack(S.fake(H, rng, a)), a)[0] for _ in range(30)]
        for lab, cols in (("age", (d,)), ("size, age", (s_, d)), ("size, colour", (s_, c)), ("size, age, colour", (s_, d, c))):
            f = lambda y, w=None: S.slope(y, o, w, cols=cols); p, e, z, pl = f(y), np.std([f(y, w) for w in W], 0), np.mean([f(v) for v in mk], 0), f(yl); print(f"[{ft}] n {len(H)}, stars weighed inside: gas share {p[0] - z[0]:+.3f} +- {e[0]:.3f}, " + ", ".join(f"{n} {a_ - z_:+.3f} +- {e_:.3f}" for n, a_, z_, e_ in zip(lab.split(", "), p[1:], z[1:], e[1:])) + f" | listed stars: {', '.join(f'{v:+.3f}' for v in pl)}", flush=True)
        print(f"   [{ft}] star factor asked for against age: {S.slope(u, o, cols=(d,))[1]:+.2f} dex per unit of Dn4000")
print(S.TAIL)
