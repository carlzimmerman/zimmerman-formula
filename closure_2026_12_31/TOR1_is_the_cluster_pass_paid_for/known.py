#!/usr/bin/env python3
"""TOR1, part A, known answers KA1 to KA3 of energy.py on the round halo at rest on the law.   python3 -B known.py"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import energy as N, tor1 as T
ok = lambda b: "PASS" if b else "FAIL"; ALL = []
def start(gal, n, draw=1): x, v, m, Re = T.galaxy(gal, n, np.random.default_rng(draw)); return x[8000:], m[-1]
# the two forms of the sum against each other
x, m = start("3e10", 10000); g = N.Grid(64, 4, 256, np.array([500., 0, 0])); D = g.D(x, m, 4.); H, a = g.slope(D, x[:400], 4.); N.GPU = False; D2 = g.D(x, m, 4.); H2, a2 = g.slope(D2, x[:400], 4.); N.GPU = True
e = [np.abs(p-q).max()/np.abs(q).max() for p, q in ((D, D2), (H, H2), (a, a2))]; ALL.append(max(e) < 1e-4); print(f"{ok(ALL[-1])} KA0. graphics processor against C, largest difference over largest value: D {e[0]:.1e}, height {e[1]:.1e}, pull {e[2]:.1e}")
for gal, A in (("3e10", 128), ("1e11", 224)):
    q = N.law(gal); x, m = start(gal, 10000); r = np.linalg.norm(x, axis=1); at = lambda k, R: np.interp(R, q["r"], q[k]); rng = np.random.default_rng(3)
    print(f"{gal}: edge {q['edge']:.1f} kpc, calm charge {q['M']:.3e} Msun (the bits: {m*len(x):.3e}); by one-dimensional integrals push {q['push']:.3e}, wall {q['wall']:.3e}, depth of the wall {q['W'][0]:.0f}")
    for s, h in (((3, 3), (3, 2), (5, 4), (5, 3), (8, 4), (12, 4)) if gal == "3e10" else ((3, 4), (3, 3), (5, 4), (8, 5.6), (12, 5.6))):
        g = N.Grid(A, h, 2*A, off=(.37, -.21, .13)); D = g.D(x, m, s); P, W = g.F(D); rows = []; vote = s in (3, 5)
        pts = np.concatenate([(lambda u: u/np.linalg.norm(u, axis=1)[:, None]*f*q["edge"])(rng.normal(size=(200, 3))) for f in (.2, .4, .6, .8)]); Hp, ap = g.slope(D, pts, s); Hp = Hp.reshape(4, 200); ar = np.einsum("ij,ij->i", ap, pts/np.linalg.norm(pts, axis=1)[:, None]).reshape(4, 200)
        h1 = [float(at("Y", f*q["edge"])-at("W", f*q["edge"])) for f in (.2, .4, .6, .8)]; off = [(Hp[i].mean()-h1[i])/q["W"][0] for i in range(4)]
        a1 = abs(W/q["wall"]-1) <= .03 and max(abs(z) for z in off[:3]) <= .03
        # single bits: F without one less F with it
        k = np.r_[rng.choice(np.flatnonzero(r < .7*q["edge"]), 12, False), rng.choice(np.flatnonzero(r > .93*q["edge"]), 12, False)]; Hk, _ = g.slope(D, x[k], s); f0 = np.add(*g.f(D)); d = np.array([(np.add(*g.f(D-g.D(x[j], m, s)))-f0).sum()/m for j in k]); e2 = np.abs(d+Hk)/q["W"][0]; a2 = np.abs(d/-Hk-1).max() <= .01
        half = rng.permutation(len(x))[:5000]; Dh = g.D(x[half], 2*m, s); Wh = g.F(Dh)[1]; Hh = g.slope(Dh, pts, s)[0].reshape(4, 200); a3 = abs(Wh/W-1) <= .02 and max(abs(Hh[i].mean()-Hp[i].mean())/q["W"][0] for i in range(3)) <= .03
        if vote: ALL += [a1, a2, a3]
        print(f"  s {s:2d} cell {h} ({len(g.x)} cells): wall {W/q['wall']:.4f} of the integral, push {P/q['push']:.3f}; height at 0.2, 0.4, 0.6, 0.8 of the edge {Hp.mean(1).round().astype(int)} (scatter from place to place {Hp.std(1).round().astype(int)}), by integral {np.round(h1).astype(int)}, off by {np.round(off, 3)} of the depth {ok(a1) if vote else ''} KA1"
              f" | single bits, rise of F over minus the height: {(-d/Hk).min():.4f} to {(-d/Hk).max():.4f} {ok(a2) if vote else ''} KA2 | half the bits: wall {Wh/W:.4f}, height off by {[round(float((Hh[i].mean()-Hp[i].mean())/q['W'][0]), 3) for i in range(4)]} {ok(a3) if vote else ''} KA3", flush=True)
print("ALL HOLD" if all(ALL) else f"{sum(not z for z in ALL)} of {len(ALL)} FAIL")
