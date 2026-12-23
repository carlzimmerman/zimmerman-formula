#!/usr/bin/env python3
"""MFG2 second hand, after the blind result: the refined search graded with made-up skies (noise, squeeze and choice of galaxies of my copy of the paper's fit, no radius under 0.55 kpc).
Per true world and start rule: D in reading Bc and in reading C, both with the refined search and a break; and the main lane's test of one world alone (best value minus a smooth surface): how often is it as bad as the real one?
  python3 -B final2.py FOOT SPREAD [n]"""
from refine2 import *
foot, q = sys.argv[1], int(sys.argv[2]); n = int(sys.argv[3]) if len(sys.argv) > 3 else 60; fB, fC = C.Fit(foot, full=1, cutoff=55, quiet=q), C.Fit(foot, plain=1); ix = np.array([[g["id"] for g in fB.S].index(g["id"]) for g in M.S]); rng = np.random.default_rng(8)
def main_alone(w, y): F = M.Fit(y[ix], fC.sg[ix]); return F.best(F.terms(M.forecast(W[w], foot, "base")))[0] - F.surface()
T = lambda y: (np.array([t[0] for t in fits(fB, y, ix)]), np.array([t[0] for t in fits(fC, y, ix)])); real = T(fB.y); ra = [main_alone(w, fB.y) for w in range(4)]
print(f"== {foot}, skies' spread x {q / 100}, {n} samples a case. Real: Bc {D(real[0])} | C {D(real[1])} | main lane, one world alone " + " ".join("%s %+.1f" % (a, b) for a, b in zip(W, ra)), flush=True)
for w in range(4):
    for nm, ru in (("own best rule", fB.G[fB.like(w, fB.y).sum(1).argmin()]), ("1.6 R_e", (np.log(1.6), 0, 0, 0.3, 0))):
        Y = [fB.draw(w, ru, rng) for _ in range(n)]; X = np.array([T(y) for y in Y]); a = np.array([main_alone(w, y) for y in Y]); out = []
        for k, r in enumerate("Bc C".split()):
            E = lambda a_, b_, t: t[..., W.index(b_)] - t[..., W.index(a_)]
            out.append(r + ": " + ", ".join("%s-%s %+.1f (%.2f/%.2f; real %.2f)" % (p, s, np.median(E(p, s, X[:, k])), (E(p, s, X[:, k]) <= -6).mean(), (E(p, s, X[:, k]) >= 6).mean(), (E(p, s, X[:, k]) <= E(p, s, real[k])).mean()) for p, s in P3))
        print(f"  truth {W[w]}, {nm:13s} " + " | ".join(out) + " | alone, main lane's test: median %+.1f, as bad as real %.2f" % (np.median(a), (a >= ra[w]).mean()), flush=True)
