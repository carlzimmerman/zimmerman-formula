#!/usr/bin/env python3
"""OWH17, claims A2, A3, sabotage (iii) and F1's grid states: the action's slow equations in three dimensions, on a grid of this lane's own (not the program of GRH2, LTF1 or OWH10).
  nice -n 10 python3 -B owh17_slow.py CELLS   -> owh17_slow_CELLS.out
G = a0 = 1. Every bit is a round Gauss lump; its pull is known in closed form and summed. The potentials come from D^2 y_i = div(dw/dD_i) with finite differences of fourth order and an open-space solver; F = Int w / 4 pi is summed over the cells. So the push from the potentials and the slope of F are worked out apart.
w and its slopes are exactly nil where every pull is below its threshold; only the other cells are worked out (tested on a coarse net over the whole box). A first version worked out every cell; same numbers (DEPARTURES.md).
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled (a0 = 1: the same on both)."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import time, numpy as np, owh17_law as L; from scipy.special import erf; from scipy.fft import rfftn, irfftn
HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], []; PI = np.pi; SG, SIDE, MB, RB, MG = .35, 14., 5e-4, 5.9, .004; ab = lambda v: np.sqrt((v ** 2).sum(0)) + 1e-300
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
def lump(X, m, c): d = X - np.asarray(c)[:, None]; r = np.sqrt((d ** 2).sum(0)) + 1e-12; u = r / SG / np.sqrt(2); return -d * (m * (erf(u) - 2 * u / np.sqrt(PI) * np.exp(-u * u)) / r ** 3)
def active(D): d = [ab(q) for q in D]; return (d[0] > L.D0 - MG) | (d[1] > L.D0 / 2 - MG) | (d[2] > L.D0 / 2 - MG) | (ab(D[0] + D[1]) > L.D0 - MG) | (ab(D[0] + D[2]) > L.D0 - MG)
def diff(q, i, h): return (8 * (np.roll(q, -1, i) - np.roll(q, 1, i)) - np.roll(q, -2, i) + np.roll(q, 2, i)) / (12 * h)
class Grid:
    def __init__(g, n):
        g.n, g.h = n, SIDE / n; g.x = (np.arange(n) + .5) * g.h - SIDE / 2; r2 = g.x[:, None, None] ** 2 + g.x[None, :, None] ** 2 + g.x[None, None, :] ** 2; g.ix = np.flatnonzero(r2 < RB ** 2); g.X = g.place(g.ix); q = np.minimum(np.arange(2 * n), 2 * n - np.arange(2 * n)) * g.h
        r = np.sqrt(q[:, None, None] ** 2 + q[None, :, None] ** 2 + q[None, None, :] ** 2); r[0, 0, 0] = 1; k = -1 / (4 * PI * r); k[0, 0, 0] = -2.38 / (4 * PI * g.h); g.K = rfftn(k) * g.h ** 3
    def place(g, ix): return np.stack([g.x[i] for i in np.unravel_index(ix, (g.n,) * 3)])
    def solve(g, V, ix):
        """V: three parts on the cells ix, nil elsewhere"""
        s = np.zeros((g.n,) * 3)
        for i in range(3): q = np.zeros(g.n ** 3); q[ix] = V[i]; s += diff(q.reshape((g.n,) * 3), i, g.h)
        return irfftn(rfftn(s, (2 * g.n,) * 3) * g.K, (2 * g.n,) * 3)[:g.n, :g.n, :g.n].copy()
    def at(g, y, c):
        """mean of y over a bit at c, and the slope of that mean"""
        s = []
        for a in c: i = int((a + SIDE / 2) / g.h); w = int(6.5 * SG / g.h) + 2; s.append(slice(max(i - w, 0), min(i + w + 1, g.n)))
        d = np.stack(np.meshgrid(*[g.x[q] - a for q, a in zip(s, c)], indexing="ij")); w = np.exp(-(d ** 2).sum(0) / 2 / SG ** 2); w /= w.sum(); q = y[tuple(s)]; return (w * q).sum(), np.array([(w * d[i] / SG ** 2 * q).sum() for i in range(3)])
    def sum(g, w): return w.sum() * g.h ** 3 / (4 * PI)
    def cell(g, p): return g.x[((np.asarray(p) + SIDE / 2) / g.h).astype(int)][:, None]
def ball(r, M, c, k, R): v = r.normal(size=(k, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; return [(M / k, np.array(c) + q * R * s ** .6) for q, s in zip(v, r.random(k))]


def main(n):
    t0 = time.time(); say("OWH17, slow equations on %d cells a side. %s" % (n, L.END)); g = Grid(n); r = np.random.default_rng(17); C = {1: np.array([-1.6, 0, 0]), 2: np.array([1.5, .6, .2])}; C0 = np.array([.2, -2.1, .3]); M = {1: .5, 2: .3}; pull = lambda X, B: sum(lump(X, *b) for b in B)
    bits = {0: ball(r, .28, C0, 24, 1.1) + ball(r, .1, (0, 0, 0), 20, 4.), 1: ball(r, .5, C[1], 40, .7 * np.sqrt(.5 / L.D0)), 2: ball(r, .3, C[2], 30, .7 * np.sqrt(.3 / L.D0))}; u = lambda: (lambda q: q / np.linalg.norm(q))(r.normal(size=3))
    T = [(0, "loose, in the loose lump", C0 + .7 * u()), (0, "loose, in the loose lump", C0 + 1. * u()), (0, "loose, in halo 1", C[1] + .9 * u()), (0, "loose, in halo 2", C[2] + .8 * u())] + [(k, "halo %d, inside" % k, C[k] + f * u()) for k in (1, 2) for f in (.6, 1.1, 1.5)]
    for k in (1, 2):                                                                                                     # one bit in each halo's wall
        for _ in range(1000):
            p = C[k] + u() * np.sqrt(M[k] / L.D0) * r.uniform(1.05, 1.3); q = ab(pull(g.cell(p), bits[k]))[0] / L.D0
            if .6 < q < .9: break
        T.append((k, "halo %d, in its wall" % k, p))
    for k, _, p in T: bits[k] = bits[k] + [(MB, p)]
    c = np.stack(np.meshgrid(*[(np.arange(56) + .5) * SIDE / 56 - SIDE / 2] * 3, indexing="ij")).reshape(3, -1); far = (c ** 2).sum(0) > (RB - .1) ** 2; ok("check, no cell left out", not active(np.stack([pull(c[:, far], bits[k]) for k in (0, 1, 2)])).any(), "outside %.1f every pull is below its threshold by more than %.3f, at %d places of a coarse net" % (RB - .1, MG, far.sum()))
    D = np.stack([pull(g.X, bits[k]) for k in (0, 1, 2)]); on = active(D); ix, X, D = g.ix[on], g.X[:, on], D[:, :, on]; w, G = L.field(D); d = [ab(q) for q in D]; F = g.sum(w); y = [g.solve(q, ix) for q in G]; lp = lambda m, c: lump(X, m, c)
    say("  loose 0.38, halo 1 0.5, halo 2 0.3 (G = a0 = 1), 126 lumps; loose pull up to %.2f of the threshold; F = %.5f, of it the walls %.5f; %.0f per cent of the cells worked out" % (d[0].max() / L.D0, F, -L.BG * g.sum(L.S(d[1]) + L.S(d[2])), 100 * on.sum() / n ** 3))
    def part(k, dD):
        """the part of F that a bit of kind k changes, with dD laid on its kind's pull"""
        if k: return g.sum(L.U(ab(D[0] + D[k] + dD)) - L.BG * L.S(ab(D[k] + dD)))
        return g.sum(L.U(ab(D[0] + D[1] + dD)) + L.U(ab(D[0] + D[2] + dD)) - L.U(ab(D[0] + dD)))
    say("\nA2, push on a bit from its potential against the slope of the whole F (a0 = 1)"); W, W2, sab = [], [], []; yw = g.solve(L.field(D, law="one")[1][0], ix); e = .03
    for k, nm, p in T:
        own = lp(MB, p); f = g.at(y[k], p)[1]; s = np.array([(part(k, lp(MB, p + e * v) - own) - part(k, lp(MB, p - e * v) - own)) / (2 * e * MB) for v in np.eye(3)]); o = np.linalg.norm(f - s) / np.linalg.norm(s); W.append(o); x = ""; q = np.stack([pull(g.cell(p), bits[j]) for j in (0, 1, 2)]); W2.append(np.linalg.norm(f - s) / float(max(L.E(ab(q[0] + q[max(k, 1)])[0]), L.E0)))
        if k == 0: z = np.linalg.norm(g.at(yw, p)[1] - s) / np.linalg.norm(s); sab.append(z); x = "; pushed by halo 1 only: off by %.1f per cent" % (100 * z)
        say("  %-26s |D_0| %.3f, |D_1| %.3f, |D_2| %.3f: slope of F (%+.4f, %+.4f, %+.4f), of y_%d (%+.4f, %+.4f, %+.4f), off by %.2f per cent%s" % (nm, *[ab(v)[0] for v in q], *s, k, *f, 100 * o, x))
    ok("A2", max(W) < .02, "worst of %d bits: %.2f per cent (allowed 2); loose bits alone %.2f; no vote, the misses against the push's size a0 E(|T|) there: %s per cent" % (len(W), 100 * max(W), 100 * max(W[:4]), ", ".join("%.2f" % (100 * q) for q in W2))); ok("SABOTAGE (iii), loose bits pushed by one halo only", max(sab) > .02, "off by up to %.0f per cent" % (100 * max(sab)))
    say("\nA3, a bit changes its kind or breaks: m (y_j - y_i) at its place against the change of the whole F"); Z = []; whole = lambda Q: g.sum(L.field(Q)[0])
    for (a, c), i in (((0, 1), 0), ((0, 1), 2), ((0, 2), 3), ((0, 2), 1), ((1, 2), 4), ((1, 2), 6), ((2, 1), 7), ((1, None), 5), ((2, None), 8), ((0, None), 0), ((0, None), 2)):
        k, nm, p = T[i]; l = lp(MB, p); Q = D.copy(); Q[a] -= l; (None if c is None else Q.__setitem__(c, Q[c] + l)); dF = (whole(Q) - F) / MB; f = (g.at(y[c], p)[0] if c is not None else 0) - g.at(y[a], p)[0]; Z.append(abs(f / dF - 1)); say("  %-26s %s to %s: y_j - y_i %+.4f, change of F over m %+.4f, off by %.2f per cent" % (nm, "loose" if a == 0 else "halo %d" % a, "broken" if c is None else "halo %d" % c, f, dF, 100 * Z[-1]))
    ok("A3", max(Z) < .05, "worst of %d: %.2f per cent (allowed 5)" % (len(Z), 100 * max(Z)))
    say("\nG, action and reaction (added after the freeze): the whole push on each kind, - Sum m grad y_i over its bits"); f = np.array([-sum(m * g.at(y[k], p)[1] for m, p in bits[k]) for k in (0, 1, 2)]); say("  on loose charge (%+.5f, %+.5f, %+.5f), on halo 1 (%+.5f, %+.5f, %+.5f), on halo 2 (%+.5f, %+.5f, %+.5f)" % tuple(f.ravel())); o = np.linalg.norm(f.sum(0)) / np.linalg.norm(f, axis=1).sum(); say("  no vote: the three sum to %.2f per cent of their sizes" % (100 * o))
    say("\nF1, how low can the push's energy go? The potential of the loose charge alone, y = F's slope for a small halo of its own (wall left out), in units of (G M_0 a0)^(1/2)")
    for nm, B in (("these loose lumps", bits[0]), ("two lumps 1.0 apart", [(.19, (-.5, 0, 0)), (.19, (.5, 0, 0))]), ("two lumps 2.4 apart", [(.19, (-1.2, 0, 0)), (.19, (1.2, 0, 0))]), ("two lumps 3.6 apart", [(.19, (-1.8, 0, 0)), (.19, (1.8, 0, 0))]), ("four lumps in a square of 2.6", [(.095, (a, b, 0)) for a in (-1.3, 1.3) for b in (-1.3, 1.3)])):
        q = pull(g.X, B); m0 = sum(b[0] for b in B); a = ab(q); v = g.solve(q * (L.E(a) / a), g.ix) / np.sqrt(m0); say("  %-30s from %+.3f to %+.3f" % (nm, v.min(), v.max()))
    fl = -np.sqrt(16.4 / PI) / L.EPS * .8 * np.sqrt(.38); ok("F1, this state", F > fl - L.BG / (4 * PI) * 4 * 4 * PI / 3 * (.8 / (L.D0 / 2)) ** 1.5, "F = %.4f, the floor is %.0f and the walls' part" % (F, fl))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say(L.END); open(os.path.join(HERE, "owh17_slow_%d.out" % n), "w").write("\n".join(LG) + "\n"); print("%.0f s" % (time.time() - t0)); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main(int(sys.argv[1])))
