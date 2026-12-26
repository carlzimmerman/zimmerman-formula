#!/usr/bin/env python3
"""OWH12, claims A5 and A6 (FROZEN_CRITERIA.md 651ca0416e): the action's slow equations on a grid of its own, not OWH10's program.
  python3 -B owh12_slow.py [CELLS]  -> owh12_slow_CELLS.out
Units G = a0 = 1. A bit is a round Gauss lump. Its pull is summed directly; the push's potential y comes from D^2 y = div(W_B' P/|P|) with finite differences and an open-space solver; the energy Int W_B is summed over the grid.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; B by hand; footings never pooled (a0 = 1: the numbers are the same on both)."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "2")
import numpy as np
from scipy.special import erf
from scipy.fft import rfftn, irfftn
HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], []; BG, D0, EPS, PI = .0752216184, .08 / 1.08, .003, np.pi; SG = .3; L = 15.
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
def inv(D): b = 1 + EPS - D; return (-b + np.sqrt(b * b + 4 * EPS * D)) / (2 * EPS)
XG, WG = np.polynomial.legendre.leggauss(12); XG, WG = (XG + 1) / 2, WG / 2
TD = D0 * np.exp(np.linspace(0, np.log(400), 4001)); TW = np.concatenate([[0], np.cumsum(np.diff(TD) * (inv(TD[:-1, None] + np.diff(TD)[:, None] * XG) * WG).sum(1))])
def slope(D): t = 2 * D / D0 - 1; return np.where(D > D0, inv(D), np.where(t > 0, -BG * 12 * t * (1 - t) / D0, 0))
def energy(D): t = np.clip(2 * D / D0 - 1, 0, 1); return np.where(D > D0, np.interp(D, TD, TW), 0) - BG * t * t * (3 - 2 * t)
class Grid:
    def __init__(g, n):
        g.n, g.h = n, L / n; g.x = (np.arange(n) + .5) * g.h - L / 2; g.X = np.stack(np.meshgrid(g.x, g.x, g.x, indexing="ij")).astype(np.float64)
        q = np.minimum(np.arange(2 * n), 2 * n - np.arange(2 * n)) * g.h; r = np.sqrt(q[:, None, None] ** 2 + q[None, :, None] ** 2 + q[None, None, :] ** 2); r[0, 0, 0] = 1; k = -1 / (4 * PI * r); k[0, 0, 0] = -2.38 / (4 * PI * g.h); g.K = rfftn(k, workers=2) * g.h ** 3
    def lump(g, m, c):
        """pull of one bit, inward"""
        d = g.X - np.asarray(c)[:, None, None, None]; r = np.sqrt((d ** 2).sum(0)) + 1e-12; u = r / SG / np.sqrt(2); return -d * (m * (erf(u) - 2 * u / np.sqrt(PI) * np.exp(-u * u)) / r ** 3)
    def pull(g, m, c): return sum(g.lump(a, b) for a, b in zip(m, c))
    def total(g, d): return energy(np.sqrt((d ** 2).sum(0))).sum() * g.h ** 3 / (4 * PI)
    def push(g, d):
        """y from D^2 y = div V, V = W_B' along the pull (a bit's energy is m y)"""
        D = np.sqrt((d ** 2).sum(0)) + 1e-300; V = d * (slope(D) / D); s = np.zeros_like(D)
        for i in range(3): s += np.gradient(V[i], g.h, axis=i)
        n = g.n; return irfftn(rfftn(s, (2 * n,) * 3, workers=2) * g.K, (2 * n,) * 3, workers=2)[:n, :n, :n]
    def at(g, y, c):
        """y and its slope felt by a bit: the mean over its Gauss lump"""
        d = g.X - np.asarray(c)[:, None, None, None]; w = np.exp(-(d ** 2).sum(0) / 2 / SG ** 2); w /= w.sum(); return (w * y).sum(), np.array([(w * d[i] / SG ** 2 * y).sum() for i in range(3)])
def main(n):
    say("OWH12, slow equations on a grid of %d cells a side. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; B and the number of kinds by hand; footings never pooled (a0 = 1)" % n)
    g = Grid(n); R = 1 / np.sqrt(D0); rng = np.random.default_rng(5); q = rng.normal(size=(60, 3)); q /= np.linalg.norm(q, axis=1)[:, None]; c = q * (R * .75 * rng.random(60) ** .8)[:, None]; m = np.full(60, 1 / 60.); d = g.pull(m, c); y = g.push(d)
    say("  halo of 60 lumps, mass 1, its edge at %.2f, the wall out to %.2f; energy %.5f; a round halo's wall alone gives y in the middle -3" % (R, R * np.sqrt(2), g.total(d)))
    rw = [R * v for v in (1.05, 1.1, 1.15, 1.2, 1.25, 1.3)]; u = rng.normal(size=(6, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; T = [("inside", 1 / 60., c[i]) for i in range(0, 60, 10)] + [("in the wall", 1e-3, u[i] * rw[i]) for i in range(6)]; W = []
    say("\nA5, a bit's push from y against the slope of the whole energy (a0 = 1)")
    for w, mb, p in T:
        base = d if w == "inside" else d + g.lump(mb, p); yy = y if w == "inside" else g.push(base); F = g.at(yy, p)[1] ; e = .02; S = []
        for i in range(3):
            dp = np.zeros(3); dp[i] = e; b0 = base - g.lump(mb, p); S.append((g.total(b0 + g.lump(mb, p + dp)) - g.total(b0 + g.lump(mb, p - dp))) / (2 * e) / mb)
        S = np.array(S); W.append(np.linalg.norm(F - S) / np.linalg.norm(S)); say("  %-11s at %.2f: slope of the energy (%+.4f, %+.4f, %+.4f), slope of y (%+.4f, %+.4f, %+.4f), off by %.2f per cent" % (w, np.linalg.norm(p), *S, *F, 100 * W[-1]))
    ok("A5", max(W) < .02, "worst of 12: %.2f per cent (allowed 2)" % (100 * max(W)))
    say("\nA6, a small bit changes its kind: m (y_2 - y_1) at its place against the change of the whole energy")
    def ball(N, c0, k, sd): r_ = np.random.default_rng(sd); v = r_.normal(size=(k, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; return np.full(k, N / k), np.array(c0) + v * (np.sqrt(N / D0) * .75 * r_.random(k) ** .8)[:, None]
    m1, c1 = ball(.35, (-1.2, 0, 0), 40, 1); m2, c2 = ball(.7, (.9, .3, 0), 40, 2); d1, d2 = g.pull(m1, c1), g.pull(m2, c2); mb = 2e-4; Z = []; r2 = np.random.default_rng(9)
    for i in range(8):
        p = c1[i * 5] + r2.normal(size=3) * .1; l = g.lump(mb, p); y1 = g.at(g.push(d1 + l), p)[0]; y2 = g.at(g.push(d2), p)[0]; dE = (g.total(d1) + g.total(d2 + l) - g.total(d1 + l) - g.total(d2)) / mb; Z.append(abs((y2 - y1) / dE - 1)); say("  at (%+.2f, %+.2f, %+.2f): y_1 %+.4f, y_2 %+.4f, y_2 - y_1 %+.4f, whole energy over m %+.4f, off by %.2f per cent%s" % (*p, y1, y2, y2 - y1, dE, 100 * Z[-1], "; it goes over by itself" if dE < 0 else ""))
    ok("A6", max(Z) < .05, "worst of 8: %.2f per cent (allowed 5)" % (100 * max(Z)))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: OWH12; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "owh12_slow_%d.out" % n), "w").write("\n".join(LG) + "\n"); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main(int(sys.argv[1]) if len(sys.argv) > 1 else 96))
