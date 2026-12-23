#!/usr/bin/env python3
"""ENV3 control 1: a lone halo put in the box returns its own analytic profile within 2 per cent, 0.05 to 2.6 Mpc. (a) on centre, against a direct integral of the sphere's mass (no table of surface densities used); (b) seen from off-centre, against 4 million points drawn from the halo; the pair sum, the box and the table of the main run are used for both.
nice -n 10 python3 -B env3_control1.py -> env3_control1.out. Information only; adopts nothing."""
from env3_lib import *
P = Out("env3_control1"); P(__doc__.split("\n")[0]); T, r_ = table(1.); RQ = EDGE[1] / EDGE[0]; w = 1.19; rng = np.random.default_rng(1); worst = 0
for lm in (11.02, 12., 13.03, 14.4):
    mt = MG[int(round((lm - MG[0]) / .05))]; p = halo(10 ** mt); f = 10 ** (lm - mt); q = np.exp(np.linspace(np.log(.02), np.log(6), 4000)); s = np.geomspace(1e-5, 40, 40000); dm = np.diff(m3(s, p)); sm = np.sqrt(s[1:] * s[:-1])                       # shells of the sphere
    M2 = np.array([np.sum(dm * np.where(sm > R, 1 - np.sqrt(np.maximum(1 - (R / sm) ** 2, 0)), 1)) for R in q]) + m3(s[:1], p)[0]; X = np.array([[100., 200., 5.]]); r1 = np.array([RC[0] * w]); y = pairs(X, r1, np.array([-1]), np.array([[100.0001, 200., 9.]]), np.array([10 ** lm]), np.ones(1), T, r_)[0]
    c = r1[0] * RQ ** np.arange(NR); ex = []
    for R in c: g = np.exp(np.linspace(np.log(R) - np.log(RQ) / 2, np.log(R) + np.log(RQ) / 2, 60)); m = np.interp(g, q, M2); I = lambda y_: np.sum(.5 * (y_[1:] + y_[:-1]) * np.diff(np.log(g))); A = (g[-1] ** 2 - g[0] ** 2) / 2; ex.append((I(m / np.pi) - (m[-1] - m[0]) / (2 * np.pi)) / A / 1e12)
    k = RC > .05; e = np.abs(y / (np.array(ex) * f) - 1)[k]; worst = max(worst, e.max()); P(f"   log mass {lm}: M200c {np.log10(p[3]):.2f}, scale radius {p[0]:.3f}, edge {p[2]:.2f} comoving Mpc; largest difference {100 * e.max():.2f} per cent")
P.check("control 1a", worst < .02, f"largest difference {100 * worst:.2f} per cent")
bad = 0
for lm, d in ((13., .15), (13., .5), (14., 1.0), (12., .3)):
    p = halo(10 ** lm); n = 4000000; g = np.geomspace(1e-5, 40, 20000); m = m3(g, p); r = np.interp(rng.random(n) * m[-1], m, g); v = rng.normal(size=(n, 3)); v *= (r / np.sqrt((v ** 2).sum(1)))[:, None]; R = np.sort(np.hypot(v[:, 0] - d, v[:, 1])); c = RC[0] * w * RQ ** np.arange(NR); E = RC[0] * w * RQ ** (np.arange(NR + 1) - .5); W_ = m[-1] / n
    o = [];
    for i in range(NR):
        g = np.exp(np.linspace(np.log(E[i]), np.log(E[i + 1]), 61)); N = np.array([np.searchsorted(R, x) for x in g]) * W_; I = np.sum(.5 * (N[1:] + N[:-1]) / np.pi * np.diff(np.log(g))); A = (g[-1] ** 2 - g[0] ** 2) / 2; o.append((I - (N[-1] - N[0]) / (2 * np.pi)) / A / 1e12)
    y = pairs(np.array([[10., 20., 0.]]), np.array([RC[0] * w]), np.array([-1]), np.array([[10. + d, 20., 0.]]), np.array([10 ** lm]), np.ones(1), T, r_)[0]; o = np.array(o); mean = m[-1] / (np.pi * c ** 2) / 1e12; k = RC > .05; e = np.abs(y - o)[k] / np.maximum(np.abs(o), .02 * np.abs(o).max())[k]; bad = max(bad, np.max(np.abs(y - o)[k]) / np.abs(o).max()); P(f"   log mass {lm}, {d} Mpc off: table  " + " ".join(f"{x:.2f}" for x in y[k])); P(f"                              points " + " ".join(f"{x:.2f}" for x in o[k]))
P.check("control 1b", bad < .02, f"off-centre, largest difference over the largest value {100 * bad:.2f} per cent (points have noise of their own)"); P.save(); sys.exit(1 if P.bad else 0)
