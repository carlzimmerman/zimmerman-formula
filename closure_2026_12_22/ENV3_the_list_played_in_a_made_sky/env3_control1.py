#!/usr/bin/env python3
"""ENV3 control 1: a lone halo put in the box returns its own analytic profile within 2 per cent, 0.05 to 2.6 Mpc. (a) on centre, against a direct integral of the sphere's mass (no table of surface densities used); (b) seen from off-centre, against a direct integral over thin rings (earlier versions failed, 2.4 to 18 per cent, because of the table itself: DEPARTURES D27 to D29); the pair sum, the box and the table of the main run are used for both.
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
def direct(p, s, dm, sm, d, rs):
    """ring-mean excess surface density round a point at distance d, by an integral over thin rings of the halo; rs: lens scale factors of the ring radii"""
    t = np.unique(np.r_[np.geomspace(1e-3, 38, 1500), d * (1 + np.r_[-np.geomspace(1e-5, .9, 200), np.geomspace(1e-5, .9, 200)])]); M2 = np.interp(np.log(t), np.log(T0), MP); dM = np.diff(np.r_[0, M2]); tm = np.r_[t[0] / 2, .5 * (t[1:] + t[:-1])]; o = []
    inside = lambda R: float(np.sum(dM * np.arccos(np.clip((tm ** 2 + d ** 2 - R ** 2) / (2 * tm * d), -1, 1)) / np.pi)); E = RC[0] * rs * RQ ** (np.arange(NR + 1) - .5)
    for i in range(NR): g = np.exp(np.linspace(np.log(E[i]), np.log(E[i + 1]), 81)); N = np.array([inside(x) for x in g]); I = np.sum(.5 * (N[1:] + N[:-1]) / np.pi * np.diff(np.log(g))); A = (g[-1] ** 2 - g[0] ** 2) / 2; o.append((I - (N[-1] - N[0]) / (2 * np.pi)) / A / 1e12)
    return np.array(o)
T0 = np.geomspace(1e-5, 39, 5000)
for lm, d0, many in ((13., .15, 0), (13., .5, 0), (14., 1.0, 0), (12., .3, 0), (13., 2.6, 0), (11., .7, 1), (11., 2.0, 1), (11.5, 3.1, 1)):
    p = halo(10 ** lm); s = np.geomspace(1e-5, 40, 20000); dm = np.diff(m3(s, p)); sm = np.sqrt(s[1:] * s[:-1]); MP = np.array([np.sum(dm * np.where(sm > R, 1 - np.sqrt(np.maximum(1 - (R / sm) ** 2, 0)), 1)) for R in T0])
    dd = d0 * np.exp(rng.uniform(-.25, .25, 40)) if many else np.array([d0]); ww = w * np.exp(rng.uniform(-.1, .1, len(dd))) if many else np.array([w]); n = len(dd); o = np.array([direct(p, s, dm, sm, a_, b_) for a_, b_ in zip(dd, ww)]).mean(0)
    y = np.mean([pairs(np.array([[10., 20., 0.]]), np.array([RC[0] * b_]), np.array([-1]), np.array([[10. + a_, 20., 0.]]), np.array([10 ** lm]), np.ones(1), T, r_)[0] for a_, b_ in zip(dd, ww)], 0)
    k = RC > .05; e_ = np.max(np.abs(y - o)[k]) / np.abs(o).max(); bad = max(bad, e_); u = 10 ** max(0, int(np.ceil(-np.log10(np.abs(o).max())))); P(f"   log mass {lm}, {d0} Mpc off{' (mean of 40 places, as small halos are only ever used in the mean)' if many else ''}: largest difference {100 * e_:.2f} per cent of the largest value; times {u}: table  " + " ".join(f"{x * u:.2f}" for x in y[k])); P(f"         direct integral " + " ".join(f"{x * u:.2f}" for x in o[k]))
P.check("control 1b", bad < .02, f"off-centre, largest difference over the largest value {100 * bad:.2f} per cent"); P.save(); sys.exit(1 if P.bad else 0)
