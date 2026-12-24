"""CIG1 blind second program: size of s and s_D from the errors alone, on the OLD masses, light = the model on the real cross shear (no tangential shear is read). python3 -W ignore -B b_forecast.py -> b_forecast.out"""
from b_run import *
T0 = time.time(); OUT = []


def P(s=""): print(s, flush=True); OUT.append(s)


SK = [Sky("kids"), Sky("new")]; g = np.random.default_rng(3); L0 = np.log10(1.1312e-10); r = {c: recipe(c) for c in COL}; X = [(s.X.copy(), s.Xr.copy()) for s in SK]
def run(la, sk=SK, flip=1.):
    o = {}
    for s, (x, xr) in zip(SK, X):
        s.S = np.zeros((s.n, NR)); s.Sr = flip * xr
        for c, q in COL.items(): i = np.flatnonzero(s.red == q); s.S[i] = s.W[i] * r[c].at(s.lm[i], la[c]) + flip * x[i]
    for c, q in COL.items(): o[c] = Fit([(s, k, s.lm[k]) for s in sk for k in [np.flatnonzero(s.red == q)]], r[c].node, r[c].LA, "standin", seed=1 + q)
    return o


P("Forecast. All lenses, old masses with gas. Each line twice: cross shear as it is and with its sign turned, so that its own chance lean shows. s holds the 0.026 dex of the calibration, s_D does not")
for lab, d in (("both a0 at the alt mark", {"blue": 0, "red": 0}), ("both at canonical", {"blue": -.082, "red": -.082}), ("blue alt, red three times as much", {"blue": 0, "red": .477}), ("both 0.3 dex below alt", {"blue": -.3, "red": -.3}), ("both 0.3 dex above alt", {"blue": .3, "red": .3})):
    for f in (1., -1.):
        o = run({c: L0 + v for c, v in d.items()}, flip=f); D = o["red"].p - o["blue"].p; P(f"{lab:36s} s blue {np.hypot(o['blue'].e, SCAL):.3f} (own {o['blue'].e:.3f}, ring errors alone {o['blue'].fisher:.3f}); s red {np.hypot(o['red'].e, SCAL):.3f} (own {o['red'].e:.3f}, ring errors alone {o['red'].fisher:.3f}); s_D {err(D):.3f}; read less planted: blue {o['blue'].val - L0 - d['blue']:+.3f}, red {o['red'].val - L0 - d['red']:+.3f}")
for lab, sk in (("KiDS alone", SK[:1]), ("DECADE alone", SK[1:])): o = run({"blue": L0, "red": L0}, sk); D = o["red"].p - o["blue"].p; P(f"{lab}, both at the alt mark: s blue {np.hypot(o['blue'].e, SCAL):.3f}, s red {np.hypot(o['red'].e, SCAL):.3f}, s_D {err(D):.3f}")
# how often each word comes, noise by ring from the cross shear, for blue: errors taken at the fitted a0
P(); P("Chance of each Q1 word for blue, 4,000 made-up skies, truth in the first column; s from the ring errors at the fitted a0, times the ratio of redraw to ring error (1 or more), with the calibration")
o = run({"blue": L0, "red": L0}); b = o["blue"]; infl = max(1., b.e / b.fisher); fine = np.arange(-12.4, -8.2, .005); T = np.exp(b.L(fine))[:, 0]; dT = T * b.L(fine, 1)[:, 0]; sf = np.hypot(infl * (dT ** 2 / b.v).sum(1) ** -.5, SCAL)
for lab, t in (("canonical", np.log10(MARKS["canonical"])), ("alt", L0), ("SPARC", np.log10(1.2e-10)), ("alt - 0.3 dex", L0 - .3), ("alt + 0.3 dex", L0 + .3)):
    Y = T[np.abs(fine - t).argmin()] + np.sqrt(b.v) * infl * g.standard_normal((4000, len(b.v))); i = (((Y[:, None] - T[None]) ** 2) / b.v).sum(2).argmin(1) if False else np.array([((y - T) ** 2 / b.v).sum(1).argmin() for y in Y]); la = fine[i] + SCAL * g.standard_normal(4000); w = [q1word(a, s) for a, s in zip(la, sf[i])]; P(f"{lab:14s} " + "; ".join(f"{m}: " + ", ".join(f"{k} {np.mean([q[m] == k for q in w]):.2f}" for k in ("AGREES", "BETWEEN", "OFF", "CANNOT TELL")) for m in MARKS) + f"; two or more marks agree {np.mean([sum(v == 'AGREES' for v in q.values()) > 1 for q in w]):.2f}")
P(f"{time.time() - T0:.0f} s"); open(os.path.join(HERE, "b_forecast.out"), "w").write("\n".join(OUT) + "\n")
