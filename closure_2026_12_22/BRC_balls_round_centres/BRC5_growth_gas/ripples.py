#!/usr/bin/env python3
"""BRC5 section 1 by numbers: energy and pull of T1 and T2 for one random field times eps, against eps; and the slope of D near a dying peak. -> ripples.out"""
from mesh import *
O = []; P = lambda s="": (print(s, flush=True), O.append(s)); n, box = 48, 48.; M = Mesh(n, box); rng = np.random.default_rng(1); kv, Pk = plin(); w = M.fft(rng.standard_normal((n,) * 3).astype(np.float32)) * np.sqrt(np.interp(M.kk, kv, Pk) * n ** 3 / box ** 3).astype(np.float32); w[0, 0, 0] = 0; w2 = M.fft(rng.standard_normal((n,) * 3).astype(np.float32)); s = float(M.ifft(w).std()); w = w / s
P(f"BRC5 ripples: one random field (standard spectrum, {box:g} Mpc, cell 1 Mpc), rms contrast eps in both fluids, a = 1, balls from 2 Mpc. Extra energy of each term; its power in eps between neighbours; rms extra pull over rms ordinary pull, and its power")
for f, a0 in FOOT.items():
    for lw in ("T2", "T1"):
        U, R = [], []; EP = (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, .1, .3, 1.)
        for e in EP: k = (w * e).astype(np.complex64); U.append(M.extra(k, k * (.5 if lw == "T1" else 1), 1., a0, lw, energy=True)); ob, _ = M.extra(k, k * (.5 if lw == "T1" else 1), 1., a0, lw); g = lambda p: math.sqrt(sum(float((M.grad(p, d).astype(float) ** 2).mean()) for d in range(3))); R.append(g(ob) / g(M.newton(k, 1.)))
        pw = lambda q: ", ".join(f"{math.log(q[i+1]/q[i])/math.log(EP[i+1]/EP[i]):.2f}" for i in range(len(q) - 1)); P(f"[{f:9s}] {lw}: eps " + ", ".join(f"{e:g}" for e in EP) + f"; energy's power {pw(U)}; extra over ordinary pull " + ", ".join(f"{x:.1e}" for x in R) + f"; power {pw(R)}")
# a dying peak: two lumps on a line, the lighter one's peak vanishes at one blur radius R. Slope of ln D in the mass put at one place, exact along the line (symbols: f = density, x = place on the line)
from scipy.optimize import brentq
def f(x, s, d):
    """d-th slope of the blurred two lumps, plus the transverse one"""
    o = 0
    for m, c in ((1., 0.), (.4, 3.)): g = m * math.exp(-(x - c) ** 2 / (2 * s)) * (2 * math.pi * s) ** -1.5; y = x - c; o += g * (1 if d == 0 else -y / s if d == 1 else (y * y / s - 1) / s if d == 2 else (3 * y / s ** 2 - y ** 3 / s ** 3) if d == 3 else -1 / s if d == "t" else y / s ** 2)
    return o
def top(s):
    x = np.linspace(1.2, 3.3, 4001); v = np.array([f(q, s, 1) for q in x]); i = np.nonzero((v[:-1] > 0) & (v[1:] <= 0))[0]; return brentq(lambda q: f(q, s, 1), x[i[-1]], x[i[-1] + 1], xtol=1e-14) if len(i) else None
lo, hi = .3, 3.
for _ in range(60): c = .5 * (lo + hi); lo, hi = (c, hi) if top(c * c / 3) is not None else (lo, c)
R = lo; X0 = 2.; o = []; sl = []; DR = (.3, .1, .03, .01, .003, .001)
for d in DR:
    r = R * (1 - d); s_ = r * r / 3; x = top(s_); l1, lt = -f(x, s_, 2), -f(x, s_, "t"); g = lambda k: (lambda y, G_: G_ * (1 if k == 0 else -y / s_ if k == 1 else (y * y / s_ - 1) / s_ if k == 2 else -1 / s_))(x - X0, math.exp(-(x - X0) ** 2 / (2 * s_)) * (2 * math.pi * s_) ** -1.5); dx = g(1) / l1; dl1 = -g(2) - f(x, s_, 3) * dx; dlt = -g("t") - f(x, s_, "tx") * dx; D = math.sqrt(l1 * lt * lt) / f(x, s_, 0) ** 1.5; sl.append(abs(D * (.5 * dl1 / l1 + dlt / lt - 1.5 * g(0) / f(x, s_, 0)))); o.append(f"{d:g}: D {D * s_ ** 1.5:.3f}, slope {sl[-1]:.3g}")
P(f"A dying peak (lumps 1 and 0.4, 3 apart; the lighter one's peak ends at r = {R:.4f}): distance to the end over r: D, slope of D in a mass put between them: " + "; ".join(o)); P("  power of the slope in the distance, between neighbours: " + ", ".join(f"{math.log(sl[i+1]/sl[i])/math.log(DR[i+1]/DR[i]):.2f}" for i in range(len(DR) - 1)) + " (claimed -3/4 near the end: can be integrated)")
open(os.path.join(HERE, "ripples.out"), "w").write("\n".join(O) + "\n")
