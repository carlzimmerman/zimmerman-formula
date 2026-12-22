"""PKW3 part 7: do stars and gas clouds spoil c? A layer rho0 sech^2(z/h). Stars: 0.10 Msun/pc^3, h 300 pc, all of 1 Msun. Clouds: 2 Msun/pc^2, h 100 pc, 1e5 or 1e6 Msun each, Gaussian bodies of 15 and 30 pc (from memory, PROVISIONAL), on a smooth star layer of 0.09.
Mean weight at the middle plane over many places against the smooth layer. SPOILED: the mean weight more than doubles or halves AND one of the two is above 0.01. python3 -B pkw3_grain.py -> pkw3_grain.out"""
from pkw3_lib import *
O = open(HERE + "/pkw3_grain.out", "w"); rng = np.random.default_rng(5)
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
Z = np.linspace(-12, 12, 4801); dZ = Z[1] - Z[0]
def smooth(rho0, h, s, z0=0.): z = Z * max(h, 1); f = rho0 / np.cosh(z / h) ** 2; k = np.exp(-(z - z0) ** 2 / 2 / s) / math.sqrt(2 * np.pi * s) * dZ * max(h, 1); return float((f * k).sum()), float((f * k * ((z - z0) ** 2 / s - 1) / s).sum())
def line(nm, R, r, q, r0, q0, n):
    c = -R * R * q / 3 / np.maximum(r, 1e-300); c0 = -R * R * q0 / 3 / r0; o = []
    for m in (3, 4):
        w, w0 = np.maximum(c, 0) ** m, max(c0, 0) ** m; W, E = w.mean(), (np.maximum(r, 0) ** 1.5 * w).mean() / r0 ** 1.5; se = w.std() / math.sqrt(len(w)); big = max(W, w0) > .01; o.append(f"m {m}: weight {w0:.1e} to {W:.1e} +- {se:.0e}, by energy {E:.1e} {'SPOILED' if big and not .5 < W/max(w0,1e-300) < 2 else 'ok'}")
    P(f"   {nm}, window {R:5.0f} pc ({n:.1e} bodies in it): c smooth {c0:+.4f}, mean {c.mean():+.4f}, scatter {c.std():.4f}; " + "; ".join(o))
P("STARS (rho0 0.10, h 300 pc)")
for R in (.3, 1., 3., 10., 24., 50., 100., 300., 1000.):
    r0, q0 = smooth(.1, 300., R * R) if R > 5 else (.1, -.1 * 2 / 300 ** 2)
    n = .1 * (2 * np.pi) ** 1.5 * R ** 3
    if R <= 3:
        r, q = [], []
        for _ in range(4000): k = rng.poisson(.1 * (12 * R) ** 3); x = rng.uniform(-6, 6, (k, 3)); d2 = (x ** 2).sum(1); g = (2 * np.pi) ** -1.5 / R ** 3 * np.exp(-d2 / 2); r.append(g.sum()); q.append((g * (d2 - 3)).sum() / R ** 2)
        r, q = np.array(r), np.array(q)
    else:
        z = Z * 300; f = .1 / np.cosh(z / 300) ** 2; x = np.linspace(0, 6, 400) * R; dx = x[1]; d2 = z[:, None] ** 2 + x ** 2; K = (2 * np.pi * R * R) ** -1.5 * np.exp(-d2 / 2 / R ** 2); Q = K * (d2 / R ** 2 - 3) / R ** 2; V = 2 * np.pi * x * dx * f[:, None] * (z[1] - z[0]); C = np.array([[(K * K * V).sum(), (K * Q * V).sum()], [(K * Q * V).sum(), (Q * Q * V).sum()]]); L_ = np.linalg.cholesky(C * [[1, R * R], [R * R, R ** 4]] + 1e-30 * np.eye(2)); g = rng.normal(size=(200000, 2)) @ L_.T; r, q = r0 + g[:, 0], q0 + g[:, 1] / R ** 2
    line("stars", R, r, q, r0, q0, n)
for M, a in ((1e5, 15.), (1e6, 30.)):
    P(f"CLOUDS of {M:.0e} Msun, size {a:.0f} pc, 2 Msun/pc^2, on 0.09 Msun/pc^3 of smooth stars")
    for R in (24., 50., 100., 200., 300., 1000.):
        s = R * R; V = s + a * a; S0 = 2.; r1, q1 = smooth(.09, 300., s); r2, q2 = smooth(S0 / 200, 100., V); r, q = [], []; box = 6 * math.sqrt(V)
        for _ in range(4000 if R < 500 else 1500): k = rng.poisson(S0 / M * 4 * box * box); x = rng.uniform(-box, box, (k, 2)); z = 100 * np.arctanh(rng.uniform(-1, 1, k)); d2 = (x ** 2).sum(1) + z * z; g = M * (2 * np.pi * V) ** -1.5 * np.exp(-d2 / 2 / V); r.append(g.sum()); q.append((g * (d2 / V - 3)).sum() / V)
        line("clouds", R, r1 + np.array(r), q1 + np.array(q), r1 + r2, q1 + q2, S0 / M * 2 * np.pi * V)
