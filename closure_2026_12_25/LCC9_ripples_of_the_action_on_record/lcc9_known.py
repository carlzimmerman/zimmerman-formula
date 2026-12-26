"""LCC9: known answers for the definitions in LCC9_Statement.lean, copied here line by line (told, size, theta, cost, act, carry, door, hold, stiff, om2, store, Obeys, Old).
(a) flat space-time told by a bent clock: no curvature; theta, volume and the push's two terms from the metric itself. (b) the energy above rest is never below hold/2 |P - P0|^2. (c) stiff against small steps of the push's rule.
(d) act for a small ripple against its square part, from which Obeys and store are read off. (e) waves of any direction obey, and their energy, summed over a box, is kept. (f) om2 against STA1's and STA1B's patches. (g) RFM3's waves grow as in EWG1.
python3 -B lcc9_known.py -> lcc9_known.out | MUTATE -> lcc9_known_MUTATE.out, exit 1: stiff twice too large and the tilt left out. Information only; adopts nothing; footings never pooled."""
import os, sys, sympy as sp, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; LG = []; bad = 0; pi = np.pi; rs = np.random.default_rng(9)
def ok(c, s):
    global bad; bad += not c; LG.append(("PASS " if c else "FAIL ") + s); print(LG[-1], flush=True)
# (a) sympy takes the slopes, numbers with 40 digits go in
x = sp.symbols("x0:4", real=True); N4 = range(4); r = lambda: sp.Rational(int(rs.integers(-9, 10)), 60)
T = x[0] + sum(r() * v for v in x) / 2 + sum(r() * x[a] * x[b] for a in N4 for b in range(a, 4)) + sum(r() * x[a] * x[b] * x[c] for a in N4 for b in range(a, 4) for c in range(b, 4)); Y = sum(r() * v for v in x) + sp.sin(x[0] + x[1] - 2 * x[2]) + x[3] ** 2
J = sp.Matrix(4, 4, lambda a, c: sp.diff(T if a == 0 else x[a], x[c])); g = J.T * sp.diag(-1, 1, 1, 1) * J; at = dict(zip(x, [sp.Rational(k, 10) for k in (2, 3, 1, -2)])); sub = lambda e: sp.N(sp.sympify(e).subs(at), 40)
g0 = g.applyfunc(sub); I = g0.inv(); k1 = [g.diff(v).applyfunc(sub) for v in x]; k2 = [[g.diff(v).diff(w).applyfunc(sub) for w in x] for v in x]; dI = [-I * m * I for m in k1]; half = sp.Rational(1, 2)
low = lambda k, d, a, b: (k[a][d, b] + k[b][d, a] - k[d][a, b]) * half
G = [[[sum(I[c, d] * low(k1, d, a, b) for d in N4) for b in N4] for a in N4] for c in N4]
dG = [[[[sum(dI[e][c, d] * low(k1, d, a, b) + I[c, d] * low([k2[e][j] for j in N4], d, a, b) for d in N4) for b in N4] for a in N4] for c in N4] for e in N4]
Ric = lambda a, b: sum(dG[c][c][a][b] - dG[b][c][a][c] for c in N4) + sum(G[c][c][d] * G[d][a][b] - G[c][b][d] * G[d][a][c] for c in N4 for d in N4)
ricci = max(abs(Ric(a, b)) for a in N4 for b in N4); lapse = 1 / sp.sqrt(-I[0, 0]); dl = [lapse ** 3 / 2 * m[0, 0] for m in dI]; vol = sp.sqrt(-g0.det()); T0 = sub(sp.diff(T, x[0])); gr = [sub(sp.diff(T, v)) for v in x[1:]]; R = sp.sqrt(1 - sum(v * v for v in gr))
Th = sum(-dl[a] * I[a, 0] - lapse * dI[a][a, 0] for a in N4) + sum(G[a][a][b] * -lapse * I[b, 0] for a in N4 for b in N4)
Rs = sp.sqrt(1 - sum(sp.diff(T, v) ** 2 for v in x[1:])); th = sub(sum(sp.diff(sp.diff(T, v) / Rs, v) for v in x[1:])); P = [sp.Rational(3, 7), -sp.Rational(2, 5), sp.Rational(5, 11)]; Pw = [p / R for p in P]; Y0 = sub(Y); dY = [sub(sp.diff(Y, v)) for v in x[1:]]
y, dy = Y0 / lapse, [dY[i] / lapse - Y0 * dl[i + 1] / lapse ** 2 for i in range(3)]; new = vol * sum(Pw[i] * (dy[i] + y * dl[i + 1] / lapse) for i in range(3)); ln = sp.sqrt(sum(g0[i + 1, j + 1] * Pw[i] * Pw[j] for i in range(3) for j in range(3)))
size = sp.sqrt(sum(p * p for p in P) - sum(p * q for p, q in zip(P, gr)) ** 2) / R; e = [ricci, abs(Th - th), abs(vol - T0), abs(new - sum(p * q for p, q in zip(P, dY))), abs(ln - size), abs(lapse - T0 / R)]
ok(max(e) < 1e-28 and abs(th) > .01 and sum(v * v for v in gr) > .001, "flat space-time, a clock bent every way (tilt %.3f, theta %.3f): Ricci %.0e; theta, sqrt(-g) = D0 T, the push's two terms = <P, grad Y>, the size of the flux, all to %.0e" % (sp.sqrt(sum(v * v for v in gr)), th, ricci, max(e[1:])))
# numbers from here on
class Par:
    def __init__(s, G, a0, D0, eps): s.G, s.a0, s.D0, s.eps = G, a0, D0, eps; s.edge = a0 * D0 / (1 - D0); s.door = a0 * D0 / (4 * pi * G)
    def flux(s, E): return max(s.D0, E / (1 + E)) + s.eps * E
    def push(s, D):
        if D <= s.D0: return 0.
        b = 1 + s.eps - D; e = (-b + np.sqrt(b * b + 4 * s.eps * D)) / (2 * s.eps); return e if e / (1 + e) > s.D0 else (D - s.D0) / s.eps
    def slope(s, p): return s.a0 * s.push(4 * pi * s.G * p / s.a0)
    def W(s, p):
        c = [0.] + [v for v in (s.door, s.carry(s.edge)) if v < p] + [p]; return sum((v - u) / 2 * sum(w * s.slope((u + v) / 2 + (v - u) / 2 * t) for t, w in zip(*GL)) for u, v in zip(c[:-1], c[1:]))
    def carry(s, x): return s.a0 / (4 * pi * s.G) * s.flux(x / s.a0)
    def hold(s, p): return 4 * pi * s.G / (1 + s.eps) * (1 - s.door / p)
    def stiff(s, x): return (2 if MUT else 1) * 4 * pi * s.G / (((s.a0 / (s.a0 + x)) ** 2 if s.edge < x else 0) + s.eps)
GL = np.polynomial.legendre.leggauss(60); C = Par(1.3, .7, .2, .05); unit = lambda v: v / np.linalg.norm(v); ball = lambda: unit(rs.normal(size=3))
w = np.inf; worst = np.inf
for i in range(4000):
    s = C.a0 * 10 ** rs.uniform(-2, 1.5); b = s * ball(); p0 = C.carry(s); P0 = p0 * b / s; P = P0 + ball() * p0 * 10 ** rs.uniform(-2, 1); B = C.W(np.linalg.norm(P)) - C.W(p0) - b @ (P - P0); q = B / (C.hold(p0) / 2 * (P - P0) @ (P - P0)); w = min(w, q); worst = min(worst, B / (4 * pi * C.G / (1 + C.eps) / 2 * (P - P0) @ (P - P0)))
ok(1 <= w < 3 and worst < .5, "4000 fluxes: energy above rest over hold/2 |P - P0|^2 is at least %.3f; without the door's factor %.3f (F1)" % (w, worst))
e = []
for s in (.02, .1, .17, .18, .3, 1., 8.):
    p, d = C.carry(s), 1e-5; e += [abs((C.slope(p + d) - C.slope(p - d)) / (2 * d) / C.stiff(s) - 1), abs(C.slope(p) / s - 1)]
ok(max(e) < 1e-4, "seven pulls about the edge %.3f: the rule gives back the pull, and its slope is stiff, to %.0e" % (C.edge, max(e)))
# (d) one place: random slopes of a small ripple; L(r) = act without what is linear in r, over r^2
lam = .4; K8 = lam / (8 * pi * C.G); tilt = 0. if MUT else 1.
def act(T0, g, Hs, dY, P): R2 = 1 - g @ g; return P @ dY - T0 * (C.W(np.sqrt(P @ P - (P @ g) ** 2) / np.sqrt(R2)) + K8 / 2 * (np.trace(Hs) / np.sqrt(R2) + g @ Hs @ g / R2 ** 1.5) ** 2)
def small(b, u, g, Hs, dY, P): s = np.linalg.norm(b); n = b / s; p = C.carry(s); return P @ dY - u * (b @ P) - (C.stiff(s) * (P @ n) ** 2 + s / p * (P @ P - (P @ n) ** 2)) / 2 - tilt * p * s / 2 * (g @ g - (g @ n) ** 2) - K8 / 2 * np.trace(Hs) ** 2
e = []
for _ in range(60):
    s = C.a0 * 10 ** rs.uniform(-1, 1); b = s * ball(); P0 = C.carry(s) * b / s; u, g, Hs, dY, P = rs.normal(), rs.normal(size=3), rs.normal(size=(3, 3)), rs.normal(size=3), .1 * rs.normal(size=3); Hs = Hs + Hs.T; f = lambda r: act(1 + r * u, r * g, r * Hs, b + r * dY, P0 + r * P)
    if abs(s / C.edge - 1) < .05: continue
    q = 1e-4; e.append(abs((f(q) + f(-q) - 2 * f(0)) / (2 * q * q) - small(b, u, g, Hs, dY, P)) / (1 + abs(small(b, u, g, Hs, dY, P))))
ok(max(e) < 1e-3, "the square part of act for %d random ripples at a place: off by %.0e" % (len(e), max(e)))
# (e) waves: heights by hand, then Obeys and store with slopes in Fourier's way on a box of 16^3 places
L = 2 * pi; n1 = 16; ax = np.arange(n1) * L / n1; X = np.stack(np.meshgrid(ax, ax, ax, indexing="ij")); fr = np.fft.fftfreq(n1, 1 / n1); kk = np.stack(np.meshgrid(fr, fr, fr, indexing="ij"))
F = np.fft.fftn; D = lambda f, i: np.fft.ifftn(1j * kk[i] * F(f)).real; lap = lambda f: np.fft.ifftn(-(kk ** 2).sum(0) * F(f)).real
def om2(b, q): s = np.linalg.norm(b); p = C.carry(s); qe2 = (q @ b / s) ** 2; qa2 = q @ q - qe2; return (qe2 + p * C.stiff(s) / s * qa2) * (tilt + lam * (q @ q) ** 2 / (8 * pi * C.G * p * s * qa2))
def world(b, W, t):
    """clock, its rate, potential, flux and the flux's rate of a sum of waves"""
    s = np.linalg.norm(b); n = b / s; p = C.carry(s); st = C.stiff(s); o = [np.zeros((n1,) * 3) for _ in range(3)] + [np.zeros((3,) + (n1,) * 3) for _ in range(2)]
    for q, d, A, B in W:
        qe = q @ n; qa = q - qe * n; qa2 = qa @ qa; w2 = om2(b, q); w = np.sqrt(w2); u, u1 = A * np.cos(w * t) + B / w * np.sin(w * t), -A * w * np.sin(w * t) + B * np.cos(w * t); u2 = -w2 * u; m = qe ** 2 + p * st / s * qa2; ph = np.tensordot(q, X, 1) + d
        v = lambda a: qe * s * a / m; h = lambda a: p / s * v(a) * qa - p * qa2 / m * a * n; o[0] += u * np.cos(ph); o[1] += u1 * np.cos(ph); o[2] += v(u1) * np.sin(ph); o[3] += h(u1)[:, None, None, None] * np.cos(ph); o[4] += h(u2)[:, None, None, None] * np.cos(ph)
    return o
W = [(np.array(q, float), rs.uniform(0, 6), rs.normal(), rs.normal()) for q in ((1, 0, 0), (2, -1, 1), (0, 3, 1), (1, 2, -2), (-3, 1, 2))]; b = np.array([.5, -.3, 1.1]); s = np.linalg.norm(b); n = b / s; p = C.carry(s); st = C.stiff(s); dn = lambda f: sum(n[i] * D(f, i) for i in range(3)); res, sto = [], []
for t in (0, .37, 1.9, 40.):
    u, u1, Yw, Pw, Pt = world(b, W, t); Pn = np.tensordot(n, Pw, 1); gY = np.stack([D(Yw, i) for i in range(3)]); gT = np.stack([D(u, i) for i in range(3)]); one = n[:, None, None, None]
    res += [abs(sum(D(Pw[i], i) for i in range(3))).max(), abs(gY - (s * u1 + st * Pn) * one - s / p * (Pw - Pn * one)).max(), abs(s * np.tensordot(n, Pt, 1) + p * s * (lap(u) - dn(dn(u))) - K8 * lap(lap(u))).max()]
    sto.append((st / 2 * Pn ** 2 + s / p / 2 * ((Pw ** 2).sum(0) - Pn ** 2) + p * s / 2 * ((gT ** 2).sum(0) - np.tensordot(n, gT, 1) ** 2) + K8 / 2 * lap(u) ** 2).mean())
ok(max(res[0::3] + res[1::3]) < 1e-11 and max(res[2::3]) < 1e-9 and np.ptp(sto) / sto[0] < 1e-12, "five waves at once obey the equations to %.0e; their energy %.6f is the same at four times to %.0e" % (max(res), sto[0], np.ptp(sto) / sto[0]))
# (f), (g) canonical a0, lengths in m, c = 1; G drops out
c0, kpc = 2.99792458e8, 3.0856775814913673e19; Q = lambda D0=.08 / 1.08, eps=.003: Par(1., 9.3603e-11 / c0 ** 2, D0, eps); C = Q(); known = {(.3, 10, 45): (6.31151e12, 1.14924), (.3, 10, 80): (3.65094e12, 1.28949), (10., 1, 45): (1.89745e13, 4.66838)}; e, g3 = [], []
for (E, wl, an), (k3, k0) in known.items():
    b = np.array([0, 0, E * C.a0]); q = 2 * pi / (wl * kpc) * np.array([np.sin(np.radians(an)), 0, np.cos(np.radians(an))])
    for full, k in ((1e-3, k3), (0., k0)): lam = full / (1 + 1.5 * full); e.append(abs(om2(b, q) / (q @ q) / k - 1)); lam = full; g3.append(om2(b, q) / (q @ q) / k - 1)
ok(max(e) < 1e-5 and max(abs(v - 1.5e-3) for v in g3[::2]) < 1e-5, "om2/k^2 at STA1B's three patches, where gravity answers the ripple: lam = 0 to %.0e; lam = 0.001 off by %.5f at each, that is 3 lam/2: with lam/(1 + 3 lam/2) for lam all six agree to %.0e" % (max(abs(v) for v in g3[1::2]), g3[0], max(e)))
lam, E = 1e-3 / 1.0015, .3; s, p = E * C.a0, C.carry(E * C.a0); q = 2 * pi / (10 * kpc); ke2 = ka2 = q * q / 2; grow = (ke2 / C.stiff(s) + p / s * ka2) * (s * p * ke2 - lam / (8 * pi) * q ** 4) / (p * p * ke2) * c0 ** 2
ok(abs(grow / -1.8113e-10 - 1) < 1e-3, "RFM3's equations (Old), the same factor put in, at 0.3 a0, 10 kpc, 45 degrees: omega^2 = %.5g per s^2, EWG1 found -1.8113e-10" % grow)
LG.append("\n%d of %d pass\nTermination line: LCC9; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled." % (len(LG) - bad, len(LG))); print(LG[-1])
open(os.path.join(H, "lcc9_known%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(bool(bad))
