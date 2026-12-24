"""LCC2: known answers for the definitions in LCC2_Statement.lean, copied here line by line (Gam, vol, Lag, Scal, flow, Theta, clock, lapse, len, rel, slow, run).
(a) curvature: de Sitter R = 12 H^2, Schwarzschild R = 0, a round 3-sphere at rest R = 6/a^2. (b) vol R = Lag + sum of slopes of flow, and vol Theta = sum of slopes of vol n^a, for metrics with all ten parts free.
(c) in numbers, all ten parts free: rel of the fields at c = 1/root(s), less its constants, over s^2 -> slow. (d) the same for a moving bit.
python3 -B lcc2_known.py -> lcc2_known.out | MUTATE -> lcc2_known_MUTATE.out, exit 1: Lag with its sign turned. Information only; adopts nothing; footings never pooled."""
import os, sys, sympy as sp, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; LG = []; bad = 0; N4 = range(4)
def ok(c, s):
    global bad; bad += not c; LG.append(("PASS " if c else "FAIL ") + s); print(LG[-1], flush=True)
x = sp.symbols("x0:4", real=True); half = sp.Rational(1, 2)
def gam(I, k, h=half): return [[[h * sum(I[c, d] * (k[a][d][b] + k[b][d][a] - k[d][a][b]) for d in N4) for b in N4] for a in N4] for c in N4]
def lag(I, G, v): return (-1 if MUT else 1) * v * sum(I[a, b] * (G[c][a][d] * G[d][b][c] - G[c][a][b] * G[d][c][d]) for a in N4 for b in N4 for c in N4 for d in N4)
def geo(g, at):
    I = g.inv(); v = sp.sqrt(-g.det()); k = [[[sp.diff(g[a, b], x[c]) for b in N4] for a in N4] for c in N4]; G = gam(I, k); sub = lambda e: sp.N(e.subs(at), 30)
    ric = lambda a, b: sum(sp.diff(G[c][a][b], x[c]) - sp.diff(G[c][a][c], x[b]) for c in N4) + sum(G[c][c][d] * G[d][a][b] - G[c][b][d] * G[d][a][c] for c in N4 for d in N4)
    R = sub(sum(I[a, b] * ric(a, b) for a in N4 for b in N4)); fl = [v * sum(I[a, b] * G[c][a][b] - I[c, b] * G[a][a][b] for a in N4 for b in N4) for c in N4]
    lap = 1 / sp.sqrt(-I[0, 0]); n = [-lap * I[a, 0] for a in N4]; dinv = lambda c, a, b: -sum(I[a, d] * k[c][d][e] * I[e, b] for d in N4 for e in N4)
    th = sum(-(lap ** 3 / 2 * dinv(a, 0, 0)) * I[a, 0] - lap * dinv(a, a, 0) for a in N4) + sum(G[a][a][b] * n[b] for a in N4 for b in N4)
    return R, sub(v * 1) * R - sub(lag(I, G, v)) - sub(sum(sp.diff(fl[c], x[c]) for c in N4)), sub(v * th) - sub(sum(sp.diff(v * n[a], x[a]) for a in N4))
Hh, m = sp.Rational(3, 10), sp.Rational(1, 5); at = dict(zip(x, [sp.Rational(k, 10) for k in (3, 14, 11, 7)])); a2 = sp.exp(2 * Hh * x[0]); f = 1 - 2 * m / x[1]
R, z, t = geo(sp.diag(-1, a2, a2, a2), at); ok(abs(R - 12 * Hh ** 2) < 1e-20 and abs(z) < 1e-20, "de Sitter: R = %.6f, known 12 H^2 = %.6f; identity off by %.0e" % (R, 12 * Hh ** 2, abs(z)))
R, z, t = geo(sp.diag(-f, 1 / f, x[1] ** 2, x[1] ** 2 * sp.sin(x[2]) ** 2), at); ok(abs(R) < 1e-20 and abs(z) < 1e-20, "Schwarzschild: R = %.0e, known 0; identity off by %.0e" % (abs(R), abs(z)))
R, z, t = geo(sp.diag(-1, 4, 4 * sp.sin(x[1]) ** 2, 4 * sp.sin(x[1]) ** 2 * sp.sin(x[2]) ** 2), at); ok(abs(R - sp.Rational(3, 2)) < 1e-20, "round 3-sphere of radius 2 at rest: R = %.6f, known 6/a^2 = 1.5" % R)
rs = np.random.default_rng(4); q = lambda: sp.Rational(int(rs.integers(-9, 10)), 100)
g = sp.zeros(4)
for a in N4:
    for b in range(a, 4): g[a, b] = g[b, a] = ((-1 if a == 0 else 1) if a == b else 0) + sum(q() * x[c] for c in N4) + sum(q() * x[c] * x[d] for c in N4 for d in range(c, 4))
R, z, t = geo(g, {k: sp.Rational(1, 7 + i) for i, k in enumerate(x)}); ok(abs(z) < 1e-18 and abs(t) < 1e-18 and abs(R) > 1e-3, "all ten parts free: R = %.4f, vol R - Lag - slopes of flow = %.0e, vol Theta - slopes of vol n = %.0e" % (R, abs(z), abs(t)))
# (c) numbers
G0, a0, D0, eps, lam, Lam, nu, kap = 1.3, .7, .2, .05, .4, .3, .6, .9; eta = np.diag([-1., 1, 1, 1])
def push(D):
    if D <= D0: return 0.
    lo, hi = 0., D / eps
    for _ in range(200):
        mid = (lo + hi) / 2; lo, hi = (mid, hi) if max(D0, mid / (1 + mid)) + eps * mid < D else (lo, mid)
    return (lo + hi) / 2
def W(p, a): t, w = np.polynomial.legendre.leggauss(400); s = p * (t + 1) / 2; return p / 2 * sum(w * [a * push(4 * np.pi * G0 * u / a) for u in s])
def Gam(g, k): I = np.linalg.inv(g); return .5 * (np.einsum("cd,adb->cab", I, k) + np.einsum("cd,bda->cab", I, k) - np.einsum("cd,dab->cab", I, k))
def Lag(g, k): I = np.linalg.inv(g); G = Gam(g, k); return (-1 if MUT else 1) * vol(g) * (np.einsum("ab,cad,dbc", I, G, G) - np.einsum("ab,cab,dcd", I, G, G))
vol = lambda g: np.sqrt(-np.linalg.det(g)); lapse = lambda g: 1 / np.sqrt(-np.linalg.inv(g)[0, 0])
def Theta(g, k): I = np.linalg.inv(g); dI = -np.einsum("ad,cde,eb->cab", I, k, I); L = lapse(g); return -(L ** 3 / 2 * np.einsum("a,a", dI[:, 0, 0], I[:, 0])) - L * np.einsum("aa", dI[:, :, 0]) + np.einsum("aab,b", Gam(g, k), -L * I[:, 0])
def rel(a, La, nu, kap, rb, rc, u, g, k, y, dy, P, gX, yX): p = np.sqrt(P @ g[1:, 1:] @ P); return (Lag(g, k) - lam * vol(g) * Theta(g, k) ** 2 - 2 * La * vol(g)) / (16 * np.pi * G0) + vol(g) * (P @ dy - W(p, a) + nu * y) - rb * np.sqrt(-g[0, 0]) - rc * ((1 + u) * np.sqrt(-gX[0, 0]) + (yX + kap) * lapse(gX))
pot = lambda h: -h[0, 0] / 2; tr = lambda h: np.trace(eta @ h)
def slow(rb, rc, h, k, y, dy, P, hX, yX): return (Lag(eta, k) - lam * Theta(eta, k) ** 2 - Lam * tr(h)) / (16 * np.pi * G0) + P @ dy - W(np.sqrt(P @ P), a0) + nu * y - rb * pot(h) - rc * (pot(hX) + yX)
S = lambda *s: (lambda z: (z + np.swapaxes(z, -1, -2)) / 2)(rs.normal(size=s))
def draw(): k = S(4, 4, 4); k[0] = 0; return S(4, 4), k, rs.normal(), rs.normal(size=3), rs.normal(size=3) * .3, S(4, 4), rs.normal()
w1 = []
for _ in range(20):
    rb, rc, u = rs.uniform(0, 2, 3); A, B = draw(), draw(); e = []
    for s in (1e-3, 1e-4):
        r = [rel(s * a0, s * Lam, s * nu, s * kap, s * rb, s * rc, s * u, eta + s * h, s * k, s * y, s * dy, s * P, eta + s * hX, s * yX) for h, k, y, dy, P, hX, yX in (A, B)]; l = slow(rb, rc, *A) - slow(rb, rc, *B); e.append(abs((r[0] - r[1]) / s ** 2 - l) / (1 + abs(l)))
    w1.append(e)
w1 = np.array(w1); ok(w1[:, 1].max() < 3e-3 and .05 < np.median(w1[:, 1] / w1[:, 0]) < .2, "slow limit of the action, 20 pairs of fields, all ten parts of the metric free: off by %.0e at s = 1e-3, %.0e at 1e-4" % tuple(w1.max(0)))
# the two identities behind "no form of the metric is assumed", and the energy of Newton's gravity
k = S(4, 4, 4); k[0] = 0; df = np.r_[0, rs.normal(size=3)]; one = np.einsum("c,ab->cab", df, np.eye(4)); z = (Lag(eta, k + one) - Lag(eta, k) - Lag(eta, one)) + df @ k[:, 0, 0]; z2 = Lag(eta, one) + df @ df / 2
ok(abs(z) < 1e-12 and abs(z2) < 1e-12 and abs(Theta(eta, one)) < 1e-14, "bending all four directions alike couples to the clock's rate alone: off by %.0e, %.0e" % (abs(z), abs(z2)))
# (d) a moving bit
def run(sg, f, u, kap, g, y, v): V = np.r_[1 / sg, v]; return -(1 + u) * np.sqrt(-V @ g @ V) - (f * y + kap) * lapse(g) / sg
w2 = []
for f in (0., 1.):
    A, B = [(S(4, 4), rs.normal(), rs.normal(size=3)) for _ in "ab"]; sr = lambda h, y, v: v @ v / 2 - pot(h) - f * y
    for sg in (1e-2, 1e-3): w2.append(abs((run(sg, f, sg ** 2 * .5, sg ** 2 * kap, eta + sg ** 2 * A[0], sg ** 2 * A[1], A[2]) - run(sg, f, sg ** 2 * .5, sg ** 2 * kap, eta + sg ** 2 * B[0], sg ** 2 * B[1], B[2])) / sg - sr(*A) + sr(*B)))
ok(max(w2[1::2]) < 1e-2, "slow limit for a moving bit, free and calm: off by %.0e at speeds of 1e-2 of light, %.0e at 1e-3" % (max(w2[::2]), max(w2[1::2])))
LG.append("%d of %d" % (len(LG) - bad, len(LG))); print(LG[-1]); open(os.path.join(H, "lcc2_known%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
