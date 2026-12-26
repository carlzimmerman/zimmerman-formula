"""LCC8: known answers for the definitions in LCC8_Statement.lean, copied here line by line (low, acc, along, lean, room, act, runs; Gam, vol, lapse, Lag, Theta, slow as in LCC2's lcc2_known.py).
(a) the clock's acceleration from Christoffel's symbols: Rindler, Schwarzschild, de Sitter, and a metric with all ten parts free in space and time. (b) at rest: sqrt(-g) = N sqrt(h), slope of N.
(c) act at c = 1/root(s) -> slow, all ten parts free. (d) act's push, flux varied away, against STA1's own form N sqrt(h) F(|D(N y)|/N). (e) the flux law without N, place by place.
(f) push and pull at a place, strong gravity: act's slopes by small steps. (g) a moving bit. (h) RFM3's action misses (e) and (f).
python3 -B lcc8_known.py -> lcc8_known.out | MUTATE -> lcc8_known_MUTATE.out, exit 1: the new term at half strength. Information only; adopts nothing; footings never pooled."""
import os, sys, sympy as sp, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; NEW = .5 if MUT else 1.; LG = []; bad = 0; N4 = range(4); T = np.testing
def ok(c, s):
    global bad; bad += not c; LG.append(("PASS " if c else "FAIL ") + s); print(LG[-1], flush=True)
rs = np.random.default_rng(8); x = sp.symbols("x0:4", real=True)
# (a) every slope is taken by sympy, then numbers with 40 digits are put in
def clock_side(g, y, at):
    sub = lambda e: sp.N(sp.sympify(e).subs(at), 40); g0 = g.applyfunc(sub); I = g0.inv(); k = [g.diff(v).applyfunc(sub) for v in x]
    dI = [-I * m * I for m in k]; N = 1 / sp.sqrt(-I[0, 0]); dN = [N ** 3 / 2 * m[0, 0] for m in dI]; n = [-N * I[a, 0] for a in N4]; low = [sum(g0[m, a] * n[a] for a in N4) for m in N4]
    dn = [[-dN[c] * I[a, 0] - N * dI[c][a, 0] for a in N4] for c in N4]; dlow = [[sum(k[c][m, a] * n[a] + g0[m, a] * dn[c][a] for a in N4) for m in N4] for c in N4]                         # by the product rule, not by low = -N d tau
    G = [[[sum(I[c, d] * (k[a][d, b] + k[b][d, a] - k[d][a, b]) for d in N4) / 2 for b in N4] for a in N4] for c in N4]
    acc = [sum(n[j] * (dlow[j][m] - sum(G[c][j][m] * low[c] for c in N4)) for j in N4) for m in N4]; y0, dy = sub(y), [sub(sp.diff(y, v)) for v in x]
    along = lambda d: [d[m] + low[m] * sum(n[j] * d[j] for j in N4) for m in N4]; one = [along(dy)[m] + y0 * acc[m] for m in N4]
    two = [v / N for v in along([dN[m] * y0 + N * dy[m] for m in N4])]; dA = [[dy[j] * low[m] + y0 * dlow[j][m] for m in N4] for j in N4]; el = [sum(n[j] * (dA[j][m] - dA[m][j]) for j in N4) for m in N4]
    off = max([abs(low[0] + N)] + [abs(v) for v in low[1:]] + [abs(a - b / N) for a, b in zip(acc, along(dN))] + [abs(a - b) for a, b in zip(one, two)] + [abs(a - b) for a, b in zip(one, el)]); return acc, off, low
half = sp.Rational(1, 2); at = dict(zip(x, [sp.Rational(k, 10) for k in (3, 14, 11, 7)])); yy = sp.sin(x[0] + 2 * x[1]) + x[2] * x[3]; m0 = sp.Rational(1, 5); f0 = 1 - 2 * m0 / x[1]; a2 = sp.exp(sp.Rational(3, 5) * x[0])
a, o, _ = clock_side(sp.diag(-x[1] ** 2, 1, 1, 1), yy, at); ok(abs(a[1] - 1 / at[x[1]]) < 1e-25 and o < 1e-25, "Rindler: a_x = %.6f, known 1/x = %.6f" % (a[1], 1 / at[x[1]]))
a, o, _ = clock_side(sp.diag(-f0, 1 / f0, x[1] ** 2, x[1] ** 2 * sp.sin(x[2]) ** 2), yy, at); w = (m0 / (x[1] ** 2 * f0)).subs(at); ok(abs(a[1] - w) < 1e-25 and o < 1e-25, "Schwarzschild, a clock at rest: a_r = %.6f, known m/(r^2 (1 - 2m/r)) = %.6f" % (a[1], w))
a, o, _ = clock_side(sp.diag(-1, a2, a2, a2), yy, at); ok(max(map(abs, a)) < 1e-25 and o < 1e-25, "de Sitter, a clock that goes with the expansion: a = %.0e, known 0" % max(map(abs, a)))
q = lambda: sp.Rational(int(rs.integers(-9, 10)), 100); g = sp.zeros(4)
for i in N4:
    for j in range(i, 4): g[i, j] = g[j, i] = ((-1 if i == 0 else 1) if i == j else 0) + sum(q() * v for v in x) + sum(q() * x[c] * x[d] for c in N4 for d in range(c, 4))
a, o, low = clock_side(g, yy, {k: sp.Rational(1, 7 + i) for i, k in enumerate(x)}); ok(o < 1e-25 and min(map(abs, a)) > 1e-4, "all ten parts free, in space and time, a = (%.4f, %.4f, %.4f, %.4f): a_m = D_m ln N, D_m y + y a_m = D_m(N y)/N = electric part, n_m = -N d_m tau, all to %.0e" % (*a, o))
# numbers from here on
G0, a0, D0, eps, lam, Lam, nu, kap, mu = 1.3, .7, .2, .05, .4, .3, .6, .9, 1.7; eta = np.diag([-1., 1, 1, 1]); S = lambda *s: (lambda z: (z + np.swapaxes(z, -1, -2)) / 2)(rs.normal(size=s)); inv = np.linalg.inv; GL = np.polynomial.legendre.leggauss(60)
def push(D):
    """max(D0, E/(1+E)) + eps E = D"""
    if D <= D0: return 0.
    b = 1 + eps - D; e = (-b + np.sqrt(b * b + 4 * eps * D)) / (2 * eps); return e if e / (1 + e) > D0 else (D - D0) / eps
def slope(p, a): return a * push(4 * np.pi * G0 * p / a)
def W(p, a):
    e1 = D0 / (1 - D0); cut = [0] + [c for c in (D0 * a / (4 * np.pi * G0), (D0 + eps * e1) * a / (4 * np.pi * G0)) if c < p] + [p]
    return sum((v - u) / 2 * sum(w * slope((u + v) / 2 + (v - u) / 2 * t, a) for t, w in zip(*GL)) for u, v in zip(cut[:-1], cut[1:]))
vol = lambda g: np.sqrt(-np.linalg.det(g)); lapse = lambda g: 1 / np.sqrt(-inv(g)[0, 0]); room = lambda g: np.sqrt(np.linalg.det(g[1:, 1:])); length = lambda g, P: np.sqrt(P @ g[1:, 1:] @ P); pot = lambda h: -h[0, 0] / 2; tr = lambda h: np.trace(eta @ h)
def Gam(g, k): I = inv(g); return .5 * (np.einsum("cd,adb->cab", I, k) + np.einsum("cd,bda->cab", I, k) - np.einsum("cd,dab->cab", I, k))
def Lag(g, k): I = inv(g); G = Gam(g, k); return vol(g) * (np.einsum("ab,cad,dbc", I, G, G) - np.einsum("ab,cab,dcd", I, G, G))
def Theta(g, k): I = inv(g); dI = -np.einsum("ad,cde,eb->cab", I, k, I); L = lapse(g); return -(L ** 3 / 2 * np.einsum("a,a", dI[:, 0, 0], I[:, 0])) - L * np.einsum("aa", dI[:, :, 0]) + np.einsum("aab,b", Gam(g, k), -L * I[:, 0])
def lean(g, k): I = inv(g); return np.array([lapse(g) ** 2 / 2 * -np.einsum("d,de,e", I[0], k[i + 1], I[:, 0]) for i in range(3)])
def act(a, La, nu, kap, mu, rb, rc, u, g, k, y, dy, P, gX, yX, new=None): new = NEW if new is None else new; return (Lag(g, k) - lam * vol(g) * Theta(g, k) ** 2 - 2 * La * vol(g)) / (16 * np.pi * G0) + vol(g) * (P @ dy + new * y * (P @ lean(g, k)) - W(length(g, P), a) + y * nu + kap / lapse(g) * mu) - rb * np.sqrt(-g[0, 0]) - rc * ((1 + u) * np.sqrt(-gX[0, 0]) + yX * lapse(gX) + kap)
def slow(rb, rc, h, k, y, dy, P, hX, yX): return (Lag(eta, k) - lam * Theta(eta, k) ** 2 - Lam * tr(h)) / (16 * np.pi * G0) + P @ dy - W(np.sqrt(P @ P), a0) + nu * y - rb * pot(h) - rc * (pot(hX) + yX)
def bent(): return eta + .25 * S(4, 4)
e1 = e2 = 0
for _ in range(50):
    b, k = bent(), S(4, 4, 4); k[0] = 0; e1 = max(e1, abs(vol(b) / (lapse(b) * room(b)) - 1)); v = rs.normal(size=3); d = 1e-5; dg = np.einsum("i,iab->ab", v, k[1:]); e2 = max(e2, abs((lapse(b + d * dg) - lapse(b - d * dg)) / (2 * d) - lapse(b) * v @ lean(b, k)))
ok(e1 < 1e-12 and e2 < 1e-7, "at rest, 50 bent metrics: sqrt(-g) = N sqrt(h) to %.0e; slope of N = N lean to %.0e" % (e1, e2))
def draw(): k = S(4, 4, 4); k[0] = 0; return S(4, 4), k, rs.normal(), rs.normal(size=3), rs.normal(size=3) * .3, S(4, 4), rs.normal()
w1 = []
for _ in range(20):
    rb, rc, u = rs.uniform(0, 2, 3); A, B = draw(), draw(); e = []
    for s in (1e-3, 1e-4):
        r = [act(s * a0, s * Lam, s * nu, s * kap, s * mu, s * rb, s * rc, s * u, eta + s * h, s * k, s * y, s * dy, s * P, eta + s * hX, s * yX) for h, k, y, dy, P, hX, yX in (A, B)]; l = slow(rb, rc, *A) - slow(rb, rc, *B); e.append(abs((r[0] - r[1]) / s ** 2 - l) / (1 + abs(l)))
    w1.append(e)
w1 = np.array(w1); ok(w1[:, 1].max() < 5e-3 and .05 < np.median(w1[:, 1] / w1[:, 0]) < .2, "slow limit of the action on record, 20 pairs of fields, all ten parts free: off by %.0e at s = 1e-3, %.0e at 1e-4" % tuple(w1.max(0)))
def still(shift=True):
    """a metric at rest, clock's rate and slopes far from flat; no shift if asked"""
    b, k = bent(), S(4, 4, 4); k[0] = 0
    if not shift: b[0, 1:] = b[1:, 0] = 0; k[:, 0, 1:] = 0; k[:, 1:, 0] = 0
    return b, k
def F(s, a):
    """STA1's function: F' = P(s), the turned round slope"""
    e1 = D0 / (1 - D0); flux = lambda u: a / (4 * np.pi * G0) * (max(D0, u / a / (1 + u / a)) + eps * u / a); cut = [0] + [c for c in (e1 * a,) if c < s] + [s]; return sum((v - u) / 2 * sum(w * flux((u + v) / 2 + (v - u) / 2 * t) for t, w in zip(*GL)) for u, v in zip(cut[:-1], cut[1:]))
zero = lambda b, k, y, dy, P, new=None: act(a0, 0, 0, 0, 0, 0, 0, 0, b, k, y, dy, P, b, y, new) - act(a0, 0, 0, 0, 0, 0, 0, 0, b, k, 0., 0 * dy, 0 * P, b, 0., new)
def d_test(new):
    big = 0
    for _ in range(30):
        b, k = still(); y, dy = rs.uniform(.5, 2), rs.normal(size=3) * 2; I3 = inv(b[1:, 1:]); L = lapse(b); s = (dy * L + y * L * lean(b, k)) / L; up = I3 @ s; ss = np.sqrt(s @ up)                                      # D(N y)/N, index up, size
        p = a0 / (4 * np.pi * G0) * (max(D0, ss / a0 / (1 + ss / a0)) + eps * ss / a0); best = zero(b, k, y, dy, p * up / ss, new); near = max(zero(b, k, y, dy, p * up / ss + d, new) for d in .1 * p * rs.normal(size=(12, 3))); want = L * room(b) * F(ss, a0); big = max(big, abs(best / want - 1), max(0, near / best - 1))
    return big
def e_test(new):
    big = 0
    for _ in range(50):
        b, k = still(); f, df, P, rc = rs.normal(), rs.normal(size=3), rs.normal(size=3), rs.normal(); L = lapse(b); y, dy, d = rs.normal(), rs.normal(size=3), 1e-3; g = lambda t: act(a0, Lam, nu, kap, mu, .3, rc, .2, b, k, y + t * f, dy + t * df, P, b, y + t * f, new)
        dphi = L * df + f * L * lean(b, k); big = max(big, abs((g(d) - g(-d)) / (2 * d) - (room(b) * (P @ dphi + nu * L * f) - rc * L * f)))
    return big
def f_test(new):
    """fields that obey V8's end at a place; then act must not change to first order there"""
    big = 0
    for _ in range(30):
        b, k = still(False); P = rs.normal(size=3) * .06; u, y, rc = rs.uniform(0, .5), rs.uniform(.5, 2), rs.uniform(.5, 2); L, l = lapse(b), length(b, P); s = slope(l, a0) / l * (b[1:, 1:] @ P); lea = -s / (1 + u); dN = L * lea; k[1:, 0, 0] = -2 * L * dN; dy = s - y * lea; d = 1e-6
        big = max(big, np.abs(lean(b, k) - lea).max(), abs((1 + u) * np.sqrt(lea @ inv(b)[1:, 1:] @ lea) - slope(l, a0)))
        for v in np.eye(3):
            fl = lambda t: act(a0, Lam, nu, kap, mu, .3, rc, u, b, k, y, dy, P + t * v, b, y, new); pl = lambda t: act(a0, Lam, nu, kap, mu, .3, rc, u, b, k, y, dy, P, b + t * np.einsum("i,iab->ab", v, k[1:]), y + t * dy @ v, new); big = max(big, abs(fl(d) - fl(-d)) / (2 * d), abs(pl(d) - pl(-d)) / (2 * d))
    return big
e = d_test(None); ok(e < 1e-9, "the push with the flux varied away is STA1's N sqrt(h) F(|D(N y)|/N), 30 bent metrics with shift: off by %.0e" % e)
e = e_test(None); ok(e < 1e-7, "the push's potential varied: sqrt(h) (P grad phi + nu phi) - rc phi with phi = N f, no N left, 50 places: off by %.0e" % e)
e = f_test(None); ok(e < 1e-5, "push = pull at any strength: fields with (1 + u) a_i = -W' P_i/|P| leave the action still when flux and place are varied by steps of 1e-6, 30 places: off by %.0e" % e)
def runs(sg, f, u, kap, g, y, v): V = np.r_[1 / sg, v]; return -(1 + u) * np.sqrt(-V @ g @ V) - (f * y * lapse(g) + kap) / sg
w2 = []
for f in (0., 1.):
    A, B = [(S(4, 4), rs.normal(), rs.normal(size=3)) for _ in "ab"]; sr = lambda h, y, v: v @ v / 2 - pot(h) - f * y
    for sg in (1e-2, 1e-3): w2.append(abs((runs(sg, f, sg ** 2 * .5, sg ** 2 * kap, eta + sg ** 2 * A[0], sg ** 2 * A[1], A[2]) - runs(sg, f, sg ** 2 * .5, sg ** 2 * kap, eta + sg ** 2 * B[0], sg ** 2 * B[1], B[2])) / sg - sr(*A) + sr(*B)))
ok(max(w2[1::2]) < 1e-2, "slow limit for a moving bit, free and calm: off by %.0e at speeds of 1e-2 of light, %.0e at 1e-3" % (max(w2[::2]), max(w2[1::2])))
e, f = e_test(0.), f_test(0.); ok(e > .1 and f > .1, "RFM3's action, the same two checks: off by %.1f and %.1f, as it should be" % (e, f))
LG.append("%d of %d" % (len(LG) - bad, len(LG))); print(LG[-1]); open(os.path.join(H, "lcc8_known%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
