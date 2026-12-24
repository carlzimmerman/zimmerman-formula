"""LCC5: do the frozen equations give what is known, by routes other than the one the proof takes? Computer algebra and direct integration; no data.
  python3 -B lcc5_known.py          -> lcc5_known.out, exit 0
  python3 -B lcc5_known.py MUTATE   -> lcc5_known_MUTATE.out, exit 1: friction 2H in place of 3H, and light's reach cut by a tenth
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad
MUT = "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); LG, bad = [], 0
def ok(c, s):
    global bad; c = bool(c); bad += not c; LG.append(("PASS  " if c else "FAIL  ") + s); print(LG[-1], flush=True)
t, x, y, z, e = sp.symbols("t x y z e"); X = [t, x, y, z]; lam, G, M, Lam, p0, C0 = sp.symbols("lam G M Lam p0 C0", positive=True); a = sp.Function("a", positive=True)(t); H = a.diff(t) / a; FR = 2 if MUT else 3; F1 = 1 + 3 * lam / 2
def wave(g, a=a): return g.diff(t, 2) + FR * a.diff(t) / a * g.diff(t) - sum(g.diff(q, 2) for q in (x, y, z)) / a ** 2          # the frozen equation, left less right
one = lambda q: sp.series(q, e, 0, 2).removeO().coeff(e, 1)
# 1. Einstein's equations from curvature, to first order in the wave, with the clock's lam and cold matter at rest: a wave with both polarisations along x, of any shape
P, K = (sp.Function(n)(t, x) for n in "PK"); gam = sp.Matrix([[0, 0, 0], [0, P, K], [0, K, -P]])
def ricci(gam):
    g = sp.zeros(4); g[0, 0] = -1
    for i in range(3):
        for j in range(3): g[i + 1, j + 1] = a ** 2 * (int(i == j) + e * gam[i, j])
    g0 = sp.diag(-1, a ** -2, a ** -2, a ** -2); gi = sp.zeros(4); gi[0, 0] = -1
    for i in range(3):
        for j in range(3): gi[i + 1, j + 1] = (int(i == j) - e * gam[i, j]) / a ** 2
    cut = lambda q: (lambda s: s.coeff(e, 0) + e * s.coeff(e, 1))(sp.expand(q))
    Ga = [[[cut(sum(gi[c, d] * (g[d, i].diff(X[j]) + g[d, j].diff(X[i]) - g[i, j].diff(X[d])) for d in range(4)) / 2) for j in range(4)] for i in range(4)] for c in range(4)]
    R = sp.Matrix(4, 4, lambda i, j: cut(sum(Ga[c][i][j].diff(X[c]) - Ga[c][i][c].diff(X[j]) + sum(Ga[c][c][d] * Ga[d][i][j] - Ga[c][j][d] * Ga[d][i][c] for d in range(4)) for c in range(4))))
    return R, g, Ga
R, g, Ga = ricci(gam); r1 = lambda q: sp.simplify(sp.expand(q).coeff(e, 1))
ok(all(r1(R[0, i]) == 0 for i in range(4)), "curvature: R_00 and R_0i have no first-order part, so the clock and the shift hear nothing of a wave")
# trace-reversed equations of the uniform universe with lam: R_ij = (H' + 3H^2) g_ij, whatever makes H; the wave must obey R_ij(1) = (H' + 3H^2) a^2 gam_ij
ok(all(r1(R[i + 1, j + 1] - (H.diff(t) + 3 * H ** 2) * g[i + 1, j + 1] - e * a ** 2 * wave(gam[i, j]) / 2) == 0 for i in range(3) for j in range(3)), "curvature: R_ij - (H' + 3H^2) g_ij is a^2/2 times the frozen equation, for both polarisations of any shape along x")
th = sp.simplify(sum(Ga[i][i][0] for i in range(4))); ok(r1(th) == 0, "the clock's theta is 3H still, so lam does not meet the wave")
# 2. the same for a three-dimensional wave: transverse traceless part made from one free potential, at numbers
lp = lambda f: sum(f.diff(q, 2) for q in (x, y, z)); Y = (x, y, z); V = sp.exp(sp.sin(t) / 3) * sp.sin(x + 2 * y / 3) * sp.cos(z - y / 2 + t / 5) * sp.exp(x / 7)
Pz = lambda i, f: (lp(f) if i == 2 else 0) - f.diff(Y[i], z); P2 = lambda i, j, f: (lp(f) if i == j else 0) - f.diff(Y[i], Y[j])
W = sp.Matrix(3, 3, lambda i, j: Pz(i, Pz(j, V)) - P2(i, j, Pz(2, V)) / 2); at = {t: sp.Rational(7, 5), x: sp.Rational(1, 3), y: sp.Rational(-2, 7), z: sp.Rational(3, 8)}; num = lambda q: complex(q.subs(a, t ** sp.Rational(3, 5)).doit().subs(at).evalf(25)).real
ok(abs(num(sum(W[i, i] for i in range(3)))) < 1e-12 and all(abs(num(sum(W[i, j].diff(Y[i]) for i in range(3)))) < 1e-12 for j in range(3)), "a wave in three dimensions: trace 0 and divergence 0")
# first-order Ricci of a^2(delta + e gam) for trace 0, by Palatini's formula: dR_ij = nabla_c dGam^c_ij (the trace part is zero)
def dric(gam):
    A = a ** 2; h = sp.zeros(4)
    for i in range(3):
        for j in range(3): h[i + 1, j + 1] = A * gam[i, j]
    u = [-1, 1 / A, 1 / A, 1 / A]; g0 = sp.diag(-1, A, A, A); Gm = [[[u[c] * (g0[c, i].diff(X[j]) + g0[c, j].diff(X[i]) - g0[i, j].diff(X[c])) / 2 for j in range(4)] for i in range(4)] for c in range(4)]; rg = range(4)
    dh = lambda c, i, j: h[i, j].diff(X[c]) - sum(Gm[d][c][i] * h[d, j] + Gm[d][c][j] * h[i, d] for d in rg)
    T = [[[u[c] * (dh(i, c, j) + dh(j, c, i) - dh(c, i, j)) / 2 for j in rg] for i in rg] for c in rg]
    return lambda i, j: sum(T[c][i][j].diff(X[c]) + sum(Gm[c][c][d] * T[d][i][j] - Gm[d][c][i] * T[c][d][j] - Gm[d][c][j] * T[c][i][d] for d in rg) for c in rg)
dr = dric(W); rel = []
for i, j in ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)):
    l, r = num(dr(i + 1, j + 1) - (H.diff(t) + 3 * H ** 2) * a ** 2 * W[i, j]), num(a ** 2 * wave(W[i, j]) / 2); rel.append(abs(l - r) / (abs(r) + 1e-3))
ok(max(rel) < 1e-12 and max(abs(num(dr(0, i))) for i in range(4)) < 1e-12, "curvature again, for that three-dimensional wave: the frozen equation, part by part (%.0e), and nothing in R_00, R_0i" % max(rel))
# 3. the push and the bits: a wave meets them at third order only
q = sp.Symbol("q"); vv = sp.symbols("v1:4"); A0, Bi, w0 = sp.symbols("A0 B0 w0"); gm = sp.Matrix([[0, 0, 0], [0, P, K], [0, K, -P]])
bitw = -sp.sqrt(1 - a ** 2 * sum((int(i == j) + e * gm[i, j]) * e * vv[i] * e * vv[j] for i in range(3) for j in range(3))); det = sp.expand((sp.eye(3) + e * gm).det())
ok(not sp.series(bitw, e, 0, 3).removeO().has(P, K) and sp.series(bitw, e, 0, 4).removeO().has(P), "a moving bit of matter meets the wave at third order"); ok(sp.expand(det).coeff(e, 1) == 0 and sp.expand(det).coeff(e, 2) == -P ** 2 - K ** 2, "the volume changes at second order in the wave, so its product with y and kap, zero in the universe, is of third order")
# 4. the metric's own operator, and light
f = sp.Function("f")(t, x, y, z); vol = a ** 3; bx = (-(vol * f.diff(t)).diff(t) + sum((vol * f.diff(q) / a ** 2).diff(q) for q in (x, y, z))) / vol; ok(sp.simplify(bx + wave(f)) == 0, "box of the metric is minus the frozen equation")
# 5. packets
F = sp.Function("F"); s = sp.Symbol("s"); D = lambda k, u: sp.diff(F(s), s, k).subs(s, u).doit() if k else F(u)
c1 = -sp.exp(-p0 * t) / p0; g1 = D(0, x - c1) + c1 * sp.diff(F(x - c1), x); ok(sp.simplify(sp.expand(wave(g1, sp.exp(p0 * t)).doit())) == 0, "Lambda alone: the packet F + c F' at n x - c obeys the equation for every F")
T = sp.Symbol("T", positive=True); c2 = 3 * T / C0; aT = C0 * T ** 2; dt = lambda q: q.diff(T) / (3 * T ** 2); g2 = sp.diff(F(x - c2), x) / c2 ** 2 + F(x - c2) / c2 ** 3          # T = t^(1/3)
ok(sp.simplify(sp.expand((dt(dt(g2)) + FR * dt(aT) / aT * dt(g2) - g2.diff(x, 2) / aT ** 2).doit())) == 0 and sp.simplify(dt(c2) - 1 / aT) == 0, "matter alone: the packet F'/c^2 + F/c^3 at n x - c obeys it for every F, and c' = 1/a")
al = (6 * sp.pi * G * M / F1) ** sp.Rational(1, 3) * T ** 2; ok(sp.simplify(F1 * (dt(al) / al) ** 2 - 8 * sp.pi * G * M / al ** 3 / 3) == 0, "matter alone: the size obeys the first equation of the expansion")
# 6. a universe of matter and Lambda (a' = sqrt(0.3/a + 0.7 a^2)): a wave of any start, integrated on a grid; how far does it come?
size = lambda s: (0.3 / 0.7) ** (1 / 3) * np.sinh(1.5 * np.sqrt(0.7) * s) ** (2 / 3); hb = lambda s: np.sqrt(0.7) / np.tanh(1.5 * np.sqrt(0.7) * s); t0, t1, sup = 0.3, 1.0, 0.3; reach = quad(lambda s: 1 / size(s), t0, t1, epsabs=1e-12)[0]; lim = reach * (0.9 if MUT else 1)
def run(N, L=2.0):
    xs = np.linspace(-L, L, N); h = xs[1] - xs[0]; u = np.where(abs(xs) < sup, np.exp(1 - 1 / np.maximum(1e-300, 1 - (xs / sup) ** 2)), 0.0); v = np.where(abs(xs) < sup, np.sin(9 * xs) * u, 0.0)
    lapl = lambda u: np.concatenate(([0], (u[2:] - 2 * u[1:-1] + u[:-2]) / h ** 2, [0])); S, Tm = np.array([u, v]), t0; n = int((t1 - t0) / (0.4 * h * size(t0))) + 1; dT = (t1 - t0) / n
    rhs = lambda s, S: np.array([S[1], lapl(S[0]) / size(s) ** 2 - FR * hb(s) * S[1]])
    for i in range(n):
        k1 = rhs(Tm, S); k2 = rhs(Tm + dT / 2, S + dT / 2 * k1); k3 = rhs(Tm + dT / 2, S + dT / 2 * k2); k4 = rhs(Tm + dT, S + dT * k3); S = S + dT / 6 * (k1 + 2 * k2 + 2 * k3 + k4); Tm += dT
    top = np.max(abs(S[0])); return np.max(abs(S[0][abs(xs) > sup + lim + 0.01])) / top, np.max(abs(xs[abs(S[0]) > 1e-3 * top]))
r3 = [run(N) for N in (1001, 2001, 4001)]; out, edge = [q[0] for q in r3], r3[-1][1]
ok(out[2] < 1e-6 and out[0] > 10 * out[1] > 100 * out[2], "matter and Lambda: beyond the start's edge plus light's reach (%.4f) nothing arrives: %.0e, %.0e, %.0e of the height on three grids, each twice as fine: grid error" % (reach, *out)); ok(sup + lim - 0.1 < edge < sup + lim + 0.01, "and the wave does come that far: its outer edge (a thousandth of the height) at %.3f of %.3f" % (edge, sup + lim))
# 7. one wave number: fades, and the energy never grows
so = solve_ivp(lambda s, Y: [Y[1], -FR * hb(s) * Y[1] - 400 * Y[0] / size(s) ** 2], (t0, 3), [1, 0], rtol=1e-10, atol=1e-12, dense_output=True); ts = np.linspace(t0, 3, 4000); hh, hd = so.sol(ts); En = hd ** 2 + 400 * hh ** 2 / size(ts) ** 2
ok(np.all(np.diff(En) < 1e-7 * En[0]), "h'^2 + q^2 h^2/a^2 never grows"); amp = [np.max(abs(hh[(ts > s) & (ts < s + .35)])) * size(s) for s in (0.4, 1.5)]; ok(abs(amp[1] / amp[0] - 1) < 0.12, "a short wave fades as 1/a (%.2f of the height times size left)" % (amp[1] / amp[0]))
# 8. the altered statements are really different
g = sp.cos(x - t); ok(sp.simplify(g.diff(t, 2) - (1 + lam) * g.diff(x, 2)) != 0, "altered 1: with speed^2 1 + lam the packet cos(x - t) fails"); tw = sp.cos(x); ok(tw.diff(t, 2) - tw.diff(x, 2) != 0 and sp.simplify(ricci(sp.Matrix([[0, tw, 0], [tw, 0, 0], [0, 0, 0]]))[0].applyfunc(lambda q: sp.expand(q).coeff(e, 1).subs(a, 1).doit())) == sp.zeros(4), "altered 4: a bending with a lengthwise part, gam_12 = cos x in still space, has no curvature (it is a change of coordinates) and yet does not obey the wave equation")
n = sum(s.startswith("PASS") for s in LG); LG.append("%d of %d pass" % (n, len(LG))); print(LG[-1]); open(os.path.join(HERE, "lcc5_known%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
