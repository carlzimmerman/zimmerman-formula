"""LCC15: the equations of a world made of flat sheets, and the one identity the plan of proof rests on, checked by computer algebra
against the action's own density. h = diag(a^2, b^2, b^2), all fields functions of time t and height x; matter: n bits per dx, speed u, rest mass 1, state f.
Each rest must be zero (what stands beside k_x is zero because the helper keeps k even). It shows the plan to be sound; it proves nothing.
Run: python3 -B lcc15_known.py ; with MUTATE=1 one number in every line is made wrong and every line must fail."""
import os, random
import sympy as sp
MUT = os.environ.get('MUTATE') == '1'
t, x = sp.symbols('t x', real=True); G, Lam, mf = sp.symbols('G Lambda f', real=True); pi = sp.pi; q = sp.Symbol('q')
F = lambda s: sp.Function(s)(t, x)
a, b, N, l, V, n, u, Y, P = [F(s) for s in ('a', 'b', 'N', 'l', 'V', 'n', 'u', 'Y', 'P')]
nu, mu, kp = [sp.Function(s)(t) for s in ('nu', 'mu', 'kp')]
Wf = q**2 / 3 + q**4 / 7                               # any even energy of the push will do
W = lambda p: Wf.subs(q, p); Wp = lambda p: sp.diff(Wf, q).subs(q, p)
v = a * b**2; S = l.diff(x)
A_ = (a.diff(t) - V * a.diff(x)) / a - V.diff(x); B_ = (b.diff(t) - V * b.diff(x)) / b
k1 = (A_ - S / v) / N; k2 = (B_ - S / v) / N; k = k1 + 2 * k2; kk = k1**2 + 2 * k2**2; s = (k1 - k2) / 3
L3 = 2 * b.diff(x)**2 / (a**2 * b**2); Fl = -4 * b.diff(x) / (b * a**2)
own = sp.sqrt(N**2 - a**2 * (u + V)**2)
L = (N * v * (kk - k**2) + v * (N * L3 - N.diff(x) * Fl) - 2 * Lam * N * v) / (16 * pi * G) + v * (P * Y.diff(x) - N * W(a * P) + Y * nu + kp * mu) - n * own - n * mf * Y
EL = lambda f: L.diff(f) - L.diff(f.diff(t)).diff(t) - L.diff(f.diff(x)).diff(x)
no = lambda e: e.subs(V, 0).doit()
g = no(N / own); r = a / b; w = b * a * u / no(own); Q = no(s) * b**3; H = a * P * Wp(a * P) - W(a * P)
# concrete functions and numbers
vals = {a: 1 + sp.sin(x + t) / 5, b: 1 + sp.cos(2 * x - t) / 7, N: 1 + sp.sin(x + 2 * t) / 9, l: sp.cos(x) * t, n: 2 + sp.cos(x), u: sp.sin(x + t) / 3, Y: sp.cos(x) * (1 + t), P: sp.sin(2 * x) / 2 + t}
nums = {nu: 0.7 + t, mu: 1.3 - t, kp: 0.2 + t**2}
random.seed(15)
def size(e, y=None):
    """largest value of e at three places; y: what Y_x is on a motion (told by the flux)"""
    e = no(e)
    if y is not None: e = e.subs(Y.diff(x), y).doit()
    e = e.subs(vals).subs(nums).doit(); out = 0
    for _ in range(3):
        c = {t: random.uniform(0.1, 0.6), x: random.uniform(0, 6), G: random.uniform(0.5, 2), Lam: random.uniform(0, 1), mf: random.uniform(0, 1)}
        out = max(out, abs(complex(sp.N(e.subs(c), 30))))
    return out
kx = no(k).diff(x); bad = 0
def line(name, e, y=None, at=1.0):
    global bad
    z = size(e, y); ok = z < 1e-9 * at
    bad += (not ok); print(f"{'PASS' if ok else 'FAIL'}  {name}: rest {z:.1e}")
m = lambda good, wrong: wrong if MUT else good
# 1 the helper keeps k even
line('helper: k is even', EL(l) * 16 * pi * G + m(4, 3) * no(k).diff(x))
# 2 energy, 3 clock, 4 momentum, 5 rate of Q (told by h_11 alone), 6 matter
R3 = -4 / (a * b) * (b.diff(x) / a).diff(x) - 2 * b.diff(x)**2 / (a**2 * b**2)
line('energy', EL(N) * 16 * pi * G - (v * (R3 - no(kk - k**2) - 2 * Lam - m(16, 8) * pi * G * W(a * P)) - 16 * pi * G * n * g))
c1 = -2 * no(k).diff(t) - 24 * pi * G * kp * mu
clock = c1 * v + 2 * ((b**2 / a) * N.diff(x)).diff(x) - 2 * N * v * (no(kk) - Lam) - 8 * pi * G * n * (2 * g - 1 / g) * N - 24 * pi * G * v * nu * Y - m(16, 24) * pi * G * v * N * H
line('clock', (a * EL(a) + b * EL(b) - N * EL(N)) * 16 * pi * G + 2 * clock - m(0, 0), N * a * Wp(a * P))
line('momentum: Q\' = -4 pi G n w', EL(V) * 12 * pi * G - 3 * r * Q.diff(x) - m(12, 6) * pi * G * n * r * w + v * kx)
p_x = n * g * (a * u / N)**2 / v
rate = no(k).diff(t) / 3 + sp.Rational(3, 2) * N * no(k2)**2 + 3 * no(s) * N * no(k2) - (N * b.diff(x)**2 + 2 * N.diff(x) * b * b.diff(x)) / (2 * a**2 * b**2) - Lam * N / 2 + 4 * pi * G * (Y * nu + kp * mu - N * W(a * P)) + m(4, 2) * pi * G * N * p_x
line('rate of Q', EL(a) * 16 * pi * G + 4 * b**2 * (Q.diff(t) / b**3 - rate), N * a * Wp(a * P))
Dt = lambda f: f.diff(t) + u * f.diff(x)
force = -sp.diff(no(own), x).subs(u.diff(x), 0) - mf * Y.diff(x)
gam = sp.sqrt(1 + w**2 / b**2)
claim = -(gam / r) * N.diff(x) - mf * Y.diff(x) / r - m(3, 2) * N * no(s) * w + N * w**2 * b.diff(x) / (r * b**3 * gam)
line('matter: rate of w', Dt(w) - claim - (Dt(a**2 * u / no(own)) - force) / r)
# 7 the identity between two slices with the same r, Q, X, w and k: energy of 2 tried with N2 - N1/L, less energy of 1 tried with N2 L - N1, and clocks tried with 2 beta; L = b2/b1 = e^beta
be, z, n1, n2, W1, W2, g1, g2, p1, p2, y1, y2, ka, Q0, c2, c3 = sp.symbols('beta z n1 n2 W1 W2 g1 g2 p1 p2 y1 y2 kappa Q0 c2 c3', real=True)
E = lambda y: sp.exp(y) - 1 - y; Le = sp.exp(be); f2 = n2 - n1 / Le; f1 = n2 * Le - n1; H1 = p1 * g1 - W1; H2 = p2 * g2 - W2
left = (f2 * (6 * Q0**2 / Le**3 - 2 * ka * Le**3 + 4 * Le**3 * W2) - f1 * (6 * Q0**2 - 2 * ka + 4 * W1)
        + 2 * be * (Le**3 * (2 * n2 * (ka + 6 * Q0**2 / Le**6) - c2 + 6 * y2 + 4 * n2 * H2) - (2 * n1 * (ka + 6 * Q0**2) - c2 + 6 * y1 + 4 * n1 * H1)))
right = (2 * ka * (Le**3 * n2 * E(-2 * be) + n1 * E(2 * be)) - 6 * Q0**2 * (n2 / Le**3 * E(4 * be) + n1 * E(-4 * be)) - 2 * be * c2 * (Le**3 - 1) + 12 * be * (Le**3 * y2 - y1)
         - 4 * (n2 * Le * (W1 - W2 - g2 * (p1 - p2)) + n1 * Le**2 * (W2 - W1 - g1 * (p2 - p1)) - Le**3 * n2 * H2 * E(-2 * be) - n1 * H1 * E(m(2, 3) * be)) + 4 * (Le**2 * p2 - p1) * (n2 * Le * g2 - n1 * g1))
gm = lambda y: sp.sqrt(1 + z * sp.exp(-2 * y)); h = lambda y: sp.exp(-y) * gm(y); hp = sp.diff(h(be), be)
mat = (gm(be) * f2 - gm(0) * f1) + be * ((2 * gm(be) - 1 / gm(be)) * n2 - (2 * gm(0) - 1 / gm(0)) * n1) + n2 * Le * (h(0) - h(be) + be * hp) + n1 * (h(be) - h(0) - m(1, 2) * be * hp.subs(be, 0))
push = (Le**3 - 1) * (y2 - y1) - 3 * be * (Le**3 * y2 - y1) + Le**3 * y2 * E(-3 * be) + y1 * E(m(3, 2) * be)
for name, e in (('two slices: space', left - right), ('two slices: matter', mat), ('two slices: potential of the push', push)):
    zz = 0
    for _ in range(4):
        c = {f: random.uniform(-1, 1) for f in (be, W1, W2, g1, g2, p1, p2, y1, y2, ka, Q0, c2, c3)}; c.update({z: random.uniform(0, 3), n1: random.uniform(0.5, 2), n2: random.uniform(0.5, 2)})
        zz = max(zz, abs(complex(sp.N(e.subs(c), 30))))
    ok = zz < 1e-9; bad += (not ok); print(f"{'PASS' if ok else 'FAIL'}  {name}: rest {zz:.1e}")
print('ALL PASS' if bad == 0 else f'{bad} of 9 FAIL')
