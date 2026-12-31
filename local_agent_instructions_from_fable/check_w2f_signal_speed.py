# Independent check of the signal speed of a scalar with Lagrangian P(X), X = |grad phi|^2 - (d phi/dt)^2 (c = 1),
# on a STATIC background phi0 = G*x (a body's field), straight from the Euler-Lagrange equation. No formula assumed.
import sympy as sp
t, x, y, e, G, w, kx, ky = sp.symbols("t x y e G w kx ky", real=True)
P = sp.Function("P"); Xs = sp.symbols("X", positive=True)
pi = sp.Function("pi")(t, x, y); phi = G * x + e * pi
X = sp.diff(phi, x)**2 + sp.diff(phi, y)**2 - sp.diff(phi, t)**2
PX = sp.Function("PX")  # P'(X) kept abstract; field equation: d_t(-PX phi_t) + d_x(PX phi_x) + d_y(PX phi_y) = 0 up to a factor
EL = -sp.diff(PX(X) * sp.diff(phi, t), t) + sp.diff(PX(X) * sp.diff(phi, x), x) + sp.diff(PX(X) * sp.diff(phi, y), y)
lin = sp.diff(EL, e).subs(e, 0).doit()
wave = sp.cos(kx * x + ky * y - w * t)
disp = sp.simplify((lin.subs(pi, wave).doit()) / wave)
d1, d2 = sp.symbols("P_X P_XX")
disp = disp.replace(lambda z: isinstance(z, sp.Subs), lambda z: z.doit())
disp = sp.simplify(disp.subs({sp.Derivative(PX(Xs), Xs).subs(Xs, G**2): d2}).subs(PX(G**2), d1))
disp = sp.simplify(disp.subs(sp.diff(PX(Xs), Xs).subs(Xs, G**2), d2))
print("dispersion relation (must vanish):", disp)
w2 = sp.solve(sp.Eq(disp, 0), w**2)
print("omega^2 =", sp.simplify(w2[0]) if w2 else "unsolved")
c_par = sp.simplify(w2[0].subs(ky, 0) / kx**2); c_perp = sp.simplify(w2[0].subs(kx, 0) / ky**2)
print("speed^2 ALONG the field  =", c_par.subs(G**2, Xs), "  (X = G^2)")
print("speed^2 ACROSS the field =", c_perp)
# Ergo's kinetic function, 2 P_X = mu(g), X = g^2, with the recorded constants
a0 = 9.3603e-11; g_floor = 6.95685e-12; g_edge = 7.49107e-12
D0 = g_edge / (a0 + g_edge); eps = 1 - a0 * D0 / g_floor
g = sp.symbols("g", positive=True)
mu_thr = (1 - eps) - a0 * D0 / g; mu_out = g / (a0 + g) - eps
print("constants recovered from Ergo's table: D0 = %.6f, eps = %.6f" % (D0, eps))
for name, mu, pts in [("threshold branch", mu_thr, [g_floor * 1.0001, (g_floor + g_edge) / 2, g_edge]), ("outer branch", mu_out, [g_edge, a0, 10 * a0, 1000 * a0])]:
    ratio = sp.simplify((mu + g * sp.diff(mu, g)) / mu)   # = (P_X + 2 X P_XX)/P_X with 2 P_X = mu, X = g^2
    for p in pts:
        r = float(ratio.subs(g, p))
        print("  %-16s g = %10.4e (%8.4f a0): Ergo's c_s^2 = %.6f | speed^2 along the field = %10.4f -> %7.3f c" % (name, p, p / a0, 1 / r, r, r ** 0.5))
# Control: the same field equation on a background that only changes in TIME, phi0 = Q*t (X = -Q^2).
# This is where the formula P_X/(P_X + 2 X P_XX) belongs.
Q = sp.symbols("Q", real=True); phi_t = Q * t + e * pi
Xt = sp.diff(phi_t, x)**2 + sp.diff(phi_t, y)**2 - sp.diff(phi_t, t)**2
ELt = -sp.diff(PX(Xt) * sp.diff(phi_t, t), t) + sp.diff(PX(Xt) * sp.diff(phi_t, x), x) + sp.diff(PX(Xt) * sp.diff(phi_t, y), y)
lt = sp.simplify((sp.diff(ELt, e).subs(e, 0).doit().subs(pi, wave).doit()) / wave)
A, B = sp.symbols("P_X P_XX")
lt = lt.replace(lambda z: isinstance(z, sp.Subs), lambda z: B).subs(PX(-Q**2), A)
w2t = sp.solve(sp.Eq(lt, 0), w**2)[0]
print("control, background changing in time: speed^2 =", sp.simplify(w2t.subs(ky, 0) / kx**2).subs(Q**2, -sp.Symbol("X")), "  (X = -Q^2)")
