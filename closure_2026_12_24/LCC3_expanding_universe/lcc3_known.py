"""LCC3: the definitions of LCC3_Statement.lean, copied line by line, against known answers. Shows the statements likely true; proves nothing. MUTATE=1: the lam term and the size get a wrong number, must fail (exit 1)."""
import os, sys, sympy as sp
MUT = os.environ.get("MUTATE") == "1"; R4 = range(4); bad = 0
def ok(name, c, s):
    global bad; bad += not c; print("PASS" if c else "FAIL", name, " " + s, flush=True)
zero = lambda e: sp.simplify(e) == 0
N, a, Nd, ad, lam, Lam = sp.symbols("N a Nd ad lam Lam"); G, t = sp.Symbol("G", positive=True), sp.Symbol("t", positive=True)
sy = lambda n: sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"{n}{min(i, j)}{max(i, j)}"))
H, K = sy("h"), [sy(f"k{c}_") for c in R4]; F = lambda n: sp.Function(n)(t)
Nt, at = F("N"), F("a"); on = lambda e: e.subs({Nd: Nt.diff(t), ad: at.diff(t)}).subs({N: Nt, a: at}); rate = at.diff(t) / (at * Nt)

# the first variation of Lag - lam vol Theta^2 - 2 Lam vol about even N a, all ten parts of the metric free
g0 = sp.diag(-N**2, a**2, a**2, a**2); k0 = [sp.diag(-2 * N * Nd, 2 * a * ad, 2 * a * ad, 2 * a * ad)] + [sp.zeros(4)] * 3
I0 = g0.inv(); dI = -I0 * H * I0; v0 = N * a**3; dv = v0 * (I0 * H).trace() / 2; n0 = N; dn = N**3 / 2 * dI[0, 0]
Gam = lambda I, k: [[[sum(I[c, d] * (k[x][d, b] + k[b][d, x] - k[d][x, b]) for d in R4) / 2 for b in R4] for x in R4] for c in R4]
G0 = Gam(I0, k0); dG = [[[x + y for x, y in zip(p, q)] for p, q in zip(P, Q)] for P, Q in zip(Gam(dI, k0), Gam(I0, K))]
quad = lambda I, A, B: sum(I[i, j] * (A[c][i][d] * B[d][j][c] - A[c][i][j] * B[d][c][d]) for i in R4 for j in R4 for c in R4 for d in R4 if I[i, j] != 0)
L0 = v0 * quad(I0, G0, G0); dL = dv * quad(I0, G0, G0) + v0 * (quad(dI, G0, G0) + quad(I0, dG, G0) + quad(I0, G0, dG))
J0 = [-I0 * k0[c] * I0 for c in R4]; dJ = [-(dI * k0[c] * I0 + I0 * K[c] * I0 + I0 * k0[c] * dI) for c in R4]
th0 = sum(-(n0**3 / 2 * J0[x][0, 0]) * I0[x, 0] - n0 * J0[x][x, 0] for x in R4) + sum(G0[x][x][b] * (-n0 * I0[b, 0]) for x in R4 for b in R4)
dth = sum(-(3 * n0**2 * dn / 2 * J0[x][0, 0] + n0**3 / 2 * dJ[x][0, 0]) * I0[x, 0] - n0**3 / 2 * J0[x][0, 0] * dI[x, 0] - dn * J0[x][x, 0] - n0 * dJ[x][x, 0] for x in R4) \
    + sum(dG[x][x][b] * (-n0 * I0[b, 0]) + G0[x][x][b] * (-dn * I0[b, 0] - n0 * dI[b, 0]) for x in R4 for b in R4)
ok("X3", zero(on(th0) - 3 * rate), "Theta = 3 H from its definition")

# Scal from its definition on even N(t) a(t)
gt = on(g0); It = gt.inv(); X = [t] + list(sp.symbols("x1:4")); Dg = [gt.diff(z) for z in X]; C = Gam(It, Dg)
Ric = lambda i, j: sum(C[c][i][j].diff(X[c]) - C[c][i][c].diff(X[j]) for c in R4) + sum(C[c][c][d] * C[d][i][j] - C[c][j][d] * C[d][i][c] for c in R4 for d in R4)
Scal = sum(It[i, i] * Ric(i, i) for i in R4); ok("X3", zero(Scal - 6 * (rate.diff(t) / Nt + 2 * rate**2)), "Scal = 6 (H'/N + 2 H^2) from its definition")
flow0 = Nt * at**3 * (sum(It[i, i] * C[0][i][i] for i in R4) - It[0, 0] * sum(C[c][0][c] for c in R4))
ok("X2", zero(Nt * at**3 * Scal - on(L0) - flow0.diff(t)), "here sqrt(-g) R - Lag is the divergence of LCC2's flow")

# X4: the metric's equations, with rest mass A and pushed charge B = sum m f, C1 = sum m, fields y nu kap mu
A, B, C1 = sp.symbols("A B C1", positive=True); y, nu, kp, mu = (F(n) for n in ("y", "nu", "kappa_", "mu")); w = 3 if MUT else 1
E1 = sp.expand(dL - w * lam * (dv * th0**2 + 2 * v0 * th0 * dth) - 2 * Lam * dv)
def eq(i, j):
    e = on(sp.diff(E1, H[i, j])) - sum(sp.diff(on(sp.diff(E1, K[c][i, j])), X[c]) for c in R4)
    m = on(sp.diff(dv, H[i, j])) * (y * nu + kp * mu) - (A * sp.diff(-H[0, 0] / (2 * Nt), H[i, j]) + (B * y + C1 * kp) * on(sp.diff(dn, H[i, j])))
    return e.doit() / (16 * sp.pi * G) + m
off = {y: 0, kp: 0}; k = 1 + sp.Rational(3, 2) * lam; rho = A / at**3; first = k * rate**2 - (8 * sp.pi * G * rho + Lam) / 3; second = k * rate.diff(t) / Nt + 4 * sp.pi * G * rho
q00 = eq(0, 0).subs(off); q11 = eq(1, 1).subs(off)
ok("X4", zero(q00 + first * 6 * at**3 / (2 * Nt * 16 * sp.pi * G)), "h_00: (1 + 3 lam/2) H^2 = (8 pi G rho + Lam)/3")
ok("X4", zero(q11 - (2 * second + 3 * first) * Nt * at / (16 * sp.pi * G)) and zero(eq(2, 2) - eq(1, 1)) and zero(eq(3, 3) - eq(1, 1)), "h_11, h_22, h_33: with the first, (1 + 3 lam/2) H'/N = -4 pi G rho")
ok("X4", all(zero(eq(i, j)) for i in R4 for j in R4 if i < j), "the six mixed parts ask for nothing")
L = Nt * at**3 * (y * nu + kp * mu) - (B * y + C1 * kp) * Nt
ok("X4", zero(L.diff(nu) - Nt * at**3 * y) and zero(L.diff(mu) - Nt * at**3 * kp) and zero(sp.solve(L.diff(y), nu)[0] - B / at**3) and zero(sp.solve(L.diff(kp), mu)[0] - C1 / at**3), "nu, mu: y = kap = 0; y, kap: nu = sum m f/a^3, mu = sum m/a^3")
ok("X5", zero(first.diff(t) - 2 * rate * Nt * second), "the second equation follows from the first where H is not 0")

# X6 and X7
l, Lp = sp.symbols("l Lp", positive=True); s = (8 * sp.pi * G * A / Lp) ** sp.Rational(1, 3) * sp.sinh(sp.Rational(3, 2) * sp.sqrt(Lp / (3 * (1 + 3 * l / 2))) * t) ** (sp.Rational(1, 2) if MUT else sp.Rational(2, 3))
val = {G: 0.7, A: 1.3, Lp: 0.9, l: 0.4, t: sp.Rational(11, 10)}; f6 = ((1 + 3 * l / 2) * (s.diff(t) / s) ** 2 - (8 * sp.pi * G * A / s**3 + Lp) / 3)
ok("X6", all(abs(sp.N(f6.subs({**val, t: q}))) < 1e-10 for q in (0.05, 0.6, 1.1, 4.0)), "the size solves the first equation at four times, lam = 0.4")
x = F("x"); V = sp.Symbol("V"); lag = sp.sqrt(Nt**2 - at**2 * V**2); ok("X7", zero(lag.diff(V).subs(V, x.diff(t)) + at**2 * x.diff(t) / sp.sqrt(Nt**2 - at**2 * x.diff(t)**2)), "what stays the same on a path is a^2 X'/sqrt(N^2 - a^2 X'^2)")
print("failed:", bad); sys.exit(bad > 0)
