"""SHO18: independent sympy check of the formulas certified in SHO18.lean. Exit 0 only if every check passes and every
mutation is rejected. Nothing here is used by the Lean file."""
import sys
import sympy as sp
from sympy.calculus.euler import euler_equations

bad = 0


def check(name, ok):
    global bad
    ok = bool(ok)
    bad += (not ok)
    print(("PASS " if ok else "FAIL ") + name, flush=True)


def mutant(name, ok):
    """a wrong formula: must NOT hold"""
    check("mutation rejected: " + name, not ok)


def zero(q):
    return sp.simplify(sp.expand(q)) == 0


t, e = sp.symbols('t epsilon', real=True)
x = sp.symbols('x1:4', real=True)
R3 = range(3)
b, l, k = sp.symbols('beta lambda k', real=True)


def christoffel(h):
    hi = h.inv()
    return [[[sum(hi[i, m] * (h[m, j].diff(x[n]) + h[m, n].diff(x[j]) - h[j, n].diff(x[m])) for m in R3) / 2
              for n in R3] for j in R3] for i in R3]


def ricci_scalar(h):
    hi, G = h.inv(), christoffel(h)
    return sum(hi[j, m] * sum(G[i][j][m].diff(x[i]) - G[i][j][i].diff(x[m])
                              + sum(G[i][i][n] * G[n][j][m] - G[i][m][n] * G[n][j][i] for n in R3) for i in R3)
               for j in R3 for m in R3)


# 1. curvature from the metric
Ps, Ph = sp.Function('Psi')(*x), sp.Function('Phi')(*x)
h = sp.exp(-2 * Ps) * sp.eye(3)
lap = sum(Ps.diff(q, 2) for q in x)
g2 = sum(Ps.diff(q)**2 for q in x)
gg = sum(Ps.diff(q) * Ph.diff(q) for q in x)
Rs = sp.expand(sp.simplify(ricci_scalar(h)))
check("curvature: R3 = exp(2 Psi)(4 lap Psi - 2 |grad Psi|^2)", zero(Rs - sp.exp(2 * Ps) * (4 * lap - 2 * g2)))
mutant("curvature with +2 |grad Psi|^2", zero(Rs - sp.exp(2 * Ps) * (4 * lap + 2 * g2)))
check("sqrt_det: det h = exp(-3 Psi)^2", zero(h.det() - sp.exp(-6 * Ps)))
div = sum((4 * sp.exp(Ph - Ps) * Ps.diff(q)).diff(q) for q in x)
check("curvature_term: N sqrt(h) R3 = divergence + exp(Phi-Psi)(2|dPsi|^2 - 4 dPhi.dPsi)",
      zero(sp.exp(Ph - 3 * Ps) * Rs - div - sp.exp(Ph - Ps) * (2 * g2 - 4 * gg)))

# 2. static action and its Euler-Lagrange equations (two test functions J)
ph, ps, rho = [sp.Function(n)(*x[:2]) for n in ('phi', 'psi', 'rho')]
GN = sp.Symbol('G')
y = sp.Symbol('y')
for nm, J in (("Y^2+3Y", y**2 + 3 * y), ("log(1+Y)", sp.log(1 + y))):
    q2 = x[:2]
    Y = sum(ph.diff(q)**2 for q in q2)
    Jp = J.diff(y).subs(y, Y)
    L = 2 * sum(ps.diff(q)**2 for q in q2) - 4 * sum(ph.diff(q) * ps.diff(q) for q in q2) - 2 * J.subs(y, Y) \
        - 16 * sp.pi * GN * rho * ph
    E1, E2 = [q.lhs for q in euler_equations(L, [ph, ps], list(q2))]
    lawdiv = sum(((1 + Jp) * ph.diff(q)).diff(q) for q in q2)
    dlap = sum(ph.diff(q, 2) - ps.diff(q, 2) for q in q2)
    check("static_law, J = " + nm,
          zero(E2 - 4 * dlap) and zero(E1 - 4 * (lawdiv - dlap) + 16 * sp.pi * GN * rho))
Yp, a0 = sp.symbols('Y a0', positive=True)
Jad = -2 * a0**2 * (sp.sqrt(Yp) / a0 - sp.log(1 + sp.sqrt(Yp) / a0))
check("adopted J: 1 + J' = x/(1+x)", zero(1 + Jad.diff(Yp) - (sp.sqrt(Yp) / a0) / (1 + sp.sqrt(Yp) / a0)))

# 3. Hessian of J(|a + t u|^2)
a = sp.symbols('a1:4', real=True)
u = sp.symbols('u1:4', real=True)
A2, U2, AU = sum(q * q for q in a), sum(q * q for q in u), sum(p * q for p, q in zip(a, u))
for nm, J in (("Y^3", y**3), ("exp(-Y)", sp.exp(-y))):
    d2 = J.subs(y, sum((p + t * q)**2 for p, q in zip(a, u))).diff(t, 2).subs(t, 0)
    check("radial_second, J = " + nm,
          zero(d2 - 2 * J.diff(y).subs(y, A2) * U2 - 4 * J.diff(y, 2).subs(y, A2) * AU**2))
X, C = sp.symbols('X C', positive=True)
f = sp.Function('f')


def Aang(P, Dp, xx, c):
    return 2 * (P / xx * (1 - c) + Dp * c)


pf = X * (1 - f(X))
j2f = f(X).diff(X) / (2 * a0**2 * X)     # J'' from J'(Y) = f(sqrt(Y)/a0) - 1
check("A(theta): -2(J' + 2 J'' Y cos^2) = 2[(p/x) sin^2 + p' cos^2]",
      zero(-2 * ((f(X) - 1) + 2 * j2f * (a0 * X)**2 * C) - Aang(pf, pf.diff(X), X, C)))

# 4. the wave, straight from the metric, at rational values; J given by its Taylor coefficients at the background
J0, J1, J2 = sp.Rational(3, 7), sp.Rational(-2, 5), sp.Rational(5, 11)
g = [sp.Rational(1, 2), sp.Rational(-2, 3), sp.Rational(1, 5)]
n = [sp.Rational(2, 7), sp.Rational(3, 7), sp.Rational(6, 7)]
zz, v, ff, cc = sp.Rational(3, 4), sp.Rational(-5, 6), sp.Rational(7, 5), sp.Rational(2, 9)
G2 = sum(q * q for q in g)
gn = sum(p * q for p, q in zip(g, n))
cs, sn = sp.symbols('c s', real=True)
al = sp.Symbol('alpha', real=True)


def dl(i, j):
    return 1 if i == j else 0


def second_order(kk):
    """second derivative in epsilon, at the origin, of the density built from the metric, minus the divergence"""
    phase = kk * sum(p * q for p, q in zip(n, x)) + al
    base = sum(p * q for p, q in zip(g, x)) + x[0] * x[1] / 3 - x[2]**2 / 7   # not only a uniform field
    Phi = base + e * ff * sp.cos(phase)
    Psi = base + e * (zz + kk * v * t) * sp.cos(phase)
    S = [e * (cc / kk * sp.cos(phase)).diff(q) for q in x]

    def at(q):
        return q.subs(t, 0).subs({x[0]: 0, x[1]: 0, x[2]: 0})
    Gam = christoffel(sp.exp(-2 * Psi) * sp.eye(3))
    K = [[at((sp.exp(-2 * Psi) * dl(i, j)).diff(t) - S[j].diff(x[i]) - S[i].diff(x[j])
             + 2 * sum(Gam[m][i][j] * S[m] for m in R3)) / (2 * at(sp.exp(Phi))) for j in R3] for i in R3]
    P0, F0 = at(Psi), at(Phi)
    KK = sp.exp(4 * P0) * sum(K[i][j]**2 for i in R3 for j in R3)
    tr = sp.exp(2 * P0) * sum(K[i][i] for i in R3)
    dPhi, dPsi = [at(Phi.diff(q)) for q in x], [at(Psi.diff(q)) for q in x]
    dY = sp.exp(2 * P0) * sum(q * q for q in dPhi) - G2
    Lred = sp.exp(F0 - 3 * P0) * ((1 - b) * KK - (1 + l) * tr**2) \
        + sp.exp(F0 - P0) * (2 * sum(q * q for q in dPsi) - 4 * sum(p * q for p, q in zip(dPhi, dPsi))) \
        - 2 * sp.exp(F0 - 3 * P0) * (J0 + J1 * dY + J2 * dY**2 / 2)
    return Lred.diff(e, 2).subs(e, 0)


def D2(kk):
    zd, bb = kk * v, cc / kk

    def q(i, j):
        return dl(i, j) * zd * cs - bb * kk**2 * cs * n[i] * n[j] \
            - bb * kk * sn * (n[i] * g[j] + n[j] * g[i] - dl(i, j) * gn)
    y1 = 2 * zz * cs * G2 - 2 * ff * kk * sn * gn
    y2 = (2 * zz * cs)**2 * G2 + 4 * zz * cs * (-2 * ff * kk * sn * gn) + 2 * ff**2 * kk**2 * sn**2
    return 2 * ((1 - b) * sum(q(i, j)**2 for i in R3 for j in R3) - (1 + l) * sum(q(i, i) for i in R3)**2) \
        + ((ff - zz) * cs)**2 * (-2 * G2) + 2 * (ff - zz) * cs * 4 * ff * kk * sn * gn \
        + 2 * (2 * zz**2 - 4 * ff * zz) * kk**2 * sn**2 \
        - 2 * (((ff - 3 * zz) * cs)**2 * J0 + 2 * (ff - 3 * zz) * cs * J1 * y1 + J2 * y1**2 + J1 * y2)


for kk in (sp.Integer(1), sp.Rational(7, 2)):
    d = second_order(kk) - D2(kk).subs({cs: sp.cos(al), sn: sp.sin(al)})
    check("wave_second_order from the metric, k = %s" % kk, zero(d))


def Lsw(A, z, v, f, c):
    return (1 - b) * (3 * v**2 - 2 * v * c + c**2) - (1 + l) * (3 * v - c)**2 + 2 * z**2 - 4 * f * z + A * f**2


Ad = -2 * (J1 + 2 * J2 * gn**2)
avg = sp.integrate(sp.expand(D2(k).subs({cs: sp.cos(al), sn: sp.sin(al)})), (al, 0, 2 * sp.pi)) / (2 * sp.pi)
lim = sp.limit(sp.expand(sp.simplify(avg) / k**2), k, sp.oo)
check("D2_limit: phase average / k^2 -> Lsw", zero(lim - Lsw(Ad, zz, v, ff, cc)))
mutant("same limit with the shift doubled", zero(lim - Lsw(Ad, zz, v, ff, 2 * cc)))

# 5. elimination and mode equation
A, zs, vs, fs, c_ = sp.symbols('A z v f c', real=True)
Z = 2 * (1 - b) * (2 + b + 3 * l) / (b + l)
Gc = 2 * (2 - A) / A


def squares(G):
    return Z * vs**2 - G * zs**2 - (b + l) * (c_ - (2 + b + 3 * l) / (b + l) * vs)**2 + A * (fs - 2 * zs / A)**2


check("complete_squares", sp.simplify(Lsw(A, zs, vs, fs, c_) - squares(Gc)) == 0)
mutant("gradient coefficient 2(2+A)/A", sp.simplify(Lsw(A, zs, vs, fs, c_) - squares(2 * (2 + A) / A)) == 0)
zt, ft, bt = [sp.Function(q)(t) for q in 'zfb']
M = k**2 * Lsw(A, zt, zt.diff(t) / k, ft, k * bt)
Ez = sp.diff(M, zt) - sp.diff(M, zt.diff(t)).diff(t)
sol = {ft: 2 * zt / A, bt: (2 + b + 3 * l) * zt.diff(t) / ((b + l) * k**2)}
check("mode_equation: lapse and shift equations",
      sp.simplify(sp.diff(M, ft).subs(sol)) == 0 and sp.simplify(sp.diff(M, bt).subs(sol)) == 0)
check("mode_equation: Z z'' = -G k^2 z", sp.simplify(Ez.subs(sol).doit() + 2 * (Z * zt.diff(t, 2) + Gc * k**2 * zt)) == 0)
pub = (A - 2) * (b + l) / (A * (b - 1) * (2 + b + 3 * l))
check("G/Z equals the published squared speed quoted in SHO9 (alpha = A)", sp.simplify(Gc / Z - pub) == 0)

# 6. laws
pa = X / (1 + X)
check("adopted law: A = 2(1 + x(1-C))/(1+x)^2",
      sp.simplify(Aang(pa, pa.diff(X), X, C) - 2 * (1 + X * (1 - C)) / (1 + X)**2) == 0)
s = sp.Symbol('s', positive=True)
xr = s**2 / (1 - sp.exp(-s))
pk = s**2 / (sp.exp(s) - 1)
check("kernel pull p = s^2/(e^s - 1) at x = s^2/(1 - e^-s)", sp.simplify(xr * sp.exp(-s) - pk) == 0)
sm = sp.nsolve(pk.diff(s), 1.6)
print("     kernel pull peaks at s = %.4f, x = %.3f, p = %.4f" % tuple(float(q.subs(s, sm)) for q in (s, xr, pk)))
r = [float(xr.subs(s, q)) for q in (2, 4)]
w = [float(pk.subs(s, q)) for q in (2, 4)]
print("     x(2) = %.3f, x(4) = %.3f, p there = %.4f, %.4f" % (r[0], r[1], w[0], w[1]))
check("kernel_falls: pull lower at the second point, both positive", w[0] > w[1] > 0)


def ratios(P, Dp, sign):
    vals = [Aang(sp.Integer(P), Dp, 50, sp.Rational(i, 201)) for i in range(202)]
    return [float(Gc.subs(A, q)) / sign for q in vals if q != 0]


D_ = sp.Rational(-1, 20)
check("p > 0 > p': G/Z < 0 at some angle for either sign of Z", all(min(ratios(1, D_, sg)) < 0 for sg in (1, -1)))
check("exception: p < 0, p' < 0, Z < 0: G/Z > 0 at every angle", min(ratios(-1, D_, -1)) > 0)
print("exit", 1 if bad else 0)
sys.exit(1 if bad else 0)
