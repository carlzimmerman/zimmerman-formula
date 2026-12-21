"""SHO9a. Clock-slicing (unitary) gauge.
L = N sqrt(h)[(1-b)KijKij-(1+lam)K^2+R3-2J(a_i a^i)], a_i = d_i ln N, c=1.
Overall factor 1/(16 pi G) dropped; matter term -16 pi G rho phi."""
import sympy as sp
from sympy.calculus.euler import euler_equations

x, y, z, eps = sp.symbols('x y z eps')
b, lam, k, th = sp.symbols('beta lambda k theta', real=True)
X = (x, y, z)


def ricci_scalar(h, X):
    n = len(X)
    hi = h.inv()
    G = [[[sum(hi[i, l] * (h[l, j].diff(X[m]) + h[l, m].diff(X[j]) - h[j, m].diff(X[l])) for l in range(n)) / 2
           for m in range(n)] for j in range(n)] for i in range(n)]

    def Ric(j, m):
        return sum(G[i][j][m].diff(X[i]) - G[i][j][i].diff(X[m])
                   + sum(G[i][i][l] * G[l][j][m] - G[i][m][l] * G[l][j][i] for l in range(n)) for i in range(n))
    return sum(hi[j, m] * Ric(j, m) for j in range(n) for m in range(n))


psi = sp.Function('psi')(x, z)
phi = sp.Function('phi')(x, z)
R = sp.simplify(ricci_scalar(sp.exp(-2 * eps * psi) * sp.eye(3), X))
L = sp.simplify(sp.exp(eps * phi - 3 * eps * psi) * R)
L2 = sp.expand(L.diff(eps, 2).subs(eps, 0).doit() / 2)
grad = lambda f, g: sum(f.diff(q) * g.diff(q) for q in (x, z))
claim = 2 * grad(psi, psi) - 4 * grad(phi, psi)
EL = [sp.simplify(e.lhs) for e in euler_equations(L2 - claim, [psi, phi], [x, z])]
print("[1] N sqrt(h) R3 at second order = 2(dpsi)^2 - 4 dphi.dpsi up to a total derivative; Euler-Lagrange difference:", EL)
assert all(e == 0 for e in EL)
print("    psi equation: psi=phi. Then L_static=-2(dphi)^2-2J((dphi)^2)-16 pi G rho phi")
print("    vary phi: div[(1+J'(Y)) grad phi]=4 pi G rho  =>  mu = 1 + J'(Y)")

gx, px, pz = sp.symbols('g p_x p_z', real=True)
Y = sp.Symbol('Y', positive=True)
for test in (lambda u: u**sp.Rational(3, 2), lambda u: sp.log(1 + u), lambda u: u**2 + 3 * u):
    s = test((gx + eps * pz)**2 + eps**2 * px**2).diff(eps, 2).subs(eps, 0) / 2
    Jp = sp.diff(test(Y), Y).subs(Y, gx**2)
    Jpp = sp.diff(test(Y), Y, 2).subs(Y, gx**2)
    assert sp.simplify((s - (Jp * (px**2 + pz**2) + 2 * Jpp * gx**2 * pz**2)).subs(gx, sp.Rational(7, 3))) == 0
print("[2] J at second order = J'|dphi|^2 + 2 J'' (g.dphi)^2  (checked on 3 test functions)")

xx = sp.Symbol('x', positive=True)
mu = sp.Function('mu')(xx)
p = xx * (1 - mu)
Jp = mu - 1
Jpp = sp.diff(Jp, xx) / (2 * xx)
A = -2 * (Jp + 2 * Jpp * xx**2 * sp.cos(th)**2)
Ac = 2 * (p / xx * sp.sin(th)**2 + p.diff(xx) * sp.cos(th)**2)
assert sp.simplify(sp.expand((A - Ac).subs(sp.sin(th)**2, 1 - sp.cos(th)**2))) == 0
m2 = 2 * (mu * sp.sin(th)**2 + (xx * mu).diff(xx) * sp.cos(th)**2)
assert sp.simplify(sp.expand((2 - A - m2).subs(sp.sin(th)**2, 1 - sp.cos(th)**2))) == 0
print("    A(theta) = 2[(p/x) sin^2 + p'(x) cos^2]: True ;  2-A = 2[mu sin^2 + (x mu)' cos^2]: True")

pd, W, ps, ph, As, al = sp.symbols('psidot W psi phi A alpha')
Lk = (1 - b) * (3 * pd**2 + 2 * pd * W + W**2) - (1 + lam) * (3 * pd + W)**2
Ws = sp.solve(sp.diff(Lk, W), W)[0]
Kin = sp.factor(Lk.subs(W, Ws))
print("[3] shift solved: lapB =", sp.factor(Ws), "; kinetic coefficient Z =", sp.factor(Kin / pd**2))
V = 2 * ps**2 - 4 * ph * ps + As * ph**2
phs = sp.solve(sp.diff(V, ph), ph)[0]
Vs = sp.factor(V.subs(ph, phs) / ps**2)
print("    lapse solved: phi =", phs, "; gradient part of L = (", Vs, ") k^2 psi^2")
cs2 = sp.factor(-Vs * pd**2 / Kin)
pub = (al - 2) * (b + lam) / (al * (b - 1) * (2 + b + 3 * lam))
print("    c_s^2(theta) =", cs2)
assert sp.simplify(cs2.subs(As, al) - pub) == 0
print("[4] LIMIT J=-(alpha/2)Y: A=alpha at every angle, mu=1-alpha/2; c_s^2 equals the published")
print("    (alpha-2)(beta+lambda)/(alpha(beta-1)(2+beta+3 lambda)): True. With beta<1, Z>0: c_s^2>0 iff 0<alpha<2")
print("    vector part: shift F_i only, no time derivative, no mode; tensor: c_T^2=1/(1-beta).")
print("    The background enters the k^2 terms only through A(theta) phi^2, so the three sectors do not mix at leading order.")
print("[5] If p/x and p' have opposite signs, A(theta) crosses zero. L = Z psidot^2 - (4/A-2) k^2 psi^2, omega^2=(4/A-2)k^2/Z:")
print("    Z>0: omega^2 -> -infinity as A->0-. Z<0: omega^2 -> -infinity as A->0+. Either sign of beta+lambda is unstable.")
