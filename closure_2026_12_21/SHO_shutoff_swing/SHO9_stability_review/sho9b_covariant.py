"""SHO9b. Independent route: ordinary coordinates, clock tau=t+pi, metric potential Phi(t,x,z).
Order counting (c=1): Phi ~ e^2, pi ~ e, d_t ~ e  (velocities ~ e)."""
import sympy as sp

t, x, z, e = sp.symbols('t x z e')
X = (t, x, z)
P = sp.Function('Phi')(t, x, z)
q = sp.Function('pi')(t, x, z)


def at(expr, n):
    """coefficient of e^n of an expression regular at e=0"""
    return sp.simplify(expr.diff(e, n).subs(e, 0).doit() / sp.factorial(n))


# real time = t/e ; tau*e = t + e^2 pi  (overall rescaling of tau drops out of n)
gi = [-e**2 / (1 + 2 * e**2 * P), 1 / (1 - 2 * e**2 * P), 1 / (1 - 2 * e**2 * P)]
dt = [1 + e**2 * q.diff(t), e**2 * q.diff(x), e**2 * q.diff(z)]
XX = 1 / (1 + 2 * e**2 * P) * dt[0]**2 - gi[1] * e**2 * (q.diff(x)**2 + q.diff(z)**2)   # = -(dtau)^2/e^2
lnN = -sp.log(XX) / 2
Xi = P - q.diff(t) + (q.diff(x)**2 + q.diff(z)**2) / 2
c2 = at(lnN, 2)
print("[1] ln N at leading order equals Xi = Phi - pidot + (grad pi)^2/2:", sp.simplify(c2 - Xi) == 0)
assert at(lnN, 1) == 0 and sp.simplify(c2 - Xi) == 0
# a_m = d_m ln N + n_m n^l d_l ln N ; to leading order use ln N = e^2 Xi
n_ = [-dt[0] / (e * sp.sqrt(XX)), -e * q.diff(x) / sp.sqrt(XX), -e * q.diff(z) / sp.sqrt(XX)]
Dn = sum(gi[i] * n_[i] * (e**2 * Xi).diff(X[i]) for i in range(3))
Yv = sum(gi[i] * ((e**2 * Xi).diff(X[i]) + n_[i] * Dn)**2 for i in (1, 2)) \
    - ((e**2 * Xi).diff(t) * e - dt[0] / sp.sqrt(XX) * Dn)**2 / (1 + 2 * e**2 * P)
Yl = at(sp.together(Yv / e**4), 0)
d = sp.simplify(sp.expand(Yl - (Xi.diff(x)**2 + Xi.diff(z)**2)))
print("    Y at leading order = |grad Xi|^2, difference:", d)
assert d == 0
print("""[2] Second order about a static potential (g = grad Phi0), 1/(16 pi G) dropped:
    Xi1 = dPhi - pidot,  Xi2 = (grad pi)^2/2
    -2J -> -2[J'|grad Xi1|^2 + 2J''(g.grad Xi1)^2] - 4J' g.grad Xi2
         = A_ij d_i Xi1 d_j Xi1 + 2 div(J' g)(grad pi)^2     (by parts)
    div(J' g) = -div[(1-mu) g] = -4 pi G rho_ph   (rho_ph = density that would source the extra pull)
    slicing terms: -(beta+lambda)(lap pi)^2 ;  metric: -2 (grad dPhi)^2""")
k, bl, A, S, ph, pd, pi, sm = sp.symbols('k bl A S phi pidot pi s')
be, la, a = sp.symbols('beta lambda alpha')
L = -2 * k**2 * ph**2 + A * k**2 * (ph - pd)**2 - 2 * S * k**2 * pi**2 - bl * k**4 * pi**2
f = sp.solve(sp.diff(L, ph), ph)[0]
Lr = sp.expand(L.subs(ph, f))
K = sp.factor(Lr.coeff(pd, 2))
V = sp.factor(-Lr.coeff(pi, 2))
w2 = sp.factor(V / K)
print("[3] dPhi solved:", sp.factor(f), "; kinetic K =", K, "; omega^2 =", w2, " (S = 4 pi G rho_ph, bl = beta+lambda)")
pub = (a - 2) * (be + la) / (a * (be - 1) * (2 + be + 3 * la))
lead1 = pub.subs({be: sm * be, la: sm * la}).diff(sm).subs(sm, 0)
assert sp.simplify(lead1 - (w2.subs({S: 0, A: a}) / k**2).subs(bl, be + la)) == 0
print("[4] LIMIT S=0, A=alpha: published speed recovered to first order in beta, lambda: True")
print("[5] beta+lambda=0: omega^2 = 4 pi G rho_ph (2-A)/A. S is the same in all directions, A(theta) is not:")
print("    if p'<0<p, A changes sign with angle, so for either sign of rho_ph some directions have omega^2<0,")
print("    and |omega^2| grows without limit near A=0.")
r, sx, GM, a0, Pp = sp.symbols('r s GM a0 P', positive=True)
xg = GM / (a0 * r**2)
p = Pp * xg**(-sx)
fourpiGrho = sp.simplify(a0 * sp.diff(r**2 * p, r) / r**2)
Apar = -2 * sx * p / xg
om = sp.factor(sp.simplify(sp.powsimp(2 * fourpiGrho / Apar) * r**3 / GM))
print("[6] outside a mass, p~x^-s, radial waves, |A|<<1: omega^2/(GM/r^3) =", om)
print("    growth = sqrt(2(1+s)/s) x orbital angular rate, whatever the size of p")
Om, kap, rT, rm, cc, wm = sp.symbols('Omega kappa rho_T rho_m c w_m', positive=True)
det = sp.expand((kap * Om + rT) * (Om - wm) + cc**2 * rm * Om)
print("[7] coupled to stable matter of own frequency^2 w_m, clock kinetic term -kappa<0: polynomial",
      sp.collect(det, Om), "= 0")
assert det.subs(Om, 0) == -rT * wm
print("    negative at Omega=0, positive at both ends: one root Omega=omega^2<0, so matter does not stop it (rho_ph>0)")
