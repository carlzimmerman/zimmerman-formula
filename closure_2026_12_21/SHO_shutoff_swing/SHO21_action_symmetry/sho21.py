"""SHO21: check of SHO20, classification checks, families and conditions. Units a0 = 1. kappa = 1/2 is FITTED.
python3 sho21.py        : all checks, exit 0
python3 sho21.py MUTATE : the no-corner condition loses a factor 2; must fail"""
import sys
import sympy as sp
from mpmath import mp, mpf, sqrt, log, exp, pi, quad, diff, nstr, inf
mp.dps = 30; MUT = "MUTATE" in sys.argv; bad = 0
AL = sqrt(mpf("0.6847"))               # alt = canonical * this
def chk(name, ok):
    global bad; bad += (not ok); print("PASS" if ok else "FAIL", name)
def kap(V): return sqrt(8*pi/V)
def show(tag, V): print(f"   {tag}: V {nstr(V, 7)}  kappa canonical {nstr(kap(V), 6)}  alt {nstr(AL*kap(V), 6)}")
def bis(f, lo, hi):                     # f(lo) and f(hi) of opposite sign; geometric bisection
    lo, hi = mpf(lo), mpf(hi); a = f(lo) > 0
    if a == (f(hi) > 0): return None
    for _ in range(110):
        m = sqrt(lo*hi); lo, hi = (m, hi) if (f(m) > 0) == a else (lo, m)
    return lo

print("== 1. SHO20 checked. Adopted law, X = total pull at the self-dual point")
# y = X^2/(1+X), p = X/(1+X), dp/dy = 1/(X(X+2)), I(y) = Int_0^y t p'(t) dt in closed form
yX = lambda X: X*X/(1 + X); pX = lambda X: X/(1 + X); dpX = lambda X: 1/(X*(X + 2))
I = lambda X: log(1 + X) + 2/(1 + X) - 1/(2*(1 + X)**2) - mpf(3)/2
Xy = lambda y: (y + sqrt(y*y + 4*y))/2
x0 = mpf("1.7"); p_of_y = lambda y: Xy(y) - y
chk("closed form of Int y p' dy", abs(quad(lambda t: t*diff(p_of_y, t), [0, .01, .3, yX(x0)]) - I(x0)) < 1e-9)
F = 1 if MUT else 2                     # s L'(s) = L(s), L' = 2 s (1 + p'), L = 2 s^2 + 2 I
corner = lambda X: F*yX(X)**2*(1 + dpX(X)) - 2*yX(X)**2 - 2*I(X)
X1 = bis(corner, "1.5", 50) if not MUT else bis(corner, "1e-6", 50)
if X1 is None: X1 = mpf(1)
s1 = yX(X1); print("   X", nstr(X1, 10), " s", nstr(s1, 10)); show("N1", s1**2)
chk("N1 kappa = 2.804", abs(kap(s1**2) - mpf("2.804056")) < 1e-5)
kern = lambda y: y/(exp(sqrt(y)) - 1); dk = lambda y: 1/(exp(sqrt(y)) - 1) - sqrt(y)*exp(sqrt(y))/(2*(exp(sqrt(y)) - 1)**2)
Ik = lambda y: y*kern(y) - quad(lambda r: 2*r*kern(r*r), [mpf(10)**-20, sqrt(y)])
sk = bis(lambda s: F*s*s*(1 + dk(s)) - 2*s*s - 2*Ik(s), "0.05", "2.5") or mpf(1)
show("N1b", sk**2); chk("N1b kappa = 6.096", abs(kap(sk**2) - mpf("6.095634")) < 1e-5)
def Ly(t, s): b = s*s; return b, (lambda z: t*b + z*z + 2*I(Xy(z))), (lambda z: 2*z*(1 + dpX(Xy(z))))
def dp_above(t, s):                    # slope of the pull above s, weight m(u) = (u^2+t)/(1+t u^2)
    b, L, dL = Ly(t, s); m = lambda u: (u*u + t)/(1 + t*u*u); dm = lambda u: 2*u*(1 - t*t)/(1 + t*u*u)**2
    return lambda y: ((2*y/b*m(y/s) + y*y/b*dm(y/s)/s)*L(b/y) - m(y/s)*dL(b/y))/(2*y) - 1
def level(t, s):
    d = dp_above(t, s); return p_of_y(s) + quad(lambda w: d(s/w**2)*2*s/w**3, [mpf(10)**-6, .01, .1, .5, 1])
lev = level(mpf(1), s1); print("   level: integral", nstr(lev, 8), " closed form 2X/(X+2)", nstr(2*X1/(X1 + 2), 8), " (SHO20 printed 1.10969, cut at y = 1e5)")
chk("level = 2X/(X+2) = 1.1116", abs(lev - 2*X1/(X1 + 2)) < 1e-5 and abs(lev - mpf("1.11157")) < 1e-4)
d1 = dp_above(mpf(1), s1)
chk("pull rises above s at 400 points up to 1e8 s", all(d1(s1*mpf(10)**(mpf(8)*k/400)) > 0 for k in range(1, 401)))
chk("p' above s = (2 I - z^2 p')/b at z = b/y", abs(d1(mpf(7)) - (lambda z: (2*I(Xy(z)) - z*z*dpX(Xy(z)))/s1**2)(s1**2/7)) < 1e-15)

print("== 2. Classification checks (sympy)")
g = sp.symbols("g1:4"); r = sp.sqrt(sum(q*q for q in g))
Q = sum((i + 2)*g[i]**3*g[(i + 1) % 3] for i in range(3)) + sp.exp(g[0]*g[1])*g[2]; W = (1 + r**2)**2 + g[0]*g[1]**4*g[2]
E = sp.LeviCivita
def inc(i, j): return sum(E(i, k, l)*E(j, m, n)*sp.diff(Q*sp.diff(W, g[l], g[n]), g[k], g[m]) for k in range(3) for l in range(3) for m in range(3) for n in range(3) if E(i, k, l)*E(j, m, n) != 0)
def mix(i, j): return sum(E(i, k, l)*E(j, m, n)*sp.diff(Q, g[k], g[m])*sp.diff(W, g[l], g[n]) for k in range(3) for l in range(3) for m in range(3) for n in range(3) if E(i, k, l)*E(j, m, n) != 0)
pt = {g[0]: sp.Rational(3, 7), g[1]: sp.Rational(-2, 5), g[2]: sp.Rational(5, 3)}
chk("double curl of Q Hess W contains only Hess Q x Hess W (three entries)", all(abs(sp.N((inc(i, j) - mix(i, j)).subs(pt), 30)) < 1e-20 for i, j in ((0, 0), (0, 1), (1, 2))))
a = sp.symbols("a11 a12 a13 a22 a23 a33"); A = sp.Matrix([[a[0], a[1], a[2]], [a[1], a[3], a[4]], [a[2], a[4], a[5]]])
u, v = sp.symbols("u v", positive=True); B = sp.diag(u, v, v); T = (A + B).adjugate() - A.adjugate() - B.adjugate()
chk("three dimensions: mixed cofactor zero forces Hess Q = 0", sp.solve(list(T), a, dict=True) == [{k: 0 for k in a}])
A2 = A[:2, :2]; B2 = sp.diag(u, v); T2 = sp.expand((A2 + B2).det() - A2.det() - B2.det())
chk("two dimensions: one condition for three unknowns, contact symmetries remain", len(sp.solve(T2, a[0])) == 1)
# A4: spherical metric n(U)^2 dU^2 + q(U)^2 dOmega
U, th, ph = sp.symbols("U theta phi"); n, q = sp.Function("n")(U), sp.Function("q")(U); X = (U, th, ph)
G = sp.diag(n**2, q**2, q**2*sp.sin(th)**2); Gi = G.inv()
Ga = [[[sum(Gi[i, l]*(sp.diff(G[l, j], X[k]) + sp.diff(G[l, k], X[j]) - sp.diff(G[j, k], X[l])) for l in range(3))/2 for k in range(3)] for j in range(3)] for i in range(3)]
Ric = lambda j, k: sum(sp.diff(Ga[i][j][k], X[i]) - sp.diff(Ga[i][j][i], X[k]) + sum(Ga[i][i][l]*Ga[l][j][k] - Ga[i][k][l]*Ga[l][j][i] for l in range(3)) for i in range(3))
R = sum(Gi[i, i]*Ric(i, i) for i in range(3)); dq = sp.diff(q, U)
chk("sqrt(gamma) R = 2n + 2 q'^2/n - (4 q q'/n)'", sp.simplify(n*q**2*R - (2*n + 2*dq**2/n - sp.diff(4*q*dq/n, U))) == 0)
c = sp.symbols("c", positive=True); Om = sp.Function("Omega")(U)
extra = sp.expand(sp.diff(Om*q, U)**2/(c*n) - c*dq**2/n)
sol = sp.solve([sp.diff(extra, dq, 2).subs(dq, 0).simplify()], Om)
chk("keeping n fixes n -> c n; keeping q'^2/n then forces Omega = c, a constant", c in [z[0] if isinstance(z, tuple) else z for z in sol])
cube = lambda V, UU, gg: exp(-2*UU)*(V + (exp(UU)*gg)**2 + mpf(2)/3*(exp(UU)*gg)**3)
print("   exchange U -> -U at U = 0.5, g = 0.3, ratio of the potential term:", "x^2 only 1;", "with x^3", nstr(cube(0, -mpf("0.5"), mpf("0.3"))/cube(0, mpf("0.5"), mpf("0.3")), 5), "; with V = 100", nstr(cube(100, -mpf("0.5"), mpf("0.3"))/cube(100, mpf("0.5"), mpf("0.3")), 5))

print("== 3. Round 2")
print("B1: F = -T sqrt(1 - f^2/l^2): V = -T < 0 for y = F'/2 > 0. WRONG-SIGN. F = +T sqrt(1 + f^2/l^2): V = T, y <= T/(2l), pull f without level")
What = lambda x: x*x - 2*(x - log(1 + x)); show("B2 at the largest allowed q = 0.1", What(mpf("0.1")))
qw = bis(lambda z: What(z) - 8*pi/mpf("0.71")**2, 1, 100); print("   the window would need q >", nstr(qw, 5), "a0: no law below that pull")
chk("B2 misses the window on both footings", AL*kap(What(mpf("0.1"))) > mpf("0.71"))
def rootB3(t): return bis(lambda X: yX(X)**2*dpX(X)*(1 + t) - F*I(X), "1e-6", "1e14")
print("B3: t, s, V, kappa canonical, alt, smallest slope up to 1e6 s, level"); res = []
for t in map(mpf, ("0.34", "0.4", "0.6", "0.8", "1", "1.2", "1.5", "2", "3", "5")):
    s = yX(rootB3(t)); V = t*s*s; d = dp_above(t, s); mn = min(d(s*mpf(10)**(mpf(6)*k/60)) for k in range(1, 61)); l = level(t, s); res.append((V, mn, l))
    print("  ", *(nstr(z, 5) for z in (t, s, V, kap(V), AL*kap(V), mn, l)))
chk("B3: V runs through the whole window range, so nothing is selected", res[0][0] < 1 and res[-1][0] > 114 and all(res[i][0] < res[i + 1][0] for i in range(len(res) - 1)))
chk("B3: pull rises and level finite in every case", all(z[1] > 0 and 0 < z[2] < 2 for z in res))
W0 = What
def rootB4(a): return bis(lambda s: 4*s**3/(1 + s)*(1 + a) - (3 + a)*(a*s*s + W0(s)), "1e-8", "1e12")
def pullB4(a, s):
    b = s*s; m = lambda u: (u + a)/(1 + a*u); dm = lambda u: (1 - a*a)/(1 + a*u)**2
    return lambda x: x - ((2*x/b*m(x/s) + x*x/b*dm(x/s)/s)*(a*b + W0(b/x)) - m(x/s)*2*(b/x)**2/(1 + b/x))/2
print("B4: a, s, V, kappa canonical, alt, rising?, level"); r4 = []
for a_ in map(mpf, ("0.05", "0.2", "0.4", "0.6", "0.7", "0.8", "0.9", "0.95")):
    s = rootB4(a_); V = a_*s*s; P = pullB4(a_, s); vals = [P(s*mpf(10)**(mpf(5)*k/100)) for k in range(101)]; ris = all(vals[i] <= vals[i + 1] + mpf(10)**-20 for i in range(100)); l = (1/a_ - a_)*s/2; r4.append((a_, V, ris, l))
    print("  ", *(nstr(z, 5) for z in (a_, s, V, kap(V), AL*kap(V))), ris, nstr(l, 5))
chk("B4: level formula (1/a - a)s/2", abs(pullB4(mpf("0.4"), rootB4(mpf("0.4")))(mpf(10)**7) - r4[2][3]) < 1e-5)
chk("B4: V covers the window range, but the pull falls there", any(V > 50 and not ri for _, V, ri, _ in r4) and all(V < 50 for _, V, ri, _ in r4 if ri))

print("== 4. Round 3")
t1 = bis(lambda t: level(t, yX(rootB3(t))) - 1, "0.6", "1"); V1 = t1*yX(rootB3(t1))**2 if t1 else mpf(1); print("C1: t", nstr(t1, 6) if t1 else None); show("C1", V1)
top = max((1/z - z)*rootB4(z)/2 for z in [mpf(k)/100 for k in range(5, 100)]); print("C2: largest level in B4", nstr(top, 5), "below 1: no solution"); chk("C2 has no solution", top < 1)
def third(t):
    X = rootB3(t); s = yX(X); L = Ly(t, s)[1]
    return diff(lambda w: log(L(s*exp(w))), 0, 3) - diff(lambda w: log((exp(2*w) + t)/(1 + t*exp(2*w))), 0, 3)/2
sg = [third(mpf(k)/10) > 0 for k in range(4, 60)]; t3 = bis(third, "0.6", "1.2")
V3 = t3*yX(rootB3(t3))**2 if t3 else mpf(1); print("C3: t", nstr(t3, 7) if t3 else None, " sign changes on 0.4 to 5.9:", sum(sg[i] != sg[i + 1] for i in range(len(sg) - 1))); show("C3", V3)
def third4(a):
    s = rootB4(a); return diff(lambda w: log(a*s*s + W0(s*exp(w))), 0, 3) - diff(lambda w: log((exp(w) + a)/(1 + a*exp(w))), 0, 3)/2
chk("C4: smoothness condition never met in B4 (99 values of a)", all(third4(mpf(k)/100) < 0 for k in range(1, 100)))
chk("C1 and C3 miss the window on both footings", all(AL*kap(z) > mpf("0.71") for z in (V1, V3)))
ad = lambda y: 2*I(Xy(y)); print("C5: (L - y^2 - V)/sqrt y for the law x/(1+x) at y = 1e4, 1e8:", nstr(ad(mpf(10)**4)/100, 4), nstr(ad(mpf(10)**8)/10**4, 4), "; the exchange needs", nstr(2*s1/3, 4))
chk("C5: the scale rule at all x and the exchange exclude each other", ad(mpf(10)**8)/10**4 < 0.01*(2*s1/3))
print("exit", 1 if bad else 0); sys.exit(1 if bad else 0)
