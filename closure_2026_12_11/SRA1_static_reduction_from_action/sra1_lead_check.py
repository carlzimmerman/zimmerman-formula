# Lead's independent check of the SRA1 design: from the metric, not from the agent's script.
import sympy as sp
t, r, th, ph = sp.symbols('t r theta phi', positive=True)
N = sp.Function('N')(r); B = sp.Function('B')(r)
x = [t, r, th, ph]
g = sp.diag(-N**2, B**2, B**2*r**2, B**2*r**2*sp.sin(th)**2)
gi = g.inv()
def Gam(a, b, c):
    return sum(gi[a, d]*(sp.diff(g[d, c], x[b]) + sp.diff(g[d, b], x[c]) - sp.diff(g[b, c], x[d])) for d in range(4))/2
G = [[[sp.simplify(Gam(a, b, c)) for c in range(4)] for b in range(4)] for a in range(4)]
def Ric(b, c):
    e = 0
    for a in range(4):
        e += sp.diff(G[a][b][c], x[a]) - sp.diff(G[a][b][a], x[c])
        for d in range(4):
            e += G[a][a][d]*G[d][b][c] - G[a][c][d]*G[d][b][a]
    return e
R = sp.simplify(sum(gi[b, b]*Ric(b, b) for b in range(4)))
N1, N2, B1, B2 = sp.diff(N, r), sp.diff(N, r, 2), sp.diff(B, r), sp.diff(B, r, 2)
RsS = -2*N2/(N*B**2) - 4*B2/B**3 + 2*B1**2/B**4 - 2*N1*B1/(N*B**3) - 4*N1/(r*N*B**2) - 8*B1/(r*B**3)
print("R - RsS =", sp.simplify(R - RsS))
sg = N*B**3*r**2          # per sin(theta)
Vg = -(r**2*(4*N*B1 + 2*B*N1))
lgrav_noLam = r**2*(4*N1*B1 + 2*N*B1**2/B)
print("sqrt(-g) R / sin - (Vg' + r^2(4N'B' + 2N B'^2/B)) =", sp.simplify(sg*R - (sp.diff(Vg, r) + lgrav_noLam)))
# Legendre step
a0, K, y, s = sp.symbols('a0 K y s', positive=True)
W = a0**2/K*(-s/a0 - sp.log(1 - s/a0))
sstar = a0*y/(a0 + y)
print("stationarity y/K - W'(s*) =", sp.simplify(y/K - sp.diff(W, s).subs(s, sstar)))
val = (s*y/K - W).subs(s, sstar)
print("value - (a0^2/K) h(y/a0) =", sp.simplify(sp.expand_log(val - a0**2/K*(y/a0 - sp.log(1 + y/a0)), force=True)))
print("second derivative of s y/K - W(s) at s*: ", sp.simplify(-sp.diff(W, s, 2).subs(s, sstar)), "(negative: a maximum)")
# the eliminated density gives the law: d/dy [ -y^2/(2K) + (a0^2/K) h(y/a0) ] = -(1/K) y^2/(a0+y)
print("law check:", sp.simplify(sp.diff(-y**2/(2*K) + a0**2/K*(y/a0 - sp.log(1 + y/a0)), y) + y**2/(K*(a0 + y))))
# weak-field identity, numerically at random points, from the Lean definitions transcribed by hand
import mpmath as mp, random
mp.mp.dps = 40
def h(u): return u - mp.log(1 + u)
def lgrav(Lam, K, r, n, n1, b, b1): return r**2*(4*n1*b1 + 2*n*b1**2/b)/(4*K) - Lam*n*b**3*r**2/(2*K)
def lmatstar(a0, mu, K, r, n, n1, b): return n*b**3*r**2*(mu**2*(1/n - 1)**2/(2*K) + a0**2/K*h(abs(n1)/(a0*n*b)))
def Fj(s): return (s - 2*mp.sqrt(s) + 2*mp.log(1 + mp.sqrt(s)))/2
def LdensA5(a0, K, muK, C, Lam, rho, phi, p): return -(a0**2/K)*Fj(p**2/a0**2) - Lam/(2*K) + muK**2*(phi + C)**2/(2*K) - rho*phi
def Rem(a0, Lam, mu, K, f, q):
    return (q**2*f/(K*(1 - f)) - Lam*(2*f**3 - f**4)/(2*K) + mu**2*f**2/(2*K)*((1 - f)**3/(1 + f) - 1)
            + a0**2/K*((1 + f)*(1 - f)**3*h(abs(q)/(a0*(1 - f**2))) - h(abs(q)/a0)))
random.seed(20261211); worst = 0; worst_ratio = 0
for i in range(200000):
    a0_ = mp.mpf(10)**random.uniform(-3, 3); K_ = mp.mpf(10)**random.uniform(-2, 2); mu_ = mp.mpf(10)**random.uniform(-3, 3)
    Lam_ = random.choice([-1, 1])*mp.mpf(10)**random.uniform(-3, 3); r_ = mp.mpf(10)**random.uniform(-1, 1)
    f = mp.mpf(random.uniform(-0.5, 0.5)); q = random.choice([-1, 1])*mp.mpf(10)**random.uniform(-4, 4)*a0_
    if i < 2000:
        lhs = lgrav(Lam_, K_, r_, 1 + f, q, 1 - f, -q) + lmatstar(a0_, mu_, K_, r_, 1 + f, q, 1 - f)
        rhs = r_**2*(LdensA5(a0_, K_, mu_, 0, Lam_, -Lam_/K_, f, q) + Rem(a0_, Lam_, mu_, K_, f, q))
        worst = max(worst, abs(lhs - rhs)/(abs(lhs) + abs(rhs) + mp.mpf(10)**-30))
    den = abs(f)*(q**2/K_ + mu_**2*f**2/K_ + abs(Lam_)*f**2/K_ + a0_**2/K_*h(abs(q)/a0_))
    if den > 0: worst_ratio = max(worst_ratio, abs(Rem(a0_, Lam_, mu_, K_, f, q))/den)
print("weak-field identity, worst relative residual over 2000 points:", mp.nstr(worst, 5))
print("Rem / (|phi| x leading terms), worst over 200000 points:", mp.nstr(worst_ratio, 6), "(frozen constant 40)")
print("Rem(1,0,1,1,1/2,0) =", Rem(mp.mpf(1), 0, mp.mpf(1), mp.mpf(1), mp.mpf(1)/2, mp.mpf(0)), " -11/96 =", -mp.mpf(11)/96)
