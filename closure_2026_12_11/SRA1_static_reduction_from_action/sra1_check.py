#!/usr/bin/env python3
"""SRA1 design checks (sympy). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

The record's jet functions (BHS1.A6: det4/gl/dgl/Gm/Q/nl/nu/dQ/dnl/A/Pi/Pn/Ldens) and HIL1's curvature (low, GamG,
RicG, RsG, LEH) are re-implemented literally here and evaluated on the static spherical configuration of SRA1:
  chart (t, r, theta, phi); G^ab = diag(-1/N^2, 1/B^2, 1/(B^2 r^2), 1/(B^2 r^2 sin^2 theta)), N = N(r), B = B(r);
  clock tau = t; P = (0, p(r), 0, 0); lambda arbitrary.
Each check prints its residual (0 = exact identity) or a numeric result.
"""
import random
import sympy as sp

out = []
def P(s=""):
    out.append(s); print(s)

t, r, th, ph = sp.symbols('t r theta phi', real=True)
xs = [t, r, th, ph]
N, B, p = sp.Function('N')(r), sp.Function('B')(r), sp.Function('p')(r)
mu, gam, K, Lam, a0, lam = sp.symbols('mu gamma K Lambda a0 lambda', real=True)
W, F = sp.Function('W'), sp.Function('F')
R4 = range(4)

G = sp.diag(-1/N**2, 1/B**2, 1/(B**2*r**2), 1/(B**2*r**2*sp.sin(th)**2))
T1 = [sp.Integer(1), 0, 0, 0]
T2 = [[0]*4 for _ in R4]
Pc = [0, p, 0, 0]
dG = [[[sp.diff(G[a, b], xs[c]) for b in R4] for a in R4] for c in R4]
dP = [[sp.diff(Pc[c], xs[b]) for c in R4] for b in R4]

def jet_quantities(G, dG, T1, T2, Pc, dP, lam):
    gl = G.inv()                      # gl a b = (G^-1)_ab
    dgl = [[[-sum(gl[a, d]*dG[c][d][e]*gl[e, b] for d in R4 for e in R4) for b in R4] for a in R4] for c in R4]
    Gm = [[[sum(G[a, d]*(dgl[b][d][c] + dgl[c][d][b] - dgl[d][b][c]) for d in R4)/2 for c in R4] for b in R4] for a in R4]
    Q = sp.sqrt(-sum(G[a, b]*T1[a]*T1[b] for a in R4 for b in R4))
    nl = [-T1[a]/Q for a in R4]
    nu = [sum(G[a, b]*nl[b] for b in R4) for a in R4]
    dQ = [-(sum(dG[a][c][d]*T1[c]*T1[d] for c in R4 for d in R4)
            + sum(G[c, d]*(T2[a][c]*T1[d] + T1[c]*T2[a][d]) for c in R4 for d in R4))/(2*Q) for a in R4]
    dnl = [[-T2[a][b]/Q + T1[b]*dQ[a]/Q**2 for b in R4] for a in R4]
    A = [sum(nu[a]*(dnl[a][m] - sum(Gm[c][a][m]*nl[c] for c in R4)) for a in R4) for m in R4]
    Pi = (sum(G[b, c]*(dP[b][c] - sum(Gm[d][b][c]*Pc[d] for d in R4)) for b in R4 for c in R4)
          - sum(G[b, c]*Pc[b]*A[c] for b in R4 for c in R4))
    Pn = sp.sqrt(sum(G[a, b]*Pc[a]*Pc[b] for a in R4 for b in R4))
    Sg = 1/sp.sqrt(-G.det())
    return dict(gl=gl, Gm=Gm, Q=Q, nl=nl, nu=nu, A=A, Pi=Pi, Pn=Pn, Sg=Sg)

J = jet_quantities(G, dG, T1, T2, Pc, dP, lam)
pos = {N: sp.Symbol('Np', positive=True)}  # used only for sqrt simplification
def simp_pos(e):
    Np, Bp, rp, sp_ = sp.symbols('Np Bp rp sth', positive=True)
    e2 = e.subs({N: Np, B: Bp}).subs(r, rp)
    e2 = sp.simplify(e2)
    return e2.subs({Np: N, Bp: B}).subs(rp, r)

Np, Bp, rp = sp.symbols('Np Bp rp', positive=True)
def topos(e):
    # replace N(r), B(r) by positive symbols with derivative symbols, r by positive symbol, sin(theta) > 0
    N1, B1, p1, N2, B2 = sp.symbols('N1 B1 p1 N2 B2', real=True)
    e = e.subs({sp.Derivative(N, (r, 2)): N2, sp.Derivative(B, (r, 2)): B2})
    e = e.subs({sp.Derivative(N, r): N1, sp.Derivative(B, r): B1, sp.Derivative(p, r): p1})
    e = e.subs({N: Np, B: Bp})
    s = sp.Symbol('s', positive=True)
    e = e.subs(sp.sin(th), s)
    e = e.subs(r, rp)
    return sp.simplify(e)

N1, B1, p1, N2, B2 = sp.symbols('N1 B1 p1 N2 B2', real=True)
s_ = sp.Symbol('s', positive=True)
pp = sp.Symbol('pp', real=True)

P("SRA1 design checks: the record's jet and curvature on the static spherical configuration")
P("=" * 100)
# K1 Sg
res = topos(J['Sg'] - N*B**3*r**2*sp.sin(th))
P("K1  Sg = N B^3 r^2 sin(theta):                          residual %s" % res)
# K2 Q, nu, A
P("K2  Q = 1/N:                                           residual %s" % topos(J['Q'] - 1/N))
P("    nu = (1/N, 0, 0, 0):                               residuals %s" % [topos(J['nu'][a] - (1/N if a == 0 else 0)) for a in R4])
P("    A = (0, N'/N, 0, 0):                               residuals %s" % [topos(J['A'][m] - (sp.diff(N, r)/N if m == 1 else 0)) for m in R4])
# K3 Pi
PiTarget = sp.diff(p, r)/B**2 + 2*p/(r*B**2) + p*sp.diff(B, r)/B**3
P("K3  Pi = p'/B^2 + 2p/(r B^2) + p B'/B^3:                residual %s" % topos(J['Pi'] - PiTarget))
P("    (equivalently (B r^2 p)'/(B^3 r^2)):               residual %s" % topos(PiTarget - sp.diff(B*r**2*p, r)/(B**3*r**2)))
P("    Pn = |p|/B:                                        residual %s" % topos(J['Pn'] - sp.Abs(p)/B))
# K4 Ldens value
Ldens = J['Sg']*(mu**2*(J['Q'] - 1)**2/(2*K) + sum(G[a, b]*Pc[a]*J['A'][b] for a in R4 for b in R4)
                 - W(K*J['Pn']) - gam*F(J['Pi']) + lam*sum(J['nu'][a]*Pc[a] for a in R4))
Ltarget = r**2*sp.sin(th)*N*B**3*(mu**2*(1/N - 1)**2/(2*K) + p*sp.diff(N, r)/(N*B**2) - W(K*sp.Abs(p)/B)
                                  - gam*F(PiTarget))
P("K4  Ldens(static jet) = r^2 sin N B^3 [mu^2 (1/N-1)^2/(2K) + p N'/(N B^2) - W(K|p|/B) - gam F(Pi)]:")
P("                                                       residual %s" % topos(Ldens - Ltarget))

# K5 gravity: HIL1 curvature from the inverse-metric field
g = G.inv()
Gam = [[[sum(G[a, d]*(sp.diff(g[d, c], xs[b]) + sp.diff(g[d, b], xs[c]) - sp.diff(g[b, c], xs[d])) for d in R4)/2
         for c in R4] for b in R4] for a in R4]
Ric = [[sum(sp.diff(Gam[a][b][c], xs[a]) - sp.diff(Gam[a][b][a], xs[c]) for a in R4)
        + sum(Gam[a][a][e]*Gam[e][b][c] - Gam[a][c][e]*Gam[e][b][a] for a in R4 for e in R4)
        for c in R4] for b in R4]
Rs = sp.simplify(sum(G[b, c]*Ric[b][c] for b in R4 for c in R4))
Nd, Bd = sp.diff(N, r), sp.diff(B, r)
RsTarget = (-2*sp.diff(N, r, 2)/(N*B**2) - 4*sp.diff(B, r, 2)/B**3 + 2*Bd**2/B**4 - 2*Nd*Bd/(N*B**3)
            - 4*Nd/(r*N*B**2) - 8*Bd/(r*B**3))
P("K5  RsG = -2N''/(N B^2) - 4B''/B^3 + 2B'^2/B^4 - 2N'B'/(N B^3) - 4N'/(r N B^2) - 8B'/(r B^3):")
P("                                                       residual %s" % topos(Rs - RsTarget))
P("    Ricci off-diagonal entries zero:                   %s" % all(topos(Ric[b][c]) == 0 for b in R4 for c in R4 if b != c))
Vg = -r**2*(4*N*Bd + 2*B*Nd)
LEH = J['Sg']*(Rs - 2*Lam)/(4*K)
LEHtarget = sp.sin(th)/(4*K)*(sp.diff(Vg, r) + r**2*(4*Nd*Bd + 2*N*Bd**2/B) - 2*Lam*N*B**3*r**2)
P("K6  LEH = sin/(4K) [ (Vg)' + r^2 (4N'B' + 2N B'^2/B) - 2 Lam N B^3 r^2 ],  Vg = -r^2 (4 N B' + 2 B N'):")
P("                                                       residual %s" % topos(LEH - LEHtarget))
P("    the gradient part r^2 (4N'B' + 2NB'^2/B) is NOT a total derivative (Euler operator in N of it is nonzero):")
lgr = r**2*(4*Nd*Bd + 2*N*Bd**2/B)
eulerN = sp.simplify(sp.diff(lgr, N) - sp.diff(sp.diff(lgr, Nd), r))
P("    E_N[r^2 (4N'B' + 2NB'^2/B)] = %s" % sp.simplify(eulerN))
P("    and on flat slices (B = 1) the whole Hilbert density is sin/(4K)[(-2 r^2 N')' - 2 Lam N r^2]: no |grad N|^2")

# K7 Legendre
y, sig = sp.symbols('y sigma', real=True)
a0p, Kp = sp.symbols('a0p Kp', positive=True)
def Wlaw(s):
    return (a0p**2/Kp)*(-s/a0p - sp.log(1 - s/a0p))
def hU(u):
    return u - sp.log(1 + u)
yp = sp.Symbol('yp', positive=True)
sigstar = a0p*yp/(a0p + yp)
val = sp.simplify(sigstar*yp/Kp - Wlaw(sigstar) - (a0p**2/Kp)*hU(yp/a0p))
P("K7  Legendre (y > 0 branch): sigma* y/K - W(sigma*) - (a0^2/K) h(y/a0), sigma* = a0 y/(a0+y):  %s" % val)
f = sig*yp/Kp - Wlaw(sig)
P("    d/dsigma at sigma*:                                %s" % sp.simplify(sp.diff(f, sig).subs(sig, sigstar)))
P("    d2/dsigma2 (sigma in [0, a0)):                     %s" % sp.simplify(sp.diff(f, sig, 2)))
P("    K W'(s) - a0 s/(a0 - s):                           %s" % sp.simplify(Kp*sp.diff(Wlaw(sig), sig) - a0p*sig/(a0p - sig)))
P("    W(0), W'(0):                                       %s, %s" % (sp.simplify(Wlaw(0)), sp.simplify(sp.diff(Wlaw(sig), sig).subs(sig, 0))))
# the log form: (a0^2/K)[h(|v|) - (t v + |t| + ln(1-|t|))] = (a0^2/K)[(x - 1) - ln x] with x = (1-|t|)(1+|v|), t v = |t||v|
tt_, vv = sp.symbols('tt vv', nonnegative=True)
gap = (vv - sp.log(1 + vv)) - (tt_*vv + tt_ + sp.log(1 - tt_))
xx = (1 - tt_)*(1 + vv)
P("    gap - [(x - 1) - log x], x = (1-|t|)(1+|v|):       %s" % sp.simplify(sp.expand_log(gap - ((xx - 1) - sp.log(xx)), force=True)))

# K8 the P equation on the static jet, c = 1, gamma = 0, W = Wlaw
P("K8  P equation (c = 1), W = Wlaw, gam = 0, from the jet: E_P^1 = Sg (G^1b A_b - a0 K G^1b P_b/(a0 - K|P|) + lam nu^1)")
Ep1 = (sum(G[1, b]*J['A'][b] for b in R4) - a0p*Kp*sum(G[1, b]*Pc[b] for b in R4)/(a0p - Kp*J['Pn'])
       + lam*J['nu'][1])
y_expr = sp.diff(N, r)/(N*B)
pstar = (B/Kp)*a0p*y_expr/(a0p + sp.Abs(y_expr))
P("    E_P^1 at p = p* = (B/K) a0 y/(a0 + |y|), y = N'/(N B):  %s" % topos(Ep1.subs(p, pstar)))
P("    E_P^0 = lam/N (so the P_0 equation forces lam = 0):    %s" % topos(sum(G[0, b]*J['A'][b] for b in R4) + lam*J['nu'][0] - lam/N))
# derivative check of the W term in var_P_gen: d/deps W(K sqrt(G(P+eps e,P+eps e))) at a random jet with P spacelike
random.seed(20261211)
Gn = sp.Matrix(4, 4, lambda i, j: 0)
for i in R4:
    for j in range(i, 4):
        v = sp.Rational(random.randint(-9, 9), 10)
        Gn[i, j] = v; Gn[j, i] = v
Gn[0, 0] = sp.Rational(-3, 2); Gn[1, 1] = sp.Rational(2); Gn[2, 2] = sp.Rational(5, 2); Gn[3, 3] = sp.Rational(3)
Pn_ = [sp.Rational(random.randint(-9, 9), 10) for _ in R4]
en = [sp.Rational(random.randint(-9, 9), 10) for _ in R4]
eps = sp.Symbol('eps')
Wg = sp.Function('Wg')
qe = sum(Gn[a, b]*(Pn_[a] + eps*en[a])*(Pn_[b] + eps*en[b]) for a in R4 for b in R4)
q0 = qe.subs(eps, 0)
lhs = sp.diff(Wg(Kp*sp.sqrt(qe)), eps).subs(eps, 0)
rhs = sp.Subs(sp.Derivative(Wg(sp.Symbol('z')), sp.Symbol('z')), sp.Symbol('z'), Kp*sp.sqrt(q0)).doit()*Kp* \
    sum(Gn[a, b]*(en[a]*Pn_[b] + Pn_[a]*en[b]) for a in R4 for b in R4)/(2*sp.sqrt(q0))
P("K9  var_P_gen W-term on a random jet (q0 = %s > 0): d/de W(K|P+e v|) - K W'(K|P|) (G(v,P)+G(P,v))/(2|P|) = %s"
  % (q0, sp.simplify(lhs - rhs)))

# K10 weak-field identity
phi, q = sp.symbols('phi q', real=True)
rr = sp.Symbol('rr', positive=True)
def lstar(n, n1, b, b1):
    u = sp.Abs(n1)/(a0p*n*b)
    return (rr**2*(4*n1*b1 + 2*n*b1**2/b)/(4*Kp) - Lam*n*b**3*rr**2/(2*Kp)
            + n*b**3*rr**2*(mu**2*(1/n - 1)**2/(2*Kp) + (a0p**2/Kp)*hU(u)))
def Fj(X):
    return sp.Rational(1, 2)*(X - 2*sp.sqrt(X) + 2*sp.log(1 + sp.sqrt(X)))
def A5Ldens(a0_, K_, muK, C, L, rho, f, pg):
    return -(a0_**2/K_)*Fj(pg**2/a0_**2) - L/(2*K_) + muK**2*(f + C)**2/(2*K_) - rho*f
def Rem(f, pg):
    n, b = 1 + f, 1 - f
    return (pg**2*f/(Kp*(1 - f)) - Lam*(2*f**3 - f**4)/(2*Kp) + mu**2*f**2/(2*Kp)*((1 - f)**3/(1 + f) - 1)
            + (a0p**2/Kp)*(n*b**3*hU(sp.Abs(pg)/(a0p*(1 - f**2))) - hU(sp.Abs(pg)/a0p)))
idt = lstar(1 + phi, q, 1 - phi, -q) - rr**2*(A5Ldens(a0p, Kp, mu, 0, Lam, -Lam/Kp, phi, q) + Rem(phi, q))
idt = sp.simplify(sp.expand(idt.subs(sp.sqrt(q**2/a0p**2), sp.Abs(q)/a0p)))
P("K10 lstar(1+phi, q, 1-phi, -q) = r^2 [FPC1A5.Ldens a0 K mu 0 Lam (-Lam/K) phi q + Rem(phi, q)]:  residual %s" % idt)
P("    numeric spot check of K10 at 5 random points:")
for _ in range(5):
    vals = {phi: sp.Rational(random.randint(-45, 45), 100), q: sp.Rational(random.randint(-300, 300), 100),
            a0p: sp.Rational(random.randint(1, 30), 10), Kp: sp.Rational(random.randint(1, 30), 10),
            mu: sp.Rational(random.randint(-30, 30), 10), Lam: sp.Rational(random.randint(-30, 30), 10),
            rr: sp.Rational(random.randint(1, 30), 10)}
    e = (lstar(1 + phi, q, 1 - phi, -q) - rr**2*(A5Ldens(a0p, Kp, mu, 0, Lam, -Lam/Kp, phi, q) + Rem(phi, q))).subs(vals)
    P("      %s" % sp.N(e, 20))

# K11 bound on Rem, sampled
import math
def remf(f, g, a, k, m, L):
    hu = lambda u: u - math.log1p(u)
    n, b = 1 + f, 1 - f
    return (g*g*f/(k*(1 - f)) - L*(2*f**3 - f**4)/(2*k) + m*m*f*f/(2*k)*((1 - f)**3/(1 + f) - 1)
            + (a*a/k)*(n*b**3*hu(abs(g)/(a*(1 - f*f))) - hu(abs(g)/a)))
def bnd(f, g, a, k, m, L, c=12.0):
    hu = lambda u: u - math.log1p(u)
    return c*abs(f)*(g*g/k + m*m*f*f/k + abs(L)*f*f/k + (a*a/k)*hu(abs(g)/a))
worst = 0.0; nbad = 0
rng = random.Random(7)
for i in range(400000):
    f = rng.uniform(-0.5, 0.5); g = 10**rng.uniform(-4, 3)*rng.choice([-1, 1]); a = 10**rng.uniform(-3, 3)
    k = 10**rng.uniform(-3, 3); m = 10**rng.uniform(-3, 3)*rng.choice([0, 1]); L = 10**rng.uniform(-3, 3)*rng.choice([-1, 0, 1])
    R_ = abs(remf(f, g, a, k, m, L)); Bd_ = bnd(f, g, a, k, m, L, 1.0)
    if Bd_ > 0:
        worst = max(worst, R_/Bd_)
        if R_ > bnd(f, g, a, k, m, L): nbad += 1
P("K11 |Rem| <= 12 |phi| (q^2/K + mu^2 phi^2/K + |Lam| phi^2/K + (a0^2/K) h(|q|/a0)) on |phi| <= 1/2:")
P("    400000 log-uniform samples: violations %d; worst |Rem| / (|phi| * bracket) = %.4f (constant 12 claimed)" % (nbad, worst))
# K12 witness: Rem != 0
wit = Rem(sp.Rational(1, 2), 0).subs({mu: 1, Kp: 1, Lam: 0, a0p: 1})
P("K12 Rem(1/2, 0) with mu = K = a0 = 1, Lam = 0: %s (nonzero: L_static is not exact on the ansatz)" % sp.simplify(wit))
P("    the Lambda source: d/dphi of the r^0 part of lstar at phi = 0 contains + Lam/K, J3's L_static has none:")
ls0 = sp.diff(lstar(1 + phi, 0, 1 - phi, 0)/rr**2, phi).subs(phi, 0)
P("    d/dphi [lstar(1+phi, 0, 1-phi, 0)/r^2] at 0 = %s" % sp.simplify(ls0))
# K13 the composite with flat-slice (B = 1): no Newtonian term
P("K13 flat slices B = 1: lstar(1+phi, q, 1, 0)/r^2 = %s" % sp.simplify(lstar(1 + phi, q, 1, 0)/rr**2))
# K14 witness fields for SData
wN = 2 - 1/(r + 1); wB = 1 + 1/(r + 1)
P("K14 witness N = 2 - 1/(r+1), B = 1 + 1/(r+1): N' = %s, gradient part r^2(4N'B' + 2NB'^2/B) = %s"
  % (sp.simplify(sp.diff(wN, r)), sp.simplify(r**2*(4*sp.diff(wN, r)*sp.diff(wB, r) + 2*wN*sp.diff(wB, r)**2/wB))))

open(__file__.replace('.py', '.out'), 'w').write("\n".join(out) + "\n")

# K15 witness numbers used in SRA1_Iface (lgrav_witness, pstar_witness_ne, lgrav_noslip)
Kk = sp.Symbol('Kk', nonzero=True)
n_, n1_, b_, b1_ = sp.Rational(3, 2), sp.Rational(1, 4), sp.Rational(3, 2), -sp.Rational(1, 4)
lg = 1**2*(4*n1_*b1_ + 2*n_*b1_**2/b_)/(4*Kk)
P2 = lambda s: (print(s), out.append(s))
P2("K15 lgrav 0 K 1 (Nw 1) (Nw' 1) (Bw 1) (Bw' 1) = %s ; expected -1/(32K): residual %s" % (lg, sp.simplify(lg + 1/(32*Kk))))
yv = n1_/(n_*b_)
P2("    pstar 1 1 (3/2) (1/4) (3/2) = %s" % (b_*(yv/(1 + abs(yv)))))
ph_, q_ = sp.symbols('ph q_', real=True)
lgn = rr**2*(4*q_*(-q_) + 2*(1 + ph_)*q_**2/(1 - ph_))/(4*Kk)
P2("    lgrav_noslip residual: %s" % sp.simplify(lgn - rr**2*(-(q_**2/(2*Kk)) + q_**2*ph_/(Kk*(1 - ph_)))))
open(__file__.replace('.py', '.out'), 'w').write("\n".join(out) + "\n")
