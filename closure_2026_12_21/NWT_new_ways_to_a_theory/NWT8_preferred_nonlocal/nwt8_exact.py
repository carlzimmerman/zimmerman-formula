#!/usr/bin/env python3
"""NWT8 exact part (sympy). python3 -B nwt8_exact.py -> nwt8_exact.out ; exit 0 = every identity holds.
Units c = 1, M = 1/(8 pi G). Members T0..T3 as in CANDIDATES.md. Information only; kappa = 1/2 FITTED."""
import os, sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []; BAD = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def chk(n, ok, m): P(f"{'PASS' if ok else 'FAIL'} {n}: {m}"); (None if ok else BAD.append(n))
t, x, y, z, e = sp.symbols('t x y z e'); X4 = (t, x, y, z)
def ricci(g):
    gi = g.inv(); n = 4
    Ga = [[[sum(gi[i, l] * (sp.diff(g[l, j], X4[k]) + sp.diff(g[l, k], X4[j]) - sp.diff(g[j, k], X4[l])) for l in range(n)) / 2 for k in range(n)] for j in range(n)] for i in range(n)]
    R = sp.zeros(4)
    for j in range(n):
        for k in range(j, n):
            R[j, k] = R[k, j] = sum(sp.diff(Ga[i][j][k], X4[i]) - sp.diff(Ga[i][j][i], X4[k]) + sum(Ga[i][i][l] * Ga[l][j][k] - Ga[i][k][l] * Ga[l][j][i] for l in range(n)) for i in range(n))
    return R, Ga

P("== A. Raychaudhuri identity and the member T0")
N, q1, q2 = [sp.Function(s)(t, x) for s in ("N", "q1", "q2")]
R, _ = ricci(sp.diag(-N**2, sp.exp(2*q1), sp.exp(2*q2), sp.exp(2*q2)))
Ruu = R[0, 0] / N**2; k1, k2 = sp.diff(q1, t)/N, sp.diff(q2, t)/N; K = k1 + 2*k2; KK = k1**2 + 2*k2**2; sq = sp.exp(q1 + 2*q2)
ax = sp.diff(N, x)/N; Da = sp.diff(sq*sp.exp(-2*q1)*ax, x)/sq; a2 = sp.exp(-2*q1)*ax**2; LapN = sp.diff(sq*sp.exp(-2*q1)*sp.diff(N, x), x)/sq
chk("A1", sp.simplify(Ruu - (-sp.diff(K, t)/N - KK + Da + a2)) == 0, "R_ab u^a u^b = -u.K - K_ab K^ab + D.a + a^2 (general N and two spatial functions of t, x)")
chk("A2", sp.simplify(Da + a2 - LapN/N) == 0 and sp.simplify(Da - sp.diff(sq*sp.exp(-2*q1)*sp.diff(sp.log(N), x), x)/sq) == 0, "a_b = D_b ln N, so Lap^-1 (D.a) = ln N: member T0 is LOCAL, the clock theory with F(|a|)")
sg2 = KK - K**2/3
chk("A3", sp.simplify(Ruu + sg2 - (-sp.diff(K, t)/N - K**2/3 + Da + a2)) == 0, "T2's source: R_uu + sigma^2 = -u.K - K^2/3 + D.a + a^2, no traceless K_ab in it")

P("\n== B. Static limit")
Ph, Ps = [sp.Function(s)(x, y, z) for s in ("Phi", "Psi")]; w0, b, M, rho = sp.symbols('w0 b M rho'); wf = sp.Function('w')
gr = lambda f: [sp.diff(f, v) for v in (x, y, z)]; dv = lambda V: sum(sp.diff(V[i], (x, y, z)[i]) for i in range(3)); dot = lambda A, B: sum(i*j for i, j in zip(A, B))
F = sp.Function('F'); s = sp.Symbol('s')      # F as a function of s = |D chi|^2, w = dF/ds
chi = Ph + b*(Ps - Ph); L = M*(dot(gr(Ps), gr(Ps)) - 2*dot(gr(Ph), gr(Ps))) + M*F(dot(gr(chi), gr(chi))) - rho*Ph
def EL(L, f): return sp.diff(L, f) - sum(sp.diff(sp.diff(L, sp.diff(f, v)), v) for v in (x, y, z))
W = sp.Subs(sp.diff(F(s), s), s, dot(gr(chi), gr(chi))); flux = [W*c for c in gr(chi)]
e1 = EL(L, Ph) - (2*M*dv(gr(Ps)) - 2*M*(1 - b)*dv(flux) - rho); e2 = EL(L, Ps) - (-2*M*dv(gr(Ps)) + 2*M*dv(gr(Ph)) - 2*M*b*dv(flux))
nz = lambda ex: sp.simplify(ex.doit().subs(F, sp.Lambda(s, s**2/3 + s)).doit()) == 0 and sp.simplify(ex.doit().subs(F, sp.Lambda(s, sp.sqrt(1 + s))).doit()) == 0
chk("B1", nz(e1), "delta Phi: Lap Psi - (1-b) div(w D chi) = 4 pi G rho, w = dF/d|D chi|^2 (two trial F)")
chk("B2", nz(e2), "delta Psi: Lap(Phi - Psi) = b div(w D chi). So equal potentials need b = 0: chi must be Phi alone")
u = sp.Symbol('u', positive=True); Fl = 2*(u - sp.log(1 + u))
chk("B3", sp.simplify(sp.diff(Fl, u)/(2*u) - 1/(1 + u)) == 0, "F = 2[x - ln(1+x)] gives w = 1/(1+x), mu = 1 - w = x/(1+x): the law, solved backwards (one input function)")

P("\n== C. Expanding universe")
a = sp.Function('a')(t); f, g_ = [sp.Function(q)(t, x) for q in ("phi", "psi")]; H = sp.diff(a, t)/a
R, _ = ricci(sp.diag(-(1 + 2*e*f), a**2*(1 - 2*e*g_), a**2*(1 - 2*e*g_), a**2*(1 - 2*e*g_)))
pi = sp.Function('pi')(t, x); up = [(1 - e*f), -e*sp.diff(pi, x)/a**2, 0, 0]
J = sum(R[i, j]*up[i]*up[j] for i in range(4) for j in range(4)); J0 = sp.simplify(J.subs(e, 0).doit()); J1 = sp.simplify(sp.diff(J, e).subs(e, 0).doit())
chk("C1", sp.simplify(J0 + 3*sp.diff(a, t, 2)/a) == 0 and sp.diff(J0, x) == 0, "background: J = -3 a''/a, the same at every place, so D J = 0 and D chi = 0. NLW1's cosmic piece is gone")
want = sp.diff(f, x, 2)/a**2 + 3*sp.diff(g_, t, 2) + 3*H*(sp.diff(f, t) + 2*sp.diff(g_, t)) + 6*sp.diff(a, t, 2)/a*f
P("   J1 - expected = " + str(sp.simplify(J1 - want)))
chk("C2", sp.simplify(J1 - want) == 0, "first order: J1 = Lap Phi/a^2 + 3 Psi'' + 3H(Phi' + 2 Psi') + 6 (a''/a) Phi; the clock's tilt pi drops out of J1")
v = sp.Symbol('v'); R0, _ = ricci(sp.diag(-1, a**2, a**2, a**2)); Jv = sp.simplify((R0[0, 0] + v**2*R0[1, 1]/a**2)/(1 - v**2)); 
chk("C3", sp.simplify(Jv + 3*sp.diff(a, t, 2)/a - (-2*sp.diff(H, t))*v**2/(1 - v**2)) == 0, "clock tilted by speed v: J changes by -2 H' v^2/(1 - v^2) only, second order in v/c")
sig = sp.Function('sig')(t, x); ph = sp.Function('p')(t, x); w = sp.Symbol('w'); Xi = ph - sp.diff(sig, t) + sp.diff(sig, x)**2/2
Lc = w*sp.diff(Xi, x)**2; el = sp.diff(Lc, sig) - sp.diff(sp.diff(Lc, sp.diff(sig, x)), x) + sp.diff(sp.diff(Lc, sp.diff(sig, t, x)), t, x) + sp.diff(sp.diff(Lc, sp.diff(sig, x, 2)), x, 2)
rc = -2*w*sp.diff(Xi, x, 2); vel = -sp.diff(sig, x)
cons = sp.diff(rc, t) + sp.diff(rc*vel, x)
chk("C4", 0 in (sp.simplify(sp.expand(el - cons)), sp.simplify(sp.expand(el + cons))),
    "T0: the clock's equation is d_t q + div(q v) = 0 with q = -2 div(w D Xi). q = 0 in a smooth universe, so q = 0 for ever: the law never starts (as FMC2, JSS1 I2a)")

P("\n== D. Gravitational waves")
hh = sp.Function('h')(t, z); R, _ = ricci(sp.diag(-1, sp.exp(hh), sp.exp(-hh), 1)); hd = sp.diff(hh, t)
chk("D1", sp.simplify(R[0, 0] + hd**2/2) == 0, "T1: J = -(1/2) h'^2 for a wave. With lam = -2M phi_law multiplying J: kinetic term (M/4)(1 + 4 phi_law) h'^2 against (M/4)(dh)^2, c_T = 1 - 2 phi_law > 1")
chk("D2", sp.simplify(R[0, 0] + (hd**2/4 + hd**2/4)) == 0, "T2: sigma^2 = (1/2) h'^2 cancels it exactly: c_T = c")

P("\n== E. Quadratic action about flat space, constant w = 1 - mu (T1, T2 agree here: sigma^2 is second order)")
k, om = sp.symbols('k omega', positive=True); I = sp.I; al, be, ze = sp.symbols('al be ze'); alb, beb, zeb = sp.symbols('alb beb zeb')
# fields ~ exp(-i om t + i k x); lapse 1+al, shift D be, h = (1+2 ze); M/2 [ -6 ze'^2 + 4 ze' Lap be + 2 (D ze)^2 - 4 al Lap ze ] + M w |D chi|^2
zd, zdb = -I*om*ze, I*om*zeb; chi_ = al + (-I*om)*(3*zd + k**2*be)/k**2; chib = alb + (I*om)*(3*zdb + k**2*beb)/k**2
Lq = (-6*zd*zdb + 2*(-k**2)*(zd*beb + zdb*be) + 2*k**2*ze*zeb + 2*k**2*(al*zeb + alb*ze))/2 + w*k**2*chi_*chib
Q = sp.Matrix(3, 3, lambda i, j: sp.diff(sp.diff(sp.expand(Lq), (alb, beb, zeb)[i]), (al, be, ze)[j]))
null = sp.simplify(Q*sp.Matrix([I*om, 1, 0]))
chk("E1", sp.simplify(Q.det()) == 0 and null == sp.zeros(3, 1), "a time shift of the clock (al = -xi', be = xi) is a null vector: the clock has NO quadratic term of its own in flat empty space (strongly coupled there)")
Q2 = sp.Matrix(2, 2, lambda i, j: Q[(0, 2)[i], (0, 2)[j]]); d2 = sp.factor(sp.simplify(Q2.det())); sol = sp.solve(d2, om**2); P(f"   det = {d2}; omega^2 = {sol}")
chk("E2", len(sol) == 1 and sp.simplify(sol[0] - k**2*(1 - w)/(3*w)) == 0, "one extra mode, omega^2 = k^2 mu/(3(1 - mu)): FMC4 C2 and NWT3 E1 to the letter")
red = sp.simplify(Q2[1, 1] - Q2[1, 0]*Q2[0, 1]/Q2[0, 0]); P(f"   reduced form: {sp.factor(red)}")
chk("E3", sp.simplify(red - (3*om**2 - k**2*(1 - w)/w)) == 0, "reduced action M[3 zeta'^2 - k^2 (mu/(1 - mu)) zeta^2]: no ghost, no gradient instability for 0 < w < 1")
P(f"\n{len(BAD)} FAIL {BAD}"); open(os.path.join(HERE, "nwt8_exact.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
