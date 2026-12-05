#!/usr/bin/env python3
"""FMC3 derivation (sympy). POST HOC, information only. Form C adopts nothing.

S1  static weak-field equation of the law-clock from the Legendre-form action (RTS1 section 2), reduced on an
    isotropic static metric with the clock standing (tau = t).
S2  the charge split of RTS1 (E3) and the sign of T^Q's n n component.
S3  Gauss: enclosed clock charge = r^2 g_r / G - M_b.
S4  Green's functions of the Helmholtz and Yukawa operators.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sympy as sp

out = []
def P(s=""):
    print(s); out.append(str(s))

P("FMC3 derivation (sympy). POST HOC, information only. Adopts nothing.")
eps, r, th, K, muK, al = sp.symbols("epsilon r theta K mu_K alpha", positive=True)
Phi = sp.Function("Phi")(r); Psi = sp.Function("Psi")(r); p = sp.Function("p")(r); rho = sp.Function("rho")(r)

# ---------------- S1: sqrt(-g) R for ds^2 = -e^{2 eps Phi} dt^2 + e^{-2 eps Psi}(dr^2 + r^2 dOmega^2)
t, ph = sp.symbols("t phi_ang")
X = [t, r, th, ph]
g = sp.diag(-sp.exp(2*eps*Phi), sp.exp(-2*eps*Psi), sp.exp(-2*eps*Psi)*r**2, sp.exp(-2*eps*Psi)*r**2*sp.sin(th)**2)
gi = g.inv()
n = 4
Gam = [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                         for d in range(n))/2) for c in range(n)] for b in range(n)] for a in range(n)]
def Ric(b, c):
    s = 0
    for a in range(n):
        s += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
        for d in range(n):
            s += Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a]
    return s
Rs = sp.simplify(sum(gi[b, c]*Ric(b, c) for b in range(n) for c in range(n)))
sqrtg = sp.exp(eps*Phi - 3*eps*Psi)*r**2*sp.sin(th)
LR = sp.series(sp.simplify(sqrtg*Rs/sp.sin(th)), eps, 0, 3).removeO()
P("S1  r^2 sqrt(-g) R / sin(theta), through O(eps^2):")
P("    " + str(sp.simplify(sp.expand(LR))))

# clock standing: Q = sqrt(-g^tt) = e^{-eps Phi}; A_r = -d_r ln Q = eps Phi'; h^rr = e^{2 eps Psi}
Q = sp.exp(-eps*Phi)
A_r = -sp.diff(sp.log(Q), r)
Pr = eps*p                       # P_r
PA = sp.exp(2*eps*Psi)*Pr*A_r    # P^r A_r
absP = sp.exp(eps*Psi)*Pr        # |P| = sqrt(h^rr) P_r (p >= 0 branch)
a0 = eps*al
def W(x):                         # RTS1 line 56
    return (a0**2/K)*(-x/a0 - sp.log(1 - x/a0))
Lag = (LR + r**2*sp.exp(eps*Phi - 3*eps*Psi)*(2*muK**2*(Q - 1)**2)/1)/(4*K) \
      + r**2*sp.exp(eps*Phi - 3*eps*Psi)*(PA - W(K*absP)) \
      - r**2*eps*rho*sp.exp(eps*Phi)          # dust at rest: -rho* N, rho* = eps rho (coordinate density)
L2 = sp.series(sp.expand(Lag), eps, 0, 3).removeO().coeff(eps, 2)
L2 = sp.simplify(L2)
P("S1  O(eps^2) reduced Lagrangian (per r^2 dr dOmega):")
P("    " + str(L2))

def EL(L, f):
    return sp.simplify(sp.diff(L, f) - sp.diff(sp.diff(L, sp.diff(f, r)), r) + sp.diff(sp.diff(L, sp.diff(f, r, 2)), r, 2))
EPsi = EL(L2, Psi); EPhi = EL(L2, Phi); Ep = EL(L2, p)
P("S1  E_Psi = " + str(EPsi))
P("S1  E_p   = " + str(Ep))
P("S1  E_Phi = " + str(EPhi))
# Psi equation -> Psi' = Phi' (regular at the origin, decaying): check by substitution
EPhi_sub = sp.simplify(EPhi.subs(Psi, Phi).doit())
EPsi_sub = sp.simplify(EPsi.subs(Psi, Phi).doit())
P("S1  E_Psi at Psi = Phi: " + str(EPsi_sub) + "   (zero => Psi = Phi solves the Psi equation)")
# p equation: solve for K p
Kp = sp.symbols("Kp", positive=True); gsym = sp.symbols("g", positive=True)
sol = sp.solve(sp.Eq(Ep.subs(sp.diff(Phi, r), gsym).subs(p, Kp/K), 0), Kp)
P("S1  p equation solved: K p = " + str(sol))
Kp_sol = [s for s in sol if s.is_positive is not False][0]
mu = lambda x: x/(1 + x)
P("S1  K p - (1 - mu(g/a0)) g = " + str(sp.simplify(Kp_sol - (1 - mu(gsym/al))*gsym)) + "  (the law's polarization)")
# Phi equation with Psi = Phi and K p = (1 - mu) Phi'
gr = sp.diff(Phi, r)
mu_g = mu(gr/al)
EPhi_full = sp.simplify(EPhi_sub.subs(p, (1 - mu_g)*gr/K).doit())
printed = (sp.diff(r**2*mu_g*gr, r) + r**2*muK**2*Phi - K*r**2*rho)   # r^2 [div(mu grad Phi) + mu_K^2 Phi - K rho]
ratio = sp.simplify(EPhi_full/printed)
P("S1  E_Phi / (r^2 [div(mu grad Phi) + mu_K^2 Phi - K rho]) = " + str(ratio))
resid = sp.simplify(EPhi_full - ratio*printed)
P("S1  residual = " + str(resid))
S1_pass = (resid == 0) and ratio.free_symbols <= {K}
# sign of the mu_K^2 term as derived
P("S1  derived: div(mu(|grad Phi|/a0) grad Phi) + mu_K^2 Phi = 4 pi G rho_b  (K = 4 pi G); sign of mu_K^2 Phi: +")
P("S1  meaning: in the Newtonian regime (mu -> 1) the operator is (lap + mu_K^2): Helmholtz, oscillating Green's")
P("    function cos(mu_K r)/r. The K-sector charge gravitates as positive mass where Phi < 0, so it anti-screens.")
P("S1  PASS" if S1_pass else "S1  FAIL")

# ---------------- S2: charge split and T^Q n n
q = sp.symbols("Q", positive=True); x = sp.symbols("x")
rhoK = muK**2*(q - 1)/K
P("S2  rho_K = mu_K^2 (Q - 1)/K with Q = e^{-Phi}: series " + str(sp.series(rhoK.subs(q, sp.exp(-x)), x, 0, 3)))
# T^Q_mn n^m n^n with g_mn n^m n^n = -1, n_m n_n n^m n^n = 1  (RTS1 line 102)
TQnn = -muK**2*(q - 1)**2/(2*K) + (muK**2/K)*q*(q - 1)
P("S2  T^Q_nn = " + str(sp.factor(sp.simplify(TQnn))) + "  -> negative exactly where Q < 1 (Phi > 0)")
S2_pass = sp.simplify(TQnn - muK**2*(q**2 - 1)/(2*K)) == 0
P("S2  T^Q_nn - (mu_K^2/2K)(Q^2 - 1) = 0: " + ("PASS" if S2_pass else "FAIL"))
P("S2  T^Q_nn and rho_K agree at linear order: " + str(sp.series((TQnn - rhoK).subs(q, 1 + x), x, 0, 2)))
P("S2  polarization part: rho_P = div[(1 + gamma_L F') P]/Q; at gamma_L = 0 and O(Phi): div P = div((1 - mu) grad Phi)/K")

# ---------------- S3: Gauss. (r^2 mu g)' = r^2 (K rho - mu_K^2 Phi); r^2 g = G (M_b + Q_enc)
G = K/(4*sp.pi)
# from S1: r^2 Phi'' + 2 r Phi' = r^2 K (rho + rho_P + rho_K): integrate -> r^2 g / G = M_b(<r) + Q_enc(<r)
rhoP_expr = sp.diff(r**2*(1 - mu_g)*gr, r)/(K*r**2)
lhs = sp.diff(r**2*gr, r)
rhs = K*r**2*(rho + rhoP_expr - muK**2*Phi/K)
gauss = sp.simplify(sp.expand(lhs - rhs) - sp.expand(sp.diff(r**2*mu_g*gr, r) + r**2*muK**2*Phi - K*r**2*rho))
P("S3  (r^2 g)' - K r^2 (rho + rho_P + rho_K) - field equation = " + str(gauss) + "  (0: Q_enc = r^2 g_r/G - M_b)")
S3_pass = gauss == 0

# ---------------- S4: Green's functions
k = sp.symbols("k", positive=True)
lap = lambda f: sp.diff(r**2*sp.diff(f, r), r)/r**2
h1 = sp.simplify(lap(sp.cos(k*r)/r) + k**2*sp.cos(k*r)/r)
h2 = sp.simplify(lap(sp.exp(-k*r)/r) - k**2*sp.exp(-k*r)/r)
h3 = sp.simplify(lap(sp.sin(k*r)/r) + k**2*sp.sin(k*r)/r)
P(f"S4  (lap + k^2) cos(kr)/r = {h1}; (lap - k^2) exp(-kr)/r = {h2}; (lap + k^2) sin(kr)/r = {h3} (the free regular part)")
S4_pass = (h1 == 0) and (h2 == 0) and (h3 == 0)
P("S4  PASS" if S4_pass else "S4  FAIL")
P("ALL: " + ("PASS" if (S1_pass and S2_pass and S3_pass and S4_pass) else "FAIL"))
P("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(__file__.replace(".py", ".out"), "w").write("\n".join(out) + "\n")
