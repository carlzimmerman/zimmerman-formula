"""GWF1 (criteria 1472aa7cc0). Second-order tensor action of form B's non-Einstein-Hilbert terms on flat FRW.
Extraction works through the Euler-Lagrange operator, which is blind to total derivatives:
for L2 = A(eta) h'^2 - C(eta) h_z^2 + ..., EL contains -2A h'' + 2C h_zz. A gives M_*^2 and alpha_M = dln(A/a^2)/dln a."""
import sympy as sp
eta, x, y, z, eps, gam, c1 = sp.symbols('eta x y z epsilon gamma c1')
a, P0, F, s = sp.Function('a')(eta), sp.Function('P0')(eta), sp.Function('F')(eta), sp.Function('s')(eta)
h = sp.Function('h')(eta, z); X = [eta, x, y, z]
g = sp.diag(-a**2, a**2 * (1 + eps * h), a**2 * (1 - eps * h), a**2)
gi = g.inv(); sg = sp.sqrt(-g.det())
Gam = [[[sp.simplify(sum(gi[l, m] * (sp.diff(g[m, i], X[j]) + sp.diff(g[m, j], X[i]) - sp.diff(g[i, j], X[m])) for m in range(4)) / 2)
         for j in range(4)] for i in range(4)] for l in range(4)]
Pu = [P0, 0, 0, 0]
divP = sum(sp.diff(sg * Pu[m], X[m]) for m in range(4)) / sg
def quad(L):  # O(eps^2) part of a Lagrangian density
    return sp.series(sp.simplify(L), eps, 0, 3).removeO().coeff(eps, 2)
def EL(L2):
    return sp.expand(sp.euler_equations(L2, [h], [eta, z])[0].lhs)
hpp, hzz = sp.Derivative(h, (eta, 2)), sp.Derivative(h, (z, 2))
def kin(L, tag):
    E = EL(quad(L)); A = sp.simplify(-E.coeff(hpp) / 2); C = sp.simplify(E.coeff(hzz) / 2)
    print(f'  {tag:34s} h\'\'^2-coef A = {A};  (d_z h)^2-coef C = {C}'); return A, C
print('T1: non-Einstein-Hilbert terms of v3s / AC2q')
t1 = []
for tag, L in [('F(eta) sqrt(-g)  [K, W, V, P.A, X-V]', F * sg), ('-(gamma/2)(D.P)^2 sqrt(-g)', -gam / 2 * divP**2 * sg),
               ('-2 gamma X (D.P) sqrt(-g), X=s^2/2', -2 * gam * s**2 / 2 * divP * sg), ('+2 gamma X^2 sqrt(-g)', 2 * gam * (s**2 / 2)**2 * sg)]:
    t1.append(kin(L, tag))
T1 = all(A == 0 and C == 0 for A, C in t1); print('T1:', 'PASS (no (dh)^2 term: alpha_M = 0)' if T1 else 'FAIL')
print('T2 twin: c1 (nabla_mu P_nu)(nabla^mu P^nu)')
Pd = [sum(g[n, m] * Pu[m] for m in range(4)) for n in range(4)]
nab = [[sp.diff(Pd[n], X[m]) - sum(Gam[l][m][n] * Pd[l] for l in range(4)) for n in range(4)] for m in range(4)]
ae = sum(gi[m, r] * gi[n, t] * nab[m][n] * nab[r][t] for m in range(4) for n in range(4) for r in range(4) for t in range(4))
A2, C2 = kin(c1 * ae * sg, 'c1 aether term'); T2 = not (A2 == 0 and C2 == 0); print('T2:', 'BITES' if T2 else 'BLIND')
print('T3 known answer: sqrt(-g) R / 2')
Ric = sp.zeros(4)
for i in range(4):
    for j in range(4):
        Ric[i, j] = sum(sp.diff(Gam[l][i][j], X[l]) - sp.diff(Gam[l][i][l], X[j]) + sum(Gam[l][l][m] * Gam[m][i][j] - Gam[l][j][m] * Gam[m][i][l] for m in range(4)) for l in range(4))
R = sum(gi[i, j] * Ric[i, j] for i in range(4) for j in range(4))
A3, C3 = kin(sg * R / 2, 'EH'); ap = sp.Symbol('ap', positive=True)
r3 = sp.simplify((A3 / a**2).subs(a, ap)); T3 = sp.simplify(A3 - C3) == 0 and r3.free_symbols == set()   # fix: a > 0 (1st run could not simplify sqrt(a^8))
print(f'T3: A/a^2 = C/a^2 = {r3} (with a > 0). Departure D1: frozen text said (a^2/8)(h\'^2 - ...), the per-h_ij convention; for h_xx = -h_yy = h, (1/8) h_ij\'h_ij\' = (1/4) h\'^2, so 1/4 is the standard value')
print('T3:', 'PASS' if T3 and r3 == sp.Rational(1, 4) else 'FAIL')
T3 = T3 and r3 == sp.Rational(1, 4)
k20 = 2 * sp.pi * 20 / 2.99792458e8; D = 3.0857e25
for m2, foot in [(1.1e-57, 'canonical'), (1.7e-57, 'alt')]:
    print(f'printed: AC9 tensor mass {m2:.1e} m^-2 ({foot}): phase shift over 1 Gpc at 20 Hz = {float(D * m2 / (2 * k20)):.1e} rad')
print('WORD:', 'VOID' if not (T2 and T3) else ('XI = 1' if T1 else 'XI != 1'))
print('kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
