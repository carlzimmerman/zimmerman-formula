"""BHS1 K1: Einstein-aether reduced Lagrangian (mostly plus, Jacobson conventions)
L = sqrt(-g) [R - K^{ab}_{mn} D_a u^m D_b u^n],  K = c1 g^ab g_mn + c2 d^a_m d^b_n + c3 d^a_n d^b_m - c4 u^a u^b g_mn
Static spherical, diagonal metric (A, B), unit aether u_mu = (-e^A cosh psi, e^B sinh psi, 0, 0).
Check BBM 2012 c123 = 0 closed form (frozen, from memory); MUTATE M1: c14 -> -c14 inside r_u.
"""
import json, os, sympy as sp
from sympy.calculus.euler import euler_equations
r, t, th, ph = sp.symbols('r t theta phi', positive=True)
A = sp.Function('A')(r); B = sp.Function('B')(r); psi = sp.Function('psi')(r)
c1, c2, c3, c4 = sp.symbols('c1 c2 c3 c4')
X = [t, r, th, ph]
g = sp.diag(-sp.exp(2*A), sp.exp(2*B), r**2, r**2*sp.sin(th)**2)
gi = g.inv()
n = 4
G = [[[sp.simplify(sum(gi[l, m]*(sp.diff(g[m, i], X[k]) + sp.diff(g[m, k], X[i]) - sp.diff(g[i, k], X[m])) for m in range(n))/2)
       for k in range(n)] for i in range(n)] for l in range(n)]
Ric = sp.zeros(n)
for i in range(n):
    for k in range(n):
        Ric[i, k] = sp.simplify(sum(sp.diff(G[l][i][k], X[l]) - sp.diff(G[l][i][l], X[k])
                     + sum(G[l][l][m]*G[m][i][k] - G[l][k][m]*G[m][i][l] for m in range(n)) for l in range(n)))
Rs = sp.simplify(sum(gi[i, k]*Ric[i, k] for i in range(n) for k in range(n)))
ulow = [-sp.exp(A)*sp.cosh(psi), sp.exp(B)*sp.sinh(psi), 0, 0]
uup = [sum(gi[m, k]*ulow[k] for k in range(n)) for m in range(n)]
# D_a u^m
Du = [[sp.diff(uup[m], X[a]) + sum(G[m][a][l]*uup[l] for l in range(n)) for m in range(n)] for a in range(n)]
gl = g
term = 0
for a in range(n):
    for b in range(n):
        for m in range(n):
            for nn in range(n):
                Kab = (c1*gi[a, b]*gl[m, nn] + c2*(1 if a == m else 0)*(1 if b == nn else 0)
                       + c3*(1 if a == nn else 0)*(1 if b == m else 0) - c4*uup[a]*uup[b]*gl[m, nn])
                if Kab != 0:
                    term += Kab*Du[a][m]*Du[b][nn]
term = sp.simplify(term)
L = r**2*sp.exp(A + B)*(Rs - term)
EL = [e.lhs for e in euler_equations(L, [A, B, psi], r)]

def check(c14v, c14_in_ru, c1v=sp.Rational(1, 5), c2v=sp.Rational(1, 7), r0=sp.Integer(1)):
    c3v = -c1v - c2v
    c4v = c14v - c1v
    ru = r0/2*((1 - c14_in_ru)**sp.Rational(-1, 2) - 1)
    e = 1 - r0/r - ru*(ru + r0)/r**2
    uchi = -(1 - r0/(2*r))
    schi = (r0/2 + ru)/r
    Af = sp.log(e)/2; Bf = -sp.log(e)/2
    # -e^A cosh psi = u.chi ; e^A sinh psi = s.chi (sign: aether flows in; residual checked for both signs)
    out = {}
    for sg in [1, -1]:
        psif = sp.asinh(sg*schi/sp.sqrt(e))
        res = []
        for E in EL:
            reps = {}
            for k in range(4, 0, -1):
                reps[sp.diff(A, r, k)] = sp.diff(Af, r, k); reps[sp.diff(B, r, k)] = sp.diff(Bf, r, k)
                reps[sp.diff(psi, r, k)] = sp.diff(psif, r, k)
            v = E.subs({c1: c1v, c2: c2v, c3: c3v, c4: c4v}).subs(reps).subs({A: Af, B: Bf, psi: psif})
            vals = [float(sp.N(v.subs(r, rv), 30)) for rv in [sp.Rational(3, 1), sp.Rational(7, 2), sp.Rational(11, 1)]]
            res.append(vals)
        # consistency of cosh: (u.chi)^2 = e cosh^2
        cons = sp.simplify(uchi**2 - e - schi**2)
        out['sign%+d' % sg] = {'EL_residuals_r=3,3.5,11': res, 'uchi2_minus_e_minus_schi2': str(cons)}
    return out

res = {}
for c14v in [sp.Rational(3, 4), sp.Rational(5, 9)]:
    res['K1 c14=%s' % c14v] = check(c14v, c14v)
    res['M1 c14=%s (r_u with -c14)' % c14v] = check(c14v, -c14v)
# K0 within the aether code: c_i = 0 -> Schwarzschild with any psi? residuals of A,B with psi = 0
res['K0 c_i=0'] = check(sp.Integer(0), sp.Integer(0), c1v=0, c2v=0)
for k, v in res.items():
    print(k, json.dumps(v))
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bhs1_k1.json'), 'w'), indent=1)
