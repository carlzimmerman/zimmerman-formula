"""BHS1 A5 K0: sympy vs the Lean statement (BHS1/Covariant.lean), term by term.

(a) independent sympy curvature of the PG chart with general v(r);
(b) Lean tables parsed from the .lean source and differenced entry by entry;
(c) SdS substitution (G + Lam g = 0) and the wrong-f mutation;
(d) covariant Euler-Lagrange form of (A) at P = 0, lambda = 0 (the named premise's content):
    mu_K term by exact differentiation in symbolic g^mn and d_mT; the sqrt(-g) variation; the P sector's
    linearity in the P jets; and the P equation by sympy euler_equations on a 4-D static chart with an
    ACCELERATED clock (A != 0), so the gamma_L F'(0) A term is tested with a nonzero A.
"""
import re, json, random, sys, os
import sympy as sp

LEAN = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'fable_independent_2026', 'lean_2026',
                    'BHS1', 'Covariant.lean')
out = {}
T, r, th, ph = sp.symbols('T r theta phi')
X = [T, r, th, ph]
vf = sp.Function('v')(r)
g = sp.Matrix([[-(1 - vf**2), vf, 0, 0], [vf, 1, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2*sp.sin(th)**2]])
gi = g.inv().applyfunc(sp.simplify)
Gam = [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, c], X[b]) + sp.diff(g[d, b], X[c]) - sp.diff(g[b, c], X[d]))
                         for d in range(4))/2) for c in range(4)] for b in range(4)] for a in range(4)]
Ric = sp.Matrix(4, 4, lambda b, c: sp.simplify(
    sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c]) for a in range(4)) +
    sum(Gam[a][a][e]*Gam[e][b][c] - Gam[a][c][e]*Gam[e][b][a] for a in range(4) for e in range(4))))
Rs = sp.simplify(sum(gi[b, c]*Ric[b, c] for b in range(4) for c in range(4)))
Lam = sp.Symbol('Lam')
E = (Ric - Rs*g/2 + Lam*g).applyfunc(sp.simplify)

v, v1, v2, S, C = sp.symbols('v v1 v2 S C')
def tosym(e):
    e = sp.sympify(e).subs(sp.Derivative(vf, (r, 2)), v2).subs(sp.Derivative(vf, r), v1).subs(vf, v)
    e = sp.expand_trig(e.subs(sp.tan(th), sp.sin(th)/sp.cos(th)))
    return e.subs({sp.sin(th): S, sp.cos(th): C})
def trigzero(d):
    # zero modulo sin^2 + cos^2 = 1 (the tables use S, C as independent letters)
    n = sp.numer(sp.together(d))
    return sp.reduced(sp.expand(n), [S**2 + C**2 - 1], S, C)[1] == 0
sym = {
    'gcf': [[tosym(g[a, b]) for b in range(4)] for a in range(4)],
    'gicf': [[tosym(gi[a, b]) for b in range(4)] for a in range(4)],
    'dgr': [[tosym(sp.diff(g[a, b], r)) for b in range(4)] for a in range(4)],
    'dgt': [[tosym(sp.diff(g[a, b], th)) for b in range(4)] for a in range(4)],
    'Gcf': [[[tosym(Gam[a][b][c]) for c in range(4)] for b in range(4)] for a in range(4)],
    'dGr': [[[tosym(sp.diff(Gam[a][b][c], r)) for c in range(4)] for b in range(4)] for a in range(4)],
    'dGt': [[[tosym(sp.diff(Gam[a][b][c], th)) for c in range(4)] for b in range(4)] for a in range(4)],
    'Riccf': [[tosym(Ric[a, b]) for b in range(4)] for a in range(4)],
    'Rscf': tosym(Rs),
    'Ecf': [[tosym(E[a, b]) for b in range(4)] for a in range(4)],
}

# (b) parse the Lean tables
src = open(LEAN).read()
def lean_table(name):
    m = re.search(r'^def %s \([^\n]*?:= (.*)$' % name, src, re.M)
    t = m.group(1)
    t = t.replace('Real.sin θ', 'S').replace('Real.cos θ', 'C').replace('v1 r', 'v1').replace('v2 r', 'v2')
    t = t.replace('v r', 'v').replace('⁻¹', '**(-1)').replace('^', '**').replace('![', '[')
    t = re.sub(r'\((-?\d+):ℝ\)', r'(\1)', t)
    return eval(t, {'v': v, 'v1': v1, 'v2': v2, 'S': S, 'C': C, 'r': r, 'Lam': Lam})
def flat(t, pre=()):
    if isinstance(t, list):
        for i, x in enumerate(t):
            yield from flat(x, pre + (i,))
    else:
        yield pre, t
print('== (b) Lean tables vs sympy, entry by entry (nonzero entries printed) ==')
maxdiff = {}
for name in ['gcf', 'gicf', 'dgr', 'dgt', 'Gcf', 'dGr', 'dGt', 'Riccf', 'Rscf', 'Ecf']:
    L = lean_table(name)
    Sy = sym[name]
    worst = 0
    pairs = list(zip(flat(L), flat(Sy))) if isinstance(L, list) else [(((), L), ((), Sy))]
    for (idx, le), (_, se) in pairs:
        d = sp.simplify(sp.sympify(le) - se)
        if d != 0 and trigzero(d):
            d = '0 (mod sin^2+cos^2=1)'
        elif d != 0:
            worst = 1
        if se != 0 or le != 0:
            print('%-6s %-10s lean: %-45s sympy: %-45s diff: %s' % (name, idx, sp.factor(le), sp.factor(se), d))
    maxdiff[name] = worst
    print('%s: %d entries, symbolic differences nonzero: %d' % (name, len(pairs), worst))
out['tables_nonzero_diff'] = maxdiff

# (c) SdS and the wrong-f mutation
M, s = sp.symbols('M s')
def sds(Lv):
    vv = s*sp.sqrt(2*M/r + Lv*r**2/3)
    return E.subs(sp.Derivative(vf, (r, 2)), sp.diff(vv, r, 2)).subs(sp.Derivative(vf, r), sp.diff(vv, r)).subs(vf, vv)
Es = sds(Lam).subs(s**2, 1).applyfunc(lambda e: sp.simplify(e.subs(s, 1)))
Esm = sds(Lam).subs(s, -1).applyfunc(sp.simplify)
print('== (c) SdS: G + Lam g (s = +1):', Es.tolist(), ' (s = -1):', Esm.tolist())
Emut = sds(sp.Rational(3, 2)*Lam).subs(s, 1).applyfunc(sp.simplify)
print('   MUTATE wrong f (3 Lam/2 in v): E_TT =', sp.factor(Emut[0, 0]), ' E_thth =', sp.factor(Emut[2, 2]))
out['sds_zero'] = bool(Es == sp.zeros(4) and Esm == sp.zeros(4))
out['mutate_wrong_f_nonzero'] = bool(Emut != sp.zeros(4))

# (d1) mu_K term: L_mu = mu^2 (Q-1)^2/(2K), Q = sqrt(-g^ab T_a T_b)
print('== (d1) mu_K variations from the action (exact partial derivatives) ==')
mu, K, gam = sp.symbols('mu K gamma')
GI = sp.Matrix(4, 4, lambda a, b: sp.Symbol('gi%d%d' % (a, b)))
Ta = sp.symbols('T0:4')
Q = sp.sqrt(-sum(GI[a, b]*Ta[a]*Ta[b] for a in range(4) for b in range(4)))
Lmu = mu**2*(Q - 1)**2/(2*K)
ok = True
for m in range(4):
    for n in range(4):
        sy = sp.diff(Lmu, GI[m, n])
        le = -mu**2*(Q - 1)/(2*K*Q)*Ta[m]*Ta[n]       # Lean Eg's mu term
        if sp.simplify(sy - le) != 0: ok = False
print('   dL_mu/dg^01  sympy:', sp.simplify(sp.diff(Lmu, GI[0, 1])))
print('   Lean Eg mu term: -mu^2 (Q-1)/(2 K Q) T_m T_n ; all 16 components equal:', ok)
okJ = True
for m in range(4):
    sy = sp.diff(Lmu, Ta[m])
    le = -mu**2/K*(Q - 1)/Q*sum(GI[m, n]*Ta[n] for n in range(4))   # = -(mu^2/K) J^m (symmetric g^mn)
    d = sp.simplify((sy - le).subs({GI[1, 0]: GI[0, 1], GI[2, 0]: GI[0, 2], GI[3, 0]: GI[0, 3], GI[2, 1]: GI[1, 2],
                                     GI[3, 1]: GI[1, 3], GI[3, 2]: GI[2, 3]}))
    if d != 0: okJ = False
print('   dL_mu/d(d_mT) = -(mu^2/K) J^m with J^m = (Q-1)/Q g^mn d_nT (Lean Jc): all 4 equal (symmetric g^mn):', okJ)
out['mu_metric_ok'] = ok; out['mu_clock_ok'] = okJ
# sqrt(-g) variation at a random point of the PG chart
random.seed(5)
eps = sp.Symbol('eps')
vals = {vf: sp.Rational(3, 7), r: sp.Rational(5, 2), th: sp.Rational(7, 10)}
g0 = g.subs(vals); gi0 = gi.subs(vals)
Ed = sp.Matrix(4, 4, lambda a, b: 0)
for a in range(4):
    for b in range(a, 4):
        q = sp.Rational(random.randint(-9, 9), 7); Ed[a, b] = q; Ed[b, a] = q
lhs = sp.diff(sp.sqrt(-((gi0 + eps*Ed).inv()).det()), eps).subs(eps, 0)
rhs = -sp.Rational(1, 2)*sp.sqrt(-g0.det())*sum(g0[a, b]*Ed[a, b] for a in range(4) for b in range(4))
print('   d sqrt(-g) = -(1/2) sqrt(-g) g_mn dg^mn at a chart point: lhs', sp.N(lhs, 20), ' rhs', sp.N(rhs, 20))
out['sqrtg_var_diff'] = float(abs(sp.N(lhs - rhs, 30)))

# (d2) P sector linearity in the P jets (generic symbols)
print('== (d2) P sector: Pi and P.A linear homogeneous in the P jets (generic metric, Christoffels, A) ==')
Pc = sp.symbols('P0:4'); dP = sp.Matrix(4, 4, lambda a, b: sp.Symbol('dP%d%d' % (a, b)))   # dP[b,a] = d_b P_a
Gs = [[[sp.Symbol('G%d%d%d' % (c, min(a, b), max(a, b))) for b in range(4)] for a in range(4)] for c in range(4)]
Aa = sp.symbols('A0:4'); lam_ = sp.Symbol('lam')
Pi = sum(GI[a, b]*(dP[a, b] - sum(Gs[c][a][b]*Pc[c] for c in range(4))) for a in range(4) for b in range(4)) - \
    sum(GI[a, b]*Pc[a]*Aa[b] for a in range(4) for b in range(4))
k = sp.Symbol('k')
scale = {**{p: k*p for p in Pc}, **{dP[a, b]: k*dP[a, b] for a in range(4) for b in range(4)}}
lin = sp.simplify(Pi.subs(scale, simultaneous=True) - k*Pi) == 0
print('   Pi(k P, k dP) = k Pi(P, dP):', lin, '; so at P = 0: Pi = 0, L_P = -W(0) - gamma F(0), and every metric /'
      ' clock variation of a P term carries a P jet (zero), leaving -(1/2) g_mn (-W(0) - gamma F(0)) in Eg')
out['Pi_linear'] = bool(lin)

# (d3) P equation from euler_equations on a 4-D static chart with an accelerated clock (A_r = f'/(2f) != 0)
print('== (d3) P equation by euler_equations, static chart -f dt^2 + dr^2/f + r^2 dOmega^2, clock T = t ==')
t = sp.Symbol('t'); Y = [t, r, th, ph]
f = sp.Function('f')(r)
gs = sp.diag(-f, 1/f, r**2, r**2*sp.sin(th)**2); gsi = gs.inv()
sq = r**2*sp.sin(th)                     # sqrt(-g) on 0 < theta < pi
Gm = [[[sp.simplify(sum(gsi[a, d]*(sp.diff(gs[d, c], Y[b]) + sp.diff(gs[d, b], Y[c]) - sp.diff(gs[b, c], Y[d]))
                       for d in range(4))/2) for c in range(4)] for b in range(4)] for a in range(4)]
nlow = [-sp.sqrt(f), 0, 0, 0]            # n_a = -d_aT/Q, Q = 1/sqrt(f)
nup_ = [sum(gsi[a, b]*nlow[b] for b in range(4)) for a in range(4)]
Acc_ = [sp.simplify(sum(nup_[a]*(sp.diff(nlow[m], Y[a]) - sum(Gm[c][a][m]*nlow[c] for c in range(4))) for a in range(4)))
        for m in range(4)]
print('   clock acceleration A_m =', Acc_)
p = [sp.Function('p%d' % a)(*Y) for a in range(4)]
lamf = sp.Function('lam')(r); Ff = sp.Function('F')
divP = sum(sp.diff(sq*sum(gsi[a, b]*p[b] for b in range(4)), Y[a]) for a in range(4))/sq
PdotA = sum(gsi[a, b]*p[a]*Acc_[b] for a in range(4) for b in range(4))
PiS = divP - PdotA
Ldens = sq*(PdotA - gam*Ff(PiS) + lamf*sum(nup_[a]*p[a] for a in range(4)))
eqs = sp.euler_equations(Ldens, p, Y)
zero = {pp: 0 for pp in p}
okP = True
for a, eq in enumerate(eqs):
    lhs = eq.lhs.doit()
    lhs = lhs.subs({sp.Derivative(pp, *vars_): 0 for pp in p for vars_ in [(y,) for y in Y] + [(y1, y2) for y1 in Y for y2 in Y]})
    lhs = sp.simplify(lhs.subs(zero).doit())
    Fp0 = sp.Subs(sp.Derivative(Ff(sp.Symbol('_x')), sp.Symbol('_x')), sp.Symbol('_x'), 0)
    pred = sq*sum(gsi[a, b]*(Acc_[b] + lamf*nlow[b] + gam*sp.Derivative(Ff(sp.Symbol('y')), sp.Symbol('y')).subs(sp.Symbol('y'), 0)*Acc_[b]) for b in range(4))
    print('   EL_p%d at P = 0: sympy %s' % (a, lhs))
    print('             Lean EP (raised, x sqrt(-g)): %s' % sp.simplify(pred))
    d = sp.simplify(lhs - pred)
    if d != 0:
        # compare via a numeric F with F'(0) = 7/5
        Fn = sp.Lambda(sp.Symbol('z'), sp.Rational(7, 5)*sp.Symbol('z') + sp.Symbol('z')**2)
        dn = sp.simplify((lhs - pred).replace(Ff, Fn).doit())
        print('             difference (generic F):', d, '| with F(z) = 7z/5 + z^2:', dn)
        if dn != 0: okP = False
out['P_equation_ok'] = okP
print('== verdict K0:', 'PASS' if (not any(maxdiff.values()) and out['sds_zero'] and ok and okJ and lin and okP
                                    and out['sqrtg_var_diff'] < 1e-25 and out['mutate_wrong_f_nonzero']) else 'FAIL')
out['K0'] = 'PASS' if (not any(maxdiff.values()) and out['sds_zero'] and ok and okJ and lin and okP) else 'FAIL'
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bhs1_a5_k0.json'), 'w'), indent=1)
