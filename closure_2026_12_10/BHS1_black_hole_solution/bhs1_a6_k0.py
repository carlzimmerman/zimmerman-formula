"""BHS1 A6 K0: sympy differentiates the same jet density as BHS1/Variations.lean (Ldens) along each slot line and
compares with the Lean variation formulas, term by term. Jets: seeded random rationals (exact), sqrt kept symbolic,
differences evaluated to 60 digits. Background values on the PG Schwarzschild-de Sitter chart checked symbolically.
Carl's decision (2026-12-10). Information only."""
import json, random, sys
import sympy as sp

MUT = '--mutate' in sys.argv
random.seed(20261210)
R = lambda: sp.Rational(random.randint(-9, 9), random.randint(5, 13))
eps = sp.Symbol('eps')
mu, gam, K, w0, w2, f0, f1, f2, lam0 = sp.Rational(7, 5), sp.Rational(3, 4), sp.Rational(5, 2), sp.Rational(1, 3), \
    sp.Rational(2, 7), sp.Rational(-3, 11), sp.Rational(5, 9), sp.Rational(4, 13), sp.Rational(-2, 7)
W = lambda x: w0 + w2 * x**2          # W'(0) = 0
F = lambda x: f0 + f1 * x + f2 * x**2  # F'(0) = f1
rng = range(4)

def det4(G): return sp.Matrix(G).det(method='berkowitz')
def gl(G):
    M = sp.Matrix(G); return (M.adjugate() / M.det())  # g_ab = cof(G)_ba / det G (adjugate = cof^T)
def Ldens(G, dG, T1, T2, P, dP, lam):
    g = gl(G); Sg = 1 / sp.sqrt(-det4(G))
    dgl = [[[-sum(g[a, d] * dG[c][d][e] * g[e, b] for d in rng for e in rng) for b in rng] for a in rng] for c in rng]
    Gm = [[[sum(G[a][d] * (dgl[b][d][c] + dgl[c][d][b] - dgl[d][b][c]) for d in rng) / 2 for c in rng] for b in rng]
          for a in rng]
    Q = sp.sqrt(-sum(G[a][b] * T1[a] * T1[b] for a in rng for b in rng))
    nl = [-T1[a] / Q for a in rng]
    nu = [sum(G[a][b] * nl[b] for b in rng) for a in rng]
    dQ = [-(sum(dG[a][c][d] * T1[c] * T1[d] for c in rng for d in rng) +
            sum(G[c][d] * (T2[a][c] * T1[d] + T1[c] * T2[a][d]) for c in rng for d in rng)) / (2 * Q) for a in rng]
    dnl = [[-T2[a][b] / Q + T1[b] * dQ[a] / Q**2 for b in rng] for a in rng]
    A = [sum(nu[a] * (dnl[a][m] - sum(Gm[c][a][m] * nl[c] for c in rng)) for a in rng) for m in rng]
    Pi = sum(G[b][c] * (dP[b][c] - sum(Gm[d][b][c] * P[d] for d in rng)) for b in rng for c in rng) - \
        sum(G[b][c] * P[b] * A[c] for b in rng for c in rng)
    Pn2 = sum(G[a][b] * P[a] * P[b] for a in rng for b in rng)
    Wt = w0 + w2 * K**2 * Pn2       # W(K|P|) with W = w0 + w2 x^2, written without the kink
    return Sg * (mu**2 * (Q - 1)**2 / (2 * K) + sum(G[a][b] * P[a] * A[b] for a in rng for b in rng) - Wt
                 - gam * F(Pi) + lam * sum(nu[a] * P[a] for a in rng)), dict(g=g, Sg=Sg, Gm=Gm, Q=Q, nu=nu, A=A)

def rand_jet(general_P):
    # Lorentzian inverse metric near diag(-1,1,1,1), symmetric (Lean's slot theorems do not need symmetry; K0 uses it
    # for the frozen G^mn T_n form of the clock variation)
    G = [[(-1 if a == b == 0 else (1 if a == b else 0)) + R() / 6 for b in rng] for a in rng]
    for a in rng:
        for b in range(a): G[a][b] = G[b][a]
    dG = [[[R() for b in rng] for a in rng] for c in rng]
    T1 = [1 + R() / 5] + [R() / 5 for _ in range(3)]
    T2 = [[R() for b in rng] for a in rng]
    P = [R() for _ in rng] if general_P else [0] * 4
    dP = [[R() for b in rng] for a in rng] if general_P else [[0] * 4 for _ in rng]
    return G, dG, T1, T2, P, dP, lam0

def num(x): return sp.N(x, 60)
out, worst = [], 0
def rec(name, lean, sym):
    global worst
    d = abs(num(lean - sym)); worst = max(worst, d)
    out.append(dict(slot=name, lean=str(num(lean))[:30], sympy=str(num(sym))[:30], diff=str(sp.N(d, 5))))

E = [[R() for b in rng] for a in rng]
for trial in range(2):
    # (1) mu_K sector at ANY jet (P != 0 allowed: only the mu_K term is compared)
    G, dG, T1, T2, P, dP, lam = rand_jet(True)
    def Lmu(G_, T_):
        Sg = 1 / sp.sqrt(-det4(G_)); Q = sp.sqrt(-sum(G_[a][b] * T_[a] * T_[b] for a in rng for b in rng))
        return Sg * mu**2 * (Q - 1)**2 / (2 * K)
    Gl = [[G[a][b] + eps * E[a][b] for b in rng] for a in rng]
    sym = sp.diff(Lmu(Gl, T1), eps).subs(eps, 0)
    g = gl(G); Sg = 1 / sp.sqrt(-det4(G)); Q = sp.sqrt(-sum(G[a][b] * T1[a] * T1[b] for a in rng for b in rng))
    jac = (sp.Rational(1, 2) if MUT else -sp.Rational(1, 2))
    lean = Sg * sum(E[m][n] * (-(mu**2 * (Q - 1) * T1[m] * T1[n] / (2 * K * Q)) + jac * g[n, m] * (mu**2 * (Q - 1)**2 / (2 * K)))
                    for m in rng for n in rng)
    rec(f't{trial} mu_metric_var', lean, sym)
    symJ = sp.diff(1 / sp.sqrt(-det4(Gl)), eps).subs(eps, 0)
    rec(f't{trial} Sg_line (Jacobi)', jac * Sg * sum(g[n, m] * E[m][n] for m in rng for n in rng), symJ)
    for m in rng:
        Tl = [T1[a] + (eps if a == m else 0) for a in rng]
        sym = sp.diff(Lmu(G, Tl), eps).subs(eps, 0)
        lean = -(Sg * (mu**2 / K) * ((Q - 1) / Q) * sum((G[m][n] + G[n][m]) / 2 * T1[n] for n in rng))
        rec(f't{trial} mu_clock_var m={m}', lean, sym)
    # (2) full density at P = 0, dP = 0
    G, dG, T1, T2, P, dP, lam = rand_jet(False)
    L0, aux = Ldens(G, dG, T1, T2, P, dP, lam)
    g, Sg, Gm, Q, nu, A = aux['g'], aux['Sg'], aux['Gm'], aux['Q'], aux['nu'], aux['A']
    Gl = [[G[a][b] + eps * E[a][b] for b in rng] for a in rng]
    sym = sp.diff(Ldens(Gl, dG, T1, T2, P, dP, lam)[0], eps).subs(eps, 0)
    lean = Sg * sum(E[m][n] * (-(mu**2 * (Q - 1) * T1[m] * T1[n] / (2 * K * Q)) -
                               sp.Rational(1, 2) * g[n, m] * (mu**2 * (Q - 1)**2 / (2 * K) - W(0) - gam * F(0)))
                    for m in rng for n in rng)
    rec(f't{trial} var_G', lean, sym)
    for c in rng:
        dGl = [[[dG[c_][a][b] + (eps * E[a][b] if c_ == c else 0) for b in rng] for a in rng] for c_ in rng]
        rec(f't{trial} var_dG c={c}', 0, sp.diff(Ldens(G, dGl, T1, T2, P, dP, lam)[0], eps).subs(eps, 0))
    for m in rng:
        Tl = [T1[a] + (eps if a == m else 0) for a in rng]
        lean = -(Sg * (mu**2 / K) * ((Q - 1) / Q) * sum((G[m][n] + G[n][m]) / 2 * T1[n] for n in rng))
        rec(f't{trial} var_T1 m={m}', lean, sp.diff(Ldens(G, dG, Tl, T2, P, dP, lam)[0], eps).subs(eps, 0))
    for a in (0, 2):
        for b in (1, 3):
            T2l = [[T2[a_][b_] + (eps if (a_, b_) == (a, b) else 0) for b_ in rng] for a_ in rng]
            rec(f't{trial} var_T2 ab={a}{b}', 0, sp.diff(Ldens(G, dG, T1, T2l, P, dP, lam)[0], eps).subs(eps, 0))
    gs = -1 if MUT else 1
    for c in rng:
        Pl = [eps if d == c else 0 for d in rng]
        sym = sp.diff(Ldens(G, dG, T1, T2, Pl, dP, lam)[0], eps).subs(eps, 0)
        lean = Sg * (sum(G[c][b] * A[b] for b in rng) + lam * nu[c] +
                     gs * gam * f1 * (sum(G[a][b] * Gm[c][a][b] for a in rng for b in rng) + sum(G[c][b] * A[b] for b in rng)))
        rec(f't{trial} var_P c={c}', lean, sym)
    for b in (0, 1, 3):
        for c in (0, 2):
            dPl = [[(eps if (b_, c_) == (b, c) else 0) for c_ in rng] for b_ in rng]
            rec(f't{trial} var_dP bc={b}{c}', -(gam * Sg * f1 * G[b][c]),
                sp.diff(Ldens(G, dG, T1, T2, P, dPl, lam)[0], eps).subs(eps, 0))
    rec(f't{trial} var_lam', 0, sp.diff(Ldens(G, dG, T1, T2, P, dP, lam + eps)[0], eps).subs(eps, 0))

# (3) background: PG SdS chart, symbolic in r, theta, M, Lam (s = +1 and -1)
r, th, Mm, Lm = sp.symbols('r theta M Lambda', positive=True)
bg = {}
def z(e):  # sqrt((Lam r^3 + 6M)^2) = Lam r^3 + 6M for positive symbols (sympy leaves the perfect square unsimplified)
    return sp.simplify(sp.simplify(e).subs(sp.sqrt(Lm**2 * r**6 + 12 * Lm * Mm * r**3 + 36 * Mm**2), Lm * r**3 + 6 * Mm))
for s in (1, -1):
    v = s * sp.sqrt(2 * Mm / r + Lm * r**2 / 3)
    x = [sp.Symbol('T'), r, th, sp.Symbol('phi')]
    gm = sp.Matrix([[-(1 - v**2), v, 0, 0], [v, 1, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2 * sp.sin(th)**2]])
    Gi = sp.simplify(gm.inv())
    Sg = sp.sqrt(-sp.simplify(gm.det()))
    Gam = [[[sp.simplify(sum(Gi[a, d] * (sp.diff(gm[d, c], x[b]) + sp.diff(gm[d, b], x[c]) - sp.diff(gm[b, c], x[d]))
                             for d in rng) / 2) for c in rng] for b in rng] for a in rng]
    nl = [-1, 0, 0, 0]; nu = [sum(Gi[a, b] * nl[b] for b in rng) for a in rng]
    A = [sp.simplify(sum(nu[a] * (-sum(Gam[c][a][m] * nl[c] for c in rng)) for a in rng)) for m in rng]
    Q = sp.sqrt(-Gi[0, 0])
    div = [z(sum(sp.diff(r**2 * sp.sin(th) * Gi[b, c], x[b]) for b in rng) +
                       r**2 * sp.sin(th) * sum(Gi[a, b] * Gam[c][a][b] for a in rng for b in rng)) for c in rng]
    # ELP on the background = Sg[(1+gam F'0) G^cb A_b + gam F'0 G^ab Gam^c_ab] - sum_b d_b(-gam F'0 Sg G^bc)
    ELP = [z(r**2 * sp.sin(th) * (sum(Gi[c, b] * A[b] for b in rng) * (1 + gam * f1) +
                                            gam * f1 * sum(Gi[a, b] * Gam[c][a][b] for a in rng for b in rng)) +
                       gam * f1 * sum(sp.diff(r**2 * sp.sin(th) * Gi[b, c], x[b]) for b in rng)) for c in rng]
    bg[s] = dict(Q=str(sp.simplify(Q)), sqrt_minus_g=str(sp.simplify(Sg)), A=[str(a) for a in A],
                 div_identity=[str(d) for d in div], ELP=[str(e) for e in ELP])
ok_bg = all(bg[s]['Q'] == '1' and all(a == '0' for a in bg[s]['A']) and all(d == '0' for d in bg[s]['div_identity'])
            and all(e == '0' for e in bg[s]['ELP']) for s in bg)
res = dict(mutate=MUT, worst_abs_diff=str(sp.N(worst, 5)), n_compared=len(out), slots=out, background=bg,
           background_ok=ok_bg, K0_PASS=bool((worst < sp.Float('1e-40')) and ok_bg))
for o in out: print(f"{o['slot']:28s} lean {o['lean']:>32s}  sympy {o['sympy']:>32s}  diff {o['diff']}")
print('background', json.dumps(bg, indent=1))
print('worst |diff|', res['worst_abs_diff'], ' background_ok', ok_bg, ' K0_PASS' if res['K0_PASS'] else ' K0_FAIL')
json.dump(res, open(sys.argv[0].replace('.py', '_MUTATE.json' if MUT else '.json'), 'w'), indent=1)
