"""BHS1 A4 K0: the Lean module BHS1/Reduced.lean transcribed term by term into sympy and checked against the
covariant construction of A3 (bhs1_a3.py part 1, q = 1).
(a) Lean Rj == sympy Ricci scalar on the ansatz (symbolic); (b2) EL of dX/dr vanish identically.  (b) eh_total_derivative: r^2 e^{A+B} R = L1 + dX/dr,
X = -2 r^2 e^{A-B} A' (symbolic).  (c) Lean sig == covariant sigma, (d) Lean Pij == covariant Pi, (e) Lean ell ==
A3's Lagrangian - dX/dr/(4K): all at random jets, 40 digits.  (f) Lean slot formulas (ell0_da, ell0_db, ell0_db1,
ell_dp) == sympy partial derivatives at random background-type points.  (g) the four EL expressions of the Lean
Lagrangian (sympy euler_equations) on SdS + Painleve clock, F = F0 + F1 x + F2 x^2 + F3 x^3, W = w1 p + w2 p^2 +
w3 p^3: zero when F0 = F1 = w1 = 0 at 40 digits on a grid; nonzero for the mutants F0 = 3/7 (M-a) and a background
with Lambda' = 3 Lambda / 2 (M-b).  Usage: python3 bhs1_a4_k0.py
"""
import sys, json, random, sympy as sp
from sympy.calculus.euler import euler_equations
P_ = lambda *a: (print(*a), sys.stdout.flush())
src = open('bhs1_a3.py').read().split('# ---------- (1) reduced Lagrangian ----------')[0]
src = src.replace("MUT = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'", "MUT = False")
exec(src)
out = {}
X_ = [t, r, th, ph]
g = sp.diag(-sp.exp(2*A), sp.exp(2*B), r**2, r**2*sp.sin(th)**2)
gi, G = chris(g, X_)
_, Rs = ricci_scalar(g, gi, G, X_)
Q = sp.sqrt(sp.exp(-2*A) - H**2*sp.exp(-2*B))
u = [-1/Q, -H/Q, 0, 0]
acc = accel(gi, G, u, X_)
sigma = sp.simplify(acc[1]*Q/(sp.exp(B)*sp.exp(-A)))
er_c = 1/sp.sqrt(sp.exp(2*B) - sp.exp(2*A)*H**2)
Pi_c = sp.diff(r**2*sp.exp(A + B)*p*er_c, r)/(r**2*sp.exp(A + B)) - p*sigma
x = sp.Symbol('x')
w1 = sp.Symbol('w1'); F0, F1, F2, F3 = sp.symbols('F0 F1 F2 F3')
Fpoly = lambda z: F0 + F1*z + F2*z**2 + F3*z**3
Wpoly = lambda z: w1*z + w2*z**2 + w3*z**3
L_A3 = r**2*sp.exp(A + B)*(Rs/(4*K) - Lam/(2*K) + muK**2*(Q - 1)**2/(2*K) + p*sigma - Wpoly(p)) \
    - r**2*sp.exp(A + B)*gam*Fpoly(Pi_c)

# ---- Lean transcription (BHS1/Reduced.lean, names kept) ----
a_, a1, a2, b_, b1, h_, h1, p_, p1 = sp.symbols('a a1 a2 b b1 h h1 p p1', real=True)
E = sp.exp
L_Qf = lambda a, b, h: sp.sqrt(E(-2*a) - h**2*E(-2*b))
L_sig = lambda a, a1, b, b1, h, h1: (sp.sqrt((E(2*b) - h**2*E(2*a))*E(-2*a - 2*b)) *
    (E(2*b)*a1 - h**2*E(2*a)*b1 + h*E(2*a)*h1)*E(a + b)/(E(2*b) - h**2*E(2*a))**2)
L_er = lambda a, b, h: 1/sp.sqrt(E(2*b) - E(2*a)*h**2)
L_er1 = lambda a, a1, b, b1, h, h1: -(E(2*b)*b1 - E(2*a)*a1*h**2 - E(2*a)*h*h1)/sp.sqrt(E(2*b) - E(2*a)*h**2)**3
L_Pij = lambda r, a, a1, b, b1, h, h1, p, p1: (p1*L_er(a, b, h) + p*(L_er(a, b, h)*(2/r + a1 + b1)
    + L_er1(a, a1, b, b1, h, h1)) - p*L_sig(a, a1, b, b1, h, h1))
L_L1 = lambda r, a, b, b1: 2*(2*r*b1 + E(2*b) - 1)*E(a - b)
L_Rj = lambda r, a, a1, a2, b, b1: 2*(-r**2*a1**2 + r**2*a1*b1 - r**2*a2 - 2*r*a1 + 2*r*b1 + E(2*b) - 1)*E(-2*b)/r**2
def L_ell(r, a, a1, b, b1, h, h1, p, p1, Fz=Fpoly, Wz=Wpoly):
    return (L_L1(r, a, b, b1)/(4*K) - r**2*E(a + b)*Lam/(2*K) + r**2*E(a + b)*(muK**2*(L_Qf(a, b, h) - 1)**2/(2*K)
            + p*L_sig(a, a1, b, b1, h, h1) - Wz(p) - gam*Fz(L_Pij(r, a, a1, b, b1, h, h1, p, p1))))
jet = {sp.Derivative(A, (r, 2)): a2, sp.Derivative(A, r): a1, sp.Derivative(B, r): b1,
       sp.Derivative(H, r): h1, sp.Derivative(p, r): p1}
def J(e):
    e = e.subs(jet)
    return e.subs({A: a_, B: b_, H: h_, p: p_})

# (a), (b) symbolic
resR = sp.simplify(J(Rs) - L_Rj(r, a_, a1, a2, b_, b1))
Xtd = -2*r**2*sp.exp(A - B)*sp.diff(A, r)
resEH = sp.simplify(J(r**2*sp.exp(A + B)*Rs - sp.diff(Xtd, r)) - L_L1(r, a_, b_, b1))
P_('(a) sympy R  :', J(Rs)); P_('    Lean Rj  :', L_Rj(r, a_, a1, a2, b_, b1)); P_('    residual :', resR)
P_('(b) sympy r^2 e^{A+B} R - dX/dr :', sp.simplify(J(r**2*sp.exp(A + B)*Rs - sp.diff(Xtd, r))))
P_('    Lean L1                      :', L_L1(r, a_, b_, b1)); P_('    residual :', resEH)
out['a_R_residual'] = str(resR); out['b_EH_residual'] = str(resEH)
ELX = [sp.simplify(e.lhs) for e in euler_equations(sp.diff(Xtd, r), [A, B, H, p], r)]
P_('(b2) EL of the dropped total derivative dX/dr in A, B, H, p (second-order EL):', ELX)
out['b2_EL_total_derivative'] = [str(e) for e in ELX]

# (c)-(e) numeric at random jets
random.seed(4)
syms = [r, a_, a1, a2, b_, b1, h_, h1, p_, p1, K, Lam, muK, gam, w2, w3, w1, F0, F1, F2, F3]
mx = {'c_sig': 0, 'd_Pi': 0, 'e_ell': 0}
for i in range(12):
    while True:
        v = {s: sp.Rational(random.randint(-900, 900), 1000) for s in syms}
        v[r] = sp.Rational(random.randint(500, 3000), 1000); v[K] = sp.Rational(random.randint(200, 2000), 1000)
        if (sp.exp(2*v[b_]) - v[h_]**2*sp.exp(2*v[a_])).evalf(40) > sp.Rational(1, 10):
            break
    rc = lambda e: sp.N(J(e).subs(v), 40)
    d1 = abs(rc(sigma) - sp.N(L_sig(*[v[s] for s in (a_, a1, b_, b1, h_, h1)]), 40))
    d2 = abs(rc(Pi_c) - sp.N(L_Pij(*[v[s] for s in (r, a_, a1, b_, b1, h_, h1, p_, p1)]), 40))
    lhs = rc(L_A3) - sp.N(J(sp.diff(Xtd, r)/(4*K)).subs(v), 40)
    d3 = abs(lhs - sp.N(L_ell(*[v[s] for s in (r, a_, a1, b_, b1, h_, h1, p_, p1)]).subs(v), 40))
    mx['c_sig'] = max(mx['c_sig'], float(d1)); mx['d_Pi'] = max(mx['d_Pi'], float(d2)); mx['e_ell'] = max(mx['e_ell'], float(d3))
P_('(c) max |sigma_cov - Lean sig|            :', mx['c_sig'])
P_('(d) max |Pi_cov - Lean Pij|               :', mx['d_Pi'])
P_('(e) max |L_A3 - dX/dr/(4K) - Lean ell|    :', mx['e_ell'])
out.update(mx)

# (f) Lean slot formulas vs sympy partials (at points with Qf = 1: choose h from a, b)
ell_s = L_ell(r, a_, a1, b_, b1, h_, h1, p_, p1)
fA = L_L1(r, a_, b_, b1)/(4*K) - r**2*E(a_ + b_)*Lam/(2*K)
fB = ((4*E(2*b_)*E(a_ - b_) - 2*(2*r*b1 + E(2*b_) - 1)*E(a_ - b_))/(4*K) - r**2*E(a_ + b_)*Lam/(2*K))
fB1 = r*E(a_ - b_)/K
fP = r**2*E(a_ + b_)*L_sig(a_, a1, b_, b1, h_, h1)
slots = [('ell0_da  (slot A )', sp.diff(ell_s, a_), fA), ('ell0_db  (slot B )', sp.diff(ell_s, b_), fB),
         ('ell0_db1 (slot B\')', sp.diff(ell_s, b1), fB1), ('ell0_dh  (slot H )', sp.diff(ell_s, h_), 0),
         ('slot A\' / H\' ', sp.diff(ell_s, a1) + sp.diff(ell_s, h1), 0),
         ('ell_dp   (slot p )', sp.diff(ell_s, p_), fP), ('ell_dp1  (slot p\')', sp.diff(ell_s, p1), 0)]
mxs = {}
for nm, sy, le in slots:
    m = 0
    for i in range(6):
        v = {s: sp.Rational(random.randint(-900, 900), 1000) for s in syms}
        v[r] = sp.Rational(random.randint(500, 3000), 1000); v[K] = sp.Rational(random.randint(200, 2000), 1000)
        v[a_] = -abs(v[a_]) - sp.Rational(1, 10)             # e^{-2a} > 1
        v[h_] = sp.sqrt((sp.exp(-2*v[a_]) - 1)*sp.exp(2*v[b_]))  # Qf = 1
        v[p_] = 0; v[p1] = 0; v[F0] = 0; v[F1] = 0; v[w1] = 0
        m = max(m, float(abs(sp.N(sp.sympify(sy).subs(v), 40) - sp.N(sp.sympify(le).subs(v), 40))))
    mxs[nm] = m
    P_('(f)', nm, ' sympy partial vs Lean formula, max diff:', m)
out['f_slots'] = mxs
P_('    Lean formulas: dA =', fA); P_('                   dB =', fB); P_('                   dB1 =', fB1)
P_('                   dp =', fP)

# (g) EL of the Lean Lagrangian on the stealth hole
Lr = L_ell(r, A, sp.diff(A, r), B, sp.diff(B, r), H, sp.diff(H, r), p, sp.diff(p, r))
ELs = [e.lhs for e in euler_equations(Lr, [A, B, H, p], r)]
def bg(e, Lam_bg):
    f = 1 - 2*M/r - Lam_bg*r**2/3
    rep = {A: sp.log(f)/2, B: -sp.log(f)/2, H: sp.sqrt(1 - f)/f, p: sp.Integer(0)}
    return e.subs(rep).doit()
grid = [(sp.Rational(1), sp.Rational(1, 100), sp.Rational(3)), (sp.Rational(2), sp.Rational(1, 1000), sp.Rational(9)),
        (sp.Rational(1, 2), sp.Rational(0), sp.Rational(5, 2))]
gpar = {K: sp.Rational(7, 5), muK: sp.Rational(13, 10), gam: sp.Rational(11, 3), w2: sp.Rational(1, 2),
        w3: sp.Rational(-1, 5), F2: sp.Rational(1, 2), F3: sp.Rational(1, 7)}
res = {}
for case, extra, LamFac in [('honest', {F0: 0, F1: 0, w1: 0}, 1), ('M-a F0=3/7', {F0: sp.Rational(3, 7), F1: 0, w1: 0}, 1),
                            ('M-b Lambda\'=3Lambda/2', {F0: 0, F1: 0, w1: 0}, sp.Rational(3, 2))]:
    row = []
    for Mv, Lv, rv in grid:
        vals = []
        for e in ELs:
            ee = bg(e, LamFac*Lam).subs(gpar).subs(extra).subs({M: Mv, Lam: Lv})
            vals.append(float(abs(sp.N(ee.subs(r, rv), 40))))
        row.append(vals)
    res[case] = row
    P_('(g)', case, ' |EL_A|, |EL_B|, |EL_H|, |EL_p| on grid:', row)
out['g_EL_background'] = res
honest_max = max(max(rw) for rw in res['honest'])
ok = (resR == 0 and resEH == 0 and all(e == 0 for e in ELX) and max(mx.values()) < 1e-30 and max(mxs.values()) < 1e-30 and honest_max < 1e-30
      and max(max(rw[:2]) for rw in res['M-a F0=3/7']) > 1e-6
      and max(max(rw[:2]) for rw in res['M-b Lambda\'=3Lambda/2']) > 1e-6)
out['K0'] = 'PASS' if ok else 'FAIL'
P_('K0:', out['K0'])
json.dump(out, open('bhs1_a4_k0.json', 'w'), indent=1, default=str)
