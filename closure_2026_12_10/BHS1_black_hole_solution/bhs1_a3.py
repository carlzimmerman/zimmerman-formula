"""BHS1 A3: static spherical vacuum of action (A) with SKY1's stiffness term -gamma_L F(Pi) kept.
Pi = nabla.P - P.A (SKY1 sky1_derive.py: Pi = divP - PA), gamma_L = K L*^2/2; F generic (sympy Function), plus
polynomial checks. Usage: python3 bhs1_a3.py [MUTATE]  (M-a: F(0) = f0 != 0)
Parts: (1) reduced EL in A, B, H, p with generic F; stealth substitution -> residual in F(0), F'(0) only;
(2) K0 gamma_L = 0; (3) visibility at p = eps p1; (4) 40-digit covariant Pi in Painleve coordinates;
(5) weak-field spherical EL with P kept (J1); interface sign step; (6) shell F action vs smoothing width.
"""
import sys, json, sympy as sp
from sympy.calculus.euler import euler_equations
MUT = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
P_ = lambda *a: (print(*a), sys.stdout.flush())
out = {'mutate': MUT}
r, t, th, ph, T = sp.symbols('r t theta phi T', positive=True)
K, M, Lam, muK, q, gam = sp.symbols('K M Lambda mu_K q gamma_L', positive=True)
w2, w3, F0s, F1s, F2s = sp.symbols('w2 w3 F0 F1 F2')
A = sp.Function('A')(r); B = sp.Function('B')(r); H = sp.Function('H')(r); p = sp.Function('p')(r)
Ff = sp.Function('F')

def chris(g, X):
    gi = g.inv(); n = len(X)
    return gi, [[[sp.simplify(sum(gi[l, m]*(sp.diff(g[m, i], X[k]) + sp.diff(g[m, k], X[i]) - sp.diff(g[i, k], X[m]))
                  for m in range(n))/2) for k in range(n)] for i in range(n)] for l in range(n)]
def ricci_scalar(g, gi, G, X):
    n = len(X); Ric = sp.zeros(n)
    for i in range(n):
        for k in range(n):
            Ric[i, k] = sp.simplify(sum(sp.diff(G[l][i][k], X[l]) - sp.diff(G[l][i][l], X[k])
                        + sum(G[l][l][m]*G[m][i][k] - G[l][k][m]*G[m][i][l] for m in range(n)) for l in range(n)))
    return Ric, sp.simplify(sum(gi[i, k]*Ric[i, k] for i in range(n) for k in range(n)))
def accel(gi, G, u, X):
    n = len(X); uu = [sum(gi[m, k]*u[k] for k in range(n)) for m in range(n)]
    return [sp.simplify(sum(uu[nu]*(sp.diff(u[mu], X[nu]) - sum(G[l][nu][mu]*u[l] for l in range(n))) for nu in range(n)))
            for mu in range(n)]

# ---------- (1) reduced Lagrangian ----------
X = [t, r, th, ph]
g = sp.diag(-sp.exp(2*A), sp.exp(2*B), r**2, r**2*sp.sin(th)**2)
gi, G = chris(g, X)
_, Rs = ricci_scalar(g, gi, G, X)
Q = sp.sqrt(q**2*sp.exp(-2*A) - H**2*sp.exp(-2*B))
u = [-q/Q, -H/Q, 0, 0]
a = accel(gi, G, u, X)
sigma = sp.simplify(a[1]*Q/(sp.exp(B)*q*sp.exp(-A)))       # BHS1's signed orthonormal radial acceleration
er = 1/sp.sqrt(sp.exp(2*B) - sp.exp(2*A)*H**2/q**2)        # e^r of the unit radial vector orthogonal to n
Pi = sp.diff(r**2*sp.exp(A + B)*p*er, r)/(r**2*sp.exp(A + B)) - p*sigma
W = w2*p**2 + w3*p**3
L0 = r**2*sp.exp(A + B)*(Rs/(4*K) - Lam/(2*K) + muK**2*(Q - 1)**2/(2*K) + p*sigma - W)
Lg = -r**2*sp.exp(A + B)*gam*Ff(Pi)
ELs = [e.lhs for e in euler_equations(L0 + Lg, [A, B, H, p], r)]
P_('EL derived; sizes', [len(str(e)) for e in ELs])

def sub(expr, reps_f, extra):
    reps = {}
    for fn, val in reps_f.items():
        for k in range(5, 0, -1):
            reps[sp.diff(fn, r, k)] = sp.diff(val, r, k)
    e = expr.subs(reps).subs(reps_f)
    return e.subs(extra)
def collapse(expr):
    # replace F and its derivatives at argument 0 by symbols F0, F1, F2 (anything left with F(...) is reported)
    e = expr.doit()
    x_ = sp.Dummy('x')
    e = e.replace(lambda z: isinstance(z, sp.Subs), lambda z: z.doit())
    e = e.subs({Ff(0): F0s})
    e = e.replace(lambda z: isinstance(z, sp.Derivative) and z.expr.func == Ff, lambda z: {1: F1s, 2: F2s}.get(sum(c for _, c in z.variable_count), sp.Symbol('Fhigh')))
    return e

f_SdS = 1 - 2*M/r - Lam*r**2/3
res = {}
for sg, lab in [(-1, 'ingoing'), (1, 'outgoing')]:
    Hf = sg*sp.sqrt(1 - f_SdS)/f_SdS
    bg = {A: sp.log(f_SdS)/2, B: -sp.log(f_SdS)/2, H: Hf, p: sp.Integer(0)}
    rr = {}
    for nm, E in zip(['A', 'B', 'H', 'p'], ELs):
        e = sp.simplify(collapse(sub(E, bg, {q: 1})))
        rr[nm] = str(e)
        P_(f'stealth {lab} EL_{nm} =', e)
    res[lab] = rr
out['stealth_generic_F'] = res
# MUTATE M-a: F(0) = f0 != 0 with the same Lambda; else F(0) = F'(0) = 0 (raw and blend)
vals = {F0s: sp.Rational(3, 7), F1s: 0, F2s: 1} if MUT else {F0s: 0, F1s: 0, F2s: 1}
fin = {}
for lab in res:
    fin[lab] = {nm: str(sp.simplify(sp.sympify(v, locals={'F0': F0s, 'F1': F1s, 'F2': F2s}).subs(vals))) for nm, v in res[lab].items()}
P_('stealth residuals with', vals, ':', fin)
out['stealth_residual_at_F'] = fin
# F'(0) != 0 alone (linear term f1 Pi): expected harmless
lin = {lab: {nm: str(sp.simplify(sp.sympify(v, locals={'F0': F0s, 'F1': F1s, 'F2': F2s}).subs({F0s: 0, F2s: 1})))
             for nm, v in res[lab].items()} for lab in res}
P_('stealth residuals with F(0) = 0, F\'(0) = F1 free:', lin)
out['stealth_residual_linear_F'] = lin

# ---------- (3) visibility: p = eps p1, F = Pi^2/2, on the SdS-Painleve metric ----------
eps = sp.Symbol('eps')
p1 = 1/(1 + r)**3
Fq = lambda z: z**2/2
ELg = [e.lhs for e in euler_equations(L0 + (-r**2*sp.exp(A + B)*gam*Fq(Pi)), [A, B, H, p], r)]
vis = {}
Hf = -sp.sqrt(1 - f_SdS)/f_SdS
for nm, E in zip(['A', 'B', 'H', 'p'], ELg):
    e = sub(E, {A: sp.log(f_SdS)/2, B: -sp.log(f_SdS)/2, H: Hf, p: eps*p1}, {q: 1})
    dg = sp.diff(e, gam)
    nums = {}
    for ev in [sp.Rational(1, 1000), sp.Rational(1, 10000)]:
        nums[str(ev)] = float(sp.N(dg.subs({eps: ev, M: 1, Lam: sp.Rational(1, 1000), K: 1, muK: 0, w2: 1, w3: 0, r: 5}), 40))
    vis[nm] = nums
    P_('visibility d EL_' + nm + '/d gamma_L at p = eps/(1+r)^3, r = 5:', nums)
out['visibility'] = vis

# ---------- (2) K0: gamma_L = 0 -> BHS1's stealth equations (residual 0 for any F) ----------
k0 = {nm: str(sp.simplify(sub(E.subs(gam, 0), {A: sp.log(f_SdS)/2, B: -sp.log(f_SdS)/2, H: Hf, p: sp.Integer(0)}, {q: 1}).doit()))
      for nm, E in zip(['A', 'B', 'H', 'p'], ELs)}
P_('K0 (gamma_L = 0) stealth residuals:', k0)
out['K0'] = k0

# ---------- (4) covariant Pi in Painleve coordinates (40 digits) ----------
fP = 1 - 2*M/r - Lam*r**2/3
Y = [T, r, th, ph]
gP = sp.Matrix([[-fP, sp.sqrt(1 - fP), 0, 0], [sp.sqrt(1 - fP), 1, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2*sp.sin(th)**2]])
giP, GP = chris(gP, Y)
ptest = sp.Function('pt')(r)
nlo = [-1, 0, 0, 0]                                     # n_mu = -d_mu T / Q, Q = 1
nup = [sum(giP[m, k]*nlo[k] for k in range(4)) for m in range(4)]
Qp = sp.simplify(sp.sqrt(-sum(giP[m, k]*nlo[m]*nlo[k] for m in range(4) for k in range(4))))
Pup = [0, ptest, 0, 0]                                  # e^mu = (0, 1, 0, 0): n_mu e^mu = 0, g_rr = 1
Plo = [sum(gP[m, k]*Pup[k] for k in range(4)) for m in range(4)]
nablaP = [[sp.diff(Plo[nn], Y[m]) - sum(GP[l][m][nn]*Plo[l] for l in range(4)) for nn in range(4)] for m in range(4)]
hup = [[giP[m, k] + nup[m]*nup[k] for k in range(4)] for m in range(4)]
Pi_cov = sp.simplify(sum(hup[m][k]*nablaP[m][k] for m in range(4) for k in range(4)))
Pi_red = sp.diff(r**2*ptest, r)/r**2
cov = []
for pv in [1/(1 + r)**3, sp.exp(-r)*r, sp.sin(r)/r]:
    for rv in [sp.Rational(5, 2), 4, 9]:
        d = (Pi_cov - Pi_red).subs(ptest, pv).doit().subs({M: 1, Lam: sp.Rational(1, 1000), r: rv})
        cov.append(float(abs(sp.N(d, 40))))
P_('covariant Pi (Painleve) - reduced Pi, max |diff| over 9 points:', max(cov), '; Q =', Qp)
out['covariant_Pi_maxdiff'] = max(cov)

# ---------- (5) weak field, spherical, P kept (J1) ----------
Phi = sp.Function('Phi')(r); psi = sp.Function('psi')(r); Pw = sp.Function('Pw')(r); rho = sp.Function('rho')(r)
wv = sp.diff(psi, r); E = Phi + wv**2/2
Piw = sp.diff(r**2*Pw, r)/r**2 - Pw*sp.diff(E, r)
Wg = sp.Function('Wg')
Lw = r**2*(sp.diff(Phi, r)**2/(2*K) + rho*Phi + Wg(Pw) - Pw*sp.diff(E, r) + gam*Ff(Piw))
ELw = [sp.simplify(e.lhs) for e in euler_equations(Lw, [Phi, psi, Pw], r)]
Fp = sp.Derivative(Ff(sp.Symbol('z')), sp.Symbol('z'))
# expected P equation: r^2 [ W'(P) - (1 + gam F'(Pi)) E' - gam d/dr F'(Pi) ] = 0
Fprime = lambda z: sp.Subs(sp.Derivative(Ff(sp.Symbol('z')), sp.Symbol('z')), sp.Symbol('z'), z)
expP = r**2*(sp.Subs(sp.Derivative(Wg(sp.Symbol('y')), sp.Symbol('y')), sp.Symbol('y'), Pw) - (1 + gam*Fprime(Piw))*sp.diff(E, r)
             - gam*sp.diff(Fprime(Piw), r))
# expected Phi equation: (r^2 Phi'/K)' = r^2 rho + (r^2 (1 + gam F') P)'
expPhi = -(sp.diff(r**2*sp.diff(Phi, r)/K, r) - r**2*rho - sp.diff(r**2*(1 + gam*Fprime(Piw))*Pw, r))
# expected clock: (r^2 w rho_ph)' = 0 with rho_ph = (r^2 (1 + gam F') P)'/r^2 (sign free)
rho_ph = sp.diff(r**2*(1 + gam*Fprime(Piw))*Pw, r)/r**2
expPsi = sp.diff(r**2*wv*rho_ph, r)
chk = {}
import random
random.seed(3)
for i in range(3):
    fPhi = -1/r + sp.Rational(random.randint(1, 5), 7)*r**2; fpsi = sp.Rational(random.randint(1, 4), 3)*r**sp.Rational(3, 2)
    fPw = sp.Rational(random.randint(1, 5), 4)/(1 + r**2); frho = sp.exp(-r)
    Ftest = lambda z: z**2/2 + z**3/5
    Wtest = lambda y: y**2/2 + y**3/3
    reps = {Phi: fPhi, psi: fpsi, Pw: fPw, rho: frho}
    def ev(expr):
        e = expr.subs(reps).doit()
        e = e.replace(Ff, sp.Lambda(sp.Symbol('z'), Ftest(sp.Symbol('z')))).replace(Wg, sp.Lambda(sp.Symbol('y'), Wtest(sp.Symbol('y')))).doit()
        return e.subs({gam: sp.Rational(2, 3), K: sp.Rational(3, 2), r: sp.Rational(7, 5)})
    rP = float(sp.N(ev(ELw[2]) - ev(expP), 30)); rF = float(sp.N(ev(ELw[0]) - ev(expPhi), 30))
    rC1 = float(sp.N(ev(ELw[1]) - ev(expPsi), 30)); rC2 = float(sp.N(ev(ELw[1]) + ev(expPsi), 30))
    chk[f't{i}'] = {'P eq residual': rP, 'Phi eq residual': rF, 'clock residual (+/-)': [rC1, rC2],
                    'clock value': float(sp.N(ev(ELw[1]), 30))}
    P_('J1 weak-field EL check', i, chk[f't{i}'])
out['J1_weak_field_EL'] = chk
# interface step: held side (E' = g) at P = 0, F'(Pi) = 0: gam d/dr F' = W'(0) - g = -g  (W'(0) = 0)
P_('J1 interface: at P = 0, F\' = 0 on the held side: gamma_L (F\')\' = W\'(0) - g_N = -g_N < 0; F\' >= 0 forbids it')

# ---------- (6) shell F action vs smoothing width ----------
shell = []
for e_ in [1e-1, 1e-2, 1e-3, 1e-4]:
    R0, dD = 1.0, 0.5             # r^2 P rises by dD over [R0, R0 + e_]: Pi = dD/(e_ r^2)
    val = float(sp.N(sp.integrate((dD/(e_*r**2))**2/2*r**2, (r, R0, R0 + e_)), 20))
    shell.append({'width': e_, 'int F(Pi) r^2 dr (raw / blend branch q >= 1)': val, 'x width': val*e_})
    P_('shell width', e_, 'F action', val)
out['shell_action'] = shell
json.dump(out, open('bhs1_a3_MUTATE.json' if MUT else 'bhs1_a3.json', 'w'), indent=1, default=str)
P_('done')
