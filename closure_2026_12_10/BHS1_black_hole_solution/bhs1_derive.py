"""BHS1: form B's static spherical black hole from action (A) (c = 1, K = 4 pi G).

Reduced Lagrangian: metric diag(-e^{2A}, e^{2B}, r^2, r^2 sin^2), clock tau = q t + h(r);
L = r^2 e^{A+B} [ R/(4K) - Lambda/(2K) + s_K mu_K^2 (Q - 1)^2/(2K) + J(sigma) ],
sigma = signed radial component of the clock acceleration in the orthonormal frame (|sigma| = |A_clock|).
J(sigma) = P.A - W maximised over P (QX17 K0): the law's J = (a0^2/K)[x - ln(1 + x)], x = |sigma|/a0.
Generic J for the exact checks: j1 sigma + j2 sigma^2 + j3 sigma^3 (j1 = J'(0) = 0 for the law; kept symbolic).
Parts: (1) EL in A, B, h; (2) K0; stealth; (3) covariant check in Painleve coordinates (no reduction);
(4) held clock: weak field = DRV1 S2b, strong field at the Killing horizon; (5) charge flux.
BHS1_MUTATE=1: s_K = -1 (wrong sign of the mu_K^2 term, M2).
"""
import os, sys, json, sympy as sp
from sympy.calculus.euler import euler_equations
MUT = os.environ.get("BHS1_MUTATE") == "1"
P = lambda *a: (print(*a), sys.stdout.flush())
out = {'mutate': MUT}
r, t, th, ph, T = sp.symbols('r t theta phi T', positive=True)
K, M, Lam, muK, q, a0 = sp.symbols('K M Lambda mu_K q a_0', positive=True)
j1, j2, j3 = sp.symbols('j1 j2 j3')
A = sp.Function('A')(r); B = sp.Function('B')(r); H = sp.Function('H')(r)   # H = h'
sK = -1 if MUT else 1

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
P('R =', Rs)
Q = sp.sqrt(q**2*sp.exp(-2*A) - H**2*sp.exp(-2*B))
# clock normal n_mu = -d tau/Q; h enters only through H = h' (tau has no h without derivative)
hfun = sp.Function('hfun')(r)
u = [-q/Q, -H/Q, 0, 0]
# accel needs d_r of u; u depends on r through A, B, H -> fine
a = accel(gi, G, u, X)
P('a_mu nonzero comps:', [i for i in range(4) if a[i] != 0])
# orthonormal radial component sigma: a_mu = a_t dt + a_r dr; a is orthogonal to u; |a|^2 = g^{mn} a_m a_n
s2 = sp.simplify(gi[0, 0]*a[0]**2 + gi[1, 1]*a[1]**2)
# signed sigma: a.e_rho where e_rho is the unit spacelike vector orthogonal to u in the t-r plane, pointing outward
# e^mu with e.u = 0: e_mu = (H, q) * (e^{A} e^{B})/... normalise numerically: e_mu = (-H, -q) rotated; use sigma = a_r * e^{-B} * Q e^{A} e^{-A}...
# simplest exact: since a is orthogonal to u and spacelike in the t-r plane, sigma = sign(a^r) sqrt(s2); we use
# sigma = a_r / (e^{B} q e^{-A} / Q)  (the r-component of the unit vector orthogonal to u is e_r = e^{B} q e^{-A}/Q)
sigma = sp.simplify(a[1]*Q/(sp.exp(B)*q*sp.exp(-A)))
P('sigma^2 - |a|^2 =', sp.simplify(sigma**2 - s2))
Jg = j1*sigma + j2*sigma**2 + j3*sigma**3
Lred = r**2*sp.exp(A + B)*(Rs/(4*K) - Lam/(2*K) + sK*muK**2*(Q - 1)**2/(2*K) + Jg)
# Euler-Lagrange: in A and B; for h, L depends only on H, H' (and H''?) -> first integral C = dL/dH - d/dr dL/dH' + ...
ELA, ELB, ELH = [e.lhs for e in euler_equations(Lred, [A, B, H], r)]
# note: euler_equations in H gives dL/dH - (dL/dH')' + ... = d/dr(flux) ... the h-equation is d/dr[that] = 0
P('EL derived. sizes:', len(str(ELA)), len(str(ELB)), len(str(ELH)))
out['R'] = str(Rs); out['sigma'] = str(sigma)

def sub(expr, Af, Bf, Hf, extra):
    reps = {}
    for k in range(4, 0, -1):
        reps[sp.diff(A, r, k)] = sp.diff(Af, r, k); reps[sp.diff(B, r, k)] = sp.diff(Bf, r, k)
        reps[sp.diff(H, r, k)] = sp.diff(Hf, r, k)
    return expr.subs(reps).subs({A: Af, B: Bf, H: Hf}).subs(extra)

# ---------- (2) K0 ----------
f0 = 1 - 2*M/r
k0 = {}
for nm, E in [('A', ELA), ('B', ELB), ('H', ELH)]:
    e = sub(E, sp.log(f0)/2, -sp.log(f0)/2, sp.Integer(0), {muK: 0, Lam: 0, j1: 0, j2: 0, j3: 0})
    k0[nm] = str(sp.simplify(e))
P('K0 Schwarzschild residuals (J = mu_K = Lambda = 0):', k0)
out['K0'] = k0
# K0 converse: solve the GR reduced equations for (A, B) with H = 0
eA = sp.simplify(sub(ELA, A, B, sp.Integer(0), {muK: 0, Lam: 0, j1: 0, j2: 0, j3: 0}))
eB = sp.simplify(sub(ELB, A, B, sp.Integer(0), {muK: 0, Lam: 0, j1: 0, j2: 0, j3: 0}))
P('GR EL_A:', sp.factor(eA)); P('GR EL_B:', sp.factor(eB))
out['GR_EL_A'] = str(sp.factor(eA)); out['GR_EL_B'] = str(sp.factor(eB))
mfun = sp.Function('m')(r)
eBm = sp.simplify(eB.subs(B, -sp.log(1 - 2*mfun/r)/2).doit())
P('GR EL_B with e^{-2B} = 1 - 2m/r:', sp.factor(eBm))
out['GR_EL_B_m'] = str(sp.factor(eBm))

# ---------- stealth ----------
f = 1 - 2*M/r - Lam*r**2/3
st = {}
for sg, lab in [(-1, 'ingoing'), (1, 'outgoing')]:
    Hf = sg*sp.sqrt(1 - f)/f
    Qs = sp.simplify(sub(Q, sp.log(f)/2, -sp.log(f)/2, Hf, {q: 1}))
    sg_s = sp.simplify(sub(sigma, sp.log(f)/2, -sp.log(f)/2, Hf, {q: 1}))
    res = {}
    for nm, E in [('A', ELA), ('B', ELB), ('H', ELH)]:
        e = sub(E, sp.log(f)/2, -sp.log(f)/2, Hf, {q: 1})
        res[nm] = str(sp.simplify(sp.together(e)))
    st[lab] = {'Q': str(Qs), 'sigma': str(sg_s), 'EL': res}
    P('stealth', lab, ': Q =', Qs, ' sigma =', sg_s, ' EL:', res)
out['stealth'] = st

# ---------- (3) covariant check, Painleve coordinates ----------
Y = [T, r, th, ph]
gP = sp.Matrix([[-f, sp.sqrt(1 - f), 0, 0], [sp.sqrt(1 - f), 1, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2*sp.sin(th)**2]])
giP, GP = chris(gP, Y)
RicP, RsP = ricci_scalar(gP, giP, GP, Y)
EinL = sp.simplify(RicP - gP*RsP/2 + Lam*gP)
uP = [-1, 0, 0, 0]
aP = accel(giP, GP, uP, Y)
cov = {'g^TT': str(sp.simplify(giP[0, 0])), 'a_mu': [str(x) for x in aP], 'G+Lambda g == 0': bool(EinL == sp.zeros(4)),
       'R': str(RsP), 'u.chi (chi = d_T)': -1}
# mu_K stress, PNX1 D1: T = g L_K + Q L_K'(Q) n n
Qs_ = sp.Symbol('Qs'); LK = sK*muK**2*(Qs_ - 1)**2/(2*K)
TQ = (gP*LK + Qs_*sp.diff(LK, Qs_)*sp.Matrix(4, 4, lambda i, k: uP[i]*uP[k])).subs(Qs_, sp.sqrt(-giP[0, 0]))
cov['muK stress == 0'] = bool(sp.simplify(TQ) == sp.zeros(4))
# sympy does not fold sqrt((Lambda r^3 + 6M)^2); evaluate G + Lambda g numerically (40 digits) at sample points
numv = {M: 1, Lam: sp.Rational(1, 100), th: sp.Rational(7, 10)}
cov['max|G+Lambda g| at r = 1.5, 3, 7 (M = 1, Lambda = 0.01)'] = max(abs(float(sp.N(EinL[i, k].subs(numv).subs(r, rv), 40)))
    for i in range(4) for k in range(4) for rv in [sp.Rational(3, 2), 3, 7])
cov['R - 4 Lambda at r = 3'] = float(sp.N((RsP - 4*Lam).subs(numv).subs(r, 3), 40))
# Kretschmann-free check of the horizon: f(r_h) = 0 has a root at r = 2M for Lambda = 0
P('covariant (Painleve):', cov)
out['covariant'] = cov

# ---------- (4) held clock ----------
held = {}
sig_h = sp.simplify(sub(sigma, A, B, sp.Integer(0), {}))
held['sigma'] = str(sig_h); P('held clock sigma =', sig_h)
held['EL_H at H = 0'] = str(sp.simplify(sub(ELH, A, B, sp.Integer(0), {})))
P('held clock EL_H at H=0:', held['EL_H at H = 0'])
# mu_K on a held clock: Q = q e^{-A}; the A equation keeps mu_K^2 terms
eAh = sp.simplify(sub(ELA, A, B, sp.Integer(0), {j1: 0, j2: 0, j3: 0, Lam: 0}))
held['EL_A muK part'] = str(sp.factor(sp.simplify(eAh - eA)))
P('held clock: mu_K part of EL_A:', held['EL_A muK part'])
# law J, mu_K = 0: exact EL with J(sigma), sigma = A' e^{-B} > 0
sgm = sp.Symbol('sgm', positive=True)
Jlaw = (a0**2/K)*(sgm/a0 - sp.log(1 + sgm/a0))
Lh = r**2*sp.exp(A + B)*(Rs/(4*K) + Jlaw.subs(sgm, sp.diff(A, r)*sp.exp(-B)))
hA, hB = [e.lhs for e in euler_equations(Lh, [A, B], r)]
# weak field: A = eps Phi, B = eps Psi, a0 = eps^2 al  (g = O(eps^2/r)? use M = eps m: Phi ~ eps)
eps, al = sp.symbols('epsilon alpha', positive=True)
Phi = sp.Function('Phi')(r); Psi = sp.Function('Psi')(r)
def weak(E):
    e = E.subs({sp.diff(A, r, 2): eps*sp.diff(Phi, r, 2), sp.diff(A, r): eps*sp.diff(Phi, r),
                sp.diff(B, r): eps*sp.diff(Psi, r)}).subs({A: eps*Phi, B: eps*Psi}).subs(a0, eps*al)
    return sp.simplify(sp.series(e, eps, 0, 2).removeO())
wA, wB = weak(hA), weak(hB)
P('weak EL_A:', wA); P('weak EL_B:', wB)
held['weak_EL_A'] = str(wA); held['weak_EL_B'] = str(wB)
# Check: EL_B -> Psi = r Phi'; EL_A -> d/dr[ r^2 mu(Phi'/al) Phi' ] = 0 (DRV1 S2b, vacuum)
gq = sp.diff(Phi, r)
aqual = sp.diff(r**2*gq*(gq/al)/(1 + gq/al), r)
wA_sub = sp.simplify(wA.subs(Psi, r*gq).doit())
ratio = sp.simplify(wA_sub/aqual)
P('weak EL_A with Psi = r Phi\'  /  d/dr[r^2 mu g] =', ratio)
held['weak_A_over_AQUAL'] = str(ratio)
# strong field on Schwarzschild: J's source in EL_A, near the Killing horizon
Af, Bf = sp.log(f0)/2, -sp.log(f0)/2
srcA = sp.simplify((hA - hA.subs(a0, 0)).subs({sp.diff(A, r, 2): sp.diff(Af, r, 2), sp.diff(A, r): sp.diff(Af, r),
                    sp.diff(B, r): sp.diff(Bf, r)}).subs({A: Af, B: Bf}))
srcB = sp.simplify((hB - hB.subs(a0, 0)).subs({sp.diff(A, r, 2): sp.diff(Af, r, 2), sp.diff(A, r): sp.diff(Af, r),
                    sp.diff(B, r): sp.diff(Bf, r)}).subs({A: Af, B: Bf}))
held['J source EL_A on Schwarzschild'] = str(srcA); held['J source EL_B on Schwarzschild'] = str(srcB)
P('held, law J source in EL_A (Schwarzschild):', srcA)
P('held, law J source in EL_B (Schwarzschild):', srcB)
xi = sp.Symbol('xi', positive=True)   # r = 2M + xi
for nm, S in [('A', srcA), ('B', srcB)]:
    lead = sp.series(S.subs(r, 2*M + xi), xi, 0, 1)
    held['near-horizon ' + nm] = str(lead); P('near horizon', nm, ':', lead)
out['held'] = held

# ---------- (5) charge flux (mu_K only, J off: inside the screen) ----------
Lk = r**2*sp.exp(A + B)*sK*muK**2*(Q - 1)**2/(2*K)
flux = sp.simplify(sp.diff(Lk, H))
out['flux_dL_dh'] = str(flux); P('clock flux dL/dh\' (mu_K sector) =', flux)
fl = sub(flux, sp.log(f)/2, -sp.log(f)/2, -sp.sqrt(1 - f)/f, {q: 1})
out['flux_on_stealth_numeric'] = [float(sp.N(fl.subs({M: 1, Lam: sp.Rational(1, 100), muK: 3, K: 1}).subs(r, rv), 40)) for rv in [sp.Rational(3, 2), 3, 7]]
P('flux on stealth (numeric, r = 1.5, 3, 7):', out['flux_on_stealth_numeric'])
# accreting branch (C != 0): the flux is linear in (Q - 1) at fixed tilt -> n = mu_K^2 (Q - 1)/K carried in with the clock
out['charge_density'] = 'n = mu_K^2 (Q - 1)/K; flux = r^2 e^{A-B} n H / Q (from dL/dh)'
json.dump(out, open('bhs1_MUTATE.json' if MUT else 'bhs1.json', 'w'), indent=1, default=str)
P('done')
