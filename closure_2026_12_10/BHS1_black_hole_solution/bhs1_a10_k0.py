"""BHS1 A10 K0 (independent of the Lean file): the PG clock and a Gaussian-normal clock at the bifurcation sphere.

(a) sympy: g(r) = 2 sqrt(2Mr) + 2M log((sqrt r - sqrt 2M)/(sqrt r + sqrt 2M)) has g' = v/f, v = sqrt(2M/r).
(b) mpmath (50 digits): T_+ = t + g = 4M log V + h(r) and T_- = t - g = -(4M log(-U) + h(r)) at random region-I
    points; T_+ on t = 0 as r -> 2M+ (diverges like 2M log(r - 2M)).
(c) sympy: the Kruskal metric -(32 M^3/r) e^{-r/2M} dU dV + r^2 dOmega^2, r = R(UV) with
    (R/2M - 1) e^{R/2M} = -UV, has G_ab = 0 identically (R', R'' from the implicit relation), so also at U = V = 0.
(d) numerics: the Gaussian-normal clock tau from the time-symmetric slice U + V = 0 (radial geodesics, u orthogonal
    to the slice) near the bifurcation sphere: the Jacobian of (X, tau) -> (U, V) is nonzero, and
    g^ab tau_a tau_b = -1 at grid points in all four quadrants of the (U, V) plane, including (0, 0).
--mutate plants a false expectation (T_+ finite, > -10, at t = 0, r = 2M(1 + 1e-12)) and must exit 1.
"""
import json, os, sys
import sympy as sp
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import lambertw

MUT = '--mutate' in sys.argv
res = {'mutate_flag': MUT}
ok_all = True

# (a)
r, M, t = sp.symbols('r M t', positive=True)
g = 2*sp.sqrt(2*M*r) + 2*M*sp.log((sp.sqrt(r) - sp.sqrt(2*M))/(sp.sqrt(r) + sp.sqrt(2*M)))
d = sp.simplify(sp.diff(g, r) - sp.sqrt(2*M/r)/(1 - 2*M/r))
res['a_gprime_minus_v_over_f'] = str(d)
print('(a) g\' - v/f =', d)
ok_all &= (d == 0)

# (b)
mp.mp.dps = 50
def gm(Mv, rv):
    return 2*mp.sqrt(2*Mv*rv) + 2*Mv*mp.log((mp.sqrt(rv) - mp.sqrt(2*Mv))/(mp.sqrt(rv) + mp.sqrt(2*Mv)))
def hm(Mv, rv):
    return 2*mp.sqrt(2*Mv*rv) - rv + 2*Mv*mp.log(2*Mv/(mp.sqrt(rv) + mp.sqrt(2*Mv))**2)
def Vm(Mv, tv, rv): return mp.sqrt(rv/(2*Mv) - 1)*mp.exp((rv + tv)/(4*Mv))
def Um(Mv, tv, rv): return -mp.sqrt(rv/(2*Mv) - 1)*mp.exp((rv - tv)/(4*Mv))
rng = np.random.default_rng(20261211)
worst = mp.mpf(0)
for _ in range(200):
    Mv = mp.mpf(rng.uniform(0.1, 5)); rv = 2*Mv*(1 + mp.mpf(10)**rng.uniform(-8, 1)); tv = mp.mpf(rng.uniform(-50, 50))
    e1 = (tv + gm(Mv, rv)) - (4*Mv*mp.log(Vm(Mv, tv, rv)) + hm(Mv, rv))
    e2 = (tv - gm(Mv, rv)) + (4*Mv*mp.log(-Um(Mv, tv, rv)) + hm(Mv, rv))
    worst = max(worst, abs(e1), abs(e2))
res['b_identity_max_abs_err'] = float(worst)
print('(b) Kruskal identities, 200 random points, max |err| =', mp.nstr(worst, 5))
ok_all &= worst < mp.mpf(10)**-40
path = []
for k in [1, 3, 6, 9, 12]:
    rv = 2*(1 + mp.mpf(10)**-k)
    path.append([float(rv - 2), float(Um(1, 0, rv)), float(Vm(1, 0, rv)), float(gm(1, rv)), float(-gm(1, rv))])
res['b_t0_path_M1'] = path
print('(b) t = 0, M = 1: [r-2M, U, V, T_+, T_-]:')
for p in path: print('   ', ['%.4g' % x for x in p])
if MUT:
    tp = gm(1, 2*(1 + mp.mpf(10)**-12))
    ok_all &= tp > -10        # planted false expectation
    print('(mutate) expect T_+ > -10 at r = 2M(1 + 1e-12): T_+ =', mp.nstr(tp, 6))

# (c)
U, V, th, ph = sp.symbols('U V theta phi')
Mx = sp.Symbol('M', positive=True)
X = [U, V, th, ph]
Rsym = sp.Symbol('Rr', positive=True)
# Do it directly: rebuild the metric with R a symbol and derivatives by the chain rule through a custom diff
def Dd(e, var):
    # derivative of an expression in (U, V, theta, phi, Rr) where Rr = R(UV)
    other = {U: V, V: U}
    out = sp.diff(e, var)
    if var in other:
        out += sp.diff(e, Rsym)*other[var]*(-4*Mx**2*sp.exp(-Rsym/(2*Mx))/Rsym)
    return out
F2 = 32*Mx**3/Rsym*sp.exp(-Rsym/(2*Mx))
g2 = sp.Matrix([[0, -F2/2, 0, 0], [-F2/2, 0, 0, 0], [0, 0, Rsym**2, 0], [0, 0, 0, Rsym**2*sp.sin(th)**2]])
gi2 = g2.inv()
Gm = [[[sum(gi2[a, dd]*(Dd(g2[dd, c], X[b]) + Dd(g2[dd, b], X[c]) - Dd(g2[b, c], X[dd]))
            for dd in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
Rc = sp.Matrix(4, 4, lambda b, c:
               sum(Dd(Gm[a][b][c], X[a]) - Dd(Gm[a][b][a], X[c]) for a in range(4)) +
               sum(Gm[a][a][e]*Gm[e][b][c] - Gm[a][c][e]*Gm[e][b][a] for a in range(4) for e in range(4)))
Rsc = sum(gi2[b, c]*Rc[b, c] for b in range(4) for c in range(4))
UVrel = -(Rsym/(2*Mx) - 1)*sp.exp(Rsym/(2*Mx))
Ein = (Rc - Rsc*g2/2).applyfunc(lambda e: sp.simplify(sp.expand(e).subs(U*V, UVrel)))
# remaining U, V appear only as U*V (or U^2 V^2 ...): substitute V = UVrel/U
Ein = Ein.applyfunc(lambda e: sp.simplify(e.subs(V, UVrel/U)))
cz = all(e == 0 for e in Ein)
res['c_kruskal_einstein_zero'] = bool(cz)
res['c_kruskal_einstein'] = [str(e) for e in Ein]
# at U = V = 0 (R = 2M): evaluate the unsubstituted tensor there
Ein0 = (Rc - Rsc*g2/2).applyfunc(lambda e: sp.simplify(e.subs({U: 0, V: 0, Rsym: 2*Mx})))
cz0 = all(e == 0 for e in Ein0)
res['c_einstein_at_bifurcation'] = bool(cz0)
print('(c) Kruskal G_ab = 0 identically:', cz, '; at U = V = 0 (R = 2M):', cz0)
ok_all &= cz and cz0

# (d) Gaussian-normal clock from U + V = 0, M = 1
Mn = 1.0
def Rof(Uv, Vv):
    return 2*Mn*(1 + lambertw(-Uv*Vv/np.e).real)
def Fof(rr): return 32*Mn**3/rr*np.exp(-rr/(2*Mn))
def rhs(tau, y):
    Uv, Vv, uU, uV = y
    rr = Rof(Uv, Vv)
    dlnF = -1/rr - 1/(2*Mn)
    dRdz = -4*Mn**2*np.exp(-rr/(2*Mn))/rr
    # Gamma^U_UU = d_U ln F = dlnF * V * dRdz ; Gamma^V_VV = dlnF * U * dRdz
    return [uU, uV, -dlnF*Vv*dRdz*uU**2, -dlnF*Uv*dRdz*uV**2]
def flow(Xs, tau):
    U0, V0 = -Xs, Xs
    c = 1/np.sqrt(Fof(Rof(U0, V0)))
    if tau == 0: return np.array([U0, V0])
    s = solve_ivp(rhs, [0, tau], [U0, V0, c, c], rtol=1e-12, atol=1e-14)
    return s.y[:2, -1]
h = 1e-5
rows = []
worst_eik = 0.0
minJ = 1e9
for Xs in [-0.3, -0.1, 0.0, 0.1, 0.3]:
    for tau in [-0.4, -0.1, 0.0, 0.1, 0.4]:
        P = flow(Xs, tau)
        J = np.column_stack([(flow(Xs + h, tau) - flow(Xs - h, tau))/(2*h), (flow(Xs, tau + h) - flow(Xs, tau - h))/(2*h)])
        Ji = np.linalg.inv(J)          # rows: d(X, tau)/d(U, V)
        tU, tV = Ji[1, 0], Ji[1, 1]
        eik = -4/Fof(Rof(*P))*tU*tV
        worst_eik = max(worst_eik, abs(eik + 1))
        minJ = min(minJ, abs(np.linalg.det(J)))
        rows.append([Xs, tau, float(P[0]), float(P[1]), float(np.linalg.det(J)), float(eik)])
res['d_grid'] = rows
res['d_max_abs_eikonal_plus_1'] = worst_eik
res['d_min_abs_jacobian'] = minJ
quads = sorted({(int(np.sign(round(r_[2], 12))), int(np.sign(round(r_[3], 12)))) for r_ in rows})
res['d_quadrants_hit'] = quads
print('(d) Gaussian-normal clock: max |g^ab tau_a tau_b + 1| = %.2e, min |det J| = %.4f, (sign U, sign V) hit: %s'
      % (worst_eik, minJ, quads))
ok_all &= worst_eik < 1e-6 and minJ > 1e-3 and {(-1, 1), (1, 1), (1, -1), (-1, -1)} <= set(quads)

res['all_ok'] = bool(ok_all)
print('ALL OK' if ok_all else 'FAIL')
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                 'bhs1_a10_k0_MUTATE.json' if MUT else 'bhs1_a10_k0.json'), 'w'), indent=1)
sys.exit(0 if ok_all else 1)
