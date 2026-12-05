"""RMF1: junction conditions of form B's action and the moving front.

Run:  PYTHONHASHSEED=0 OMP_NUM_THREADS=1 nice -n 17 python3 -I -B rmf1.py              -> rmf1.out / rmf1.json
      ... rmf1.py --mutate T1|T2|T3                                                    -> rmf1_MUTATE_T*.out / .json
Twins: T1 flips the side-1 charge flux in the jump set; T2 flips the downstream pressure in the momentum flux;
T3 flips the sign of h in the Bernoulli jump. Each must make a known answer fail.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import brentq

T0 = time.time()
MUT = None
if '--mutate' in sys.argv:
    MUT = sys.argv[sys.argv.index('--mutate') + 1]
    assert MUT in ('T1', 'T2', 'T3')
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TAG = 'rmf1' if MUT is None else f'rmf1_MUTATE_{MUT}'
LINES = []
RES = {'lane': 'RMF1', 'mutate': MUT,
       'note': 'kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.'}


def out(s=''):
    LINES.append(s)
    print(s, flush=True)


def z(e):
    return sp.simplify(sp.expand(e)) == 0


out('RMF1 junction conditions and moving front. Adopts nothing. kappa = 1/2 and 5.41 FITTED.'
    + (f'  [MUTATE {MUT}]' if MUT else ''))

# ============================================================== the PN jump set (one builder, used everywhere)
# states: density Pi_i, lab velocity v_i, enthalpy h_i, pressure p_i; surface speed s; w_i = v_i - s
def jump_set(P1, v1, h1, p1, P2, v2, h2, p2, s):
    w1, w2 = v1 - s, v2 - s
    j1 = P1 * w1
    if MUT == 'T1':
        j1 = -j1
    pp2 = -p2 if MUT == 'T2' else p2
    hs = -1 if MUT == 'T3' else 1
    return {
        'charge': P2 * w2 - j1,
        'momentum': (P2 * w2 ** 2 + pp2) - (P1 * w1 ** 2 + p1),
        'bernoulli': (hs * h2 + w2 ** 2 / 2) - (hs * h1 + w1 ** 2 / 2),
    }


KA = {}
# ============================================================== item 1: machine checks C1a-C1e
out('')
out('== item 1: junction set, machine checks')
Q, mu, K, n_ = sp.symbols('Q mu K n', positive=True)
p_Q = mu ** 2 * (Q - 1) ** 2 / (2 * K)
nc = mu ** 2 * (Q - 1) / K
epsp = mu ** 2 * Q * (Q - 1) / K            # coefficient of n n in T^Q (RTS1 section 3)
C = {}
C['C1a_eps_plus_p_minus_Q_nc'] = sp.simplify(epsp - Q * nc)
C['C1a_nc_minus_dp_dQ'] = sp.simplify(nc - sp.diff(p_Q, Q))
eps = epsp - p_Q
C['C1a_energy_per_charge_minus_(1+(Q-1)/2)'] = sp.simplify(eps / nc - (1 + (Q - 1) / 2))
C['C1a_p_over_nc_minus_(Q-1)/2'] = sp.simplify(p_Q / nc - (Q - 1) / 2)
out(f"C1a k-essence form of T^Q: eps+p-Q n_c = {C['C1a_eps_plus_p_minus_Q_nc']}; n_c - dp/dQ = {C['C1a_nc_minus_dp_dQ']}; "
    f"eps/n_c - (1+(Q-1)/2) = {C['C1a_energy_per_charge_minus_(1+(Q-1)/2)']}; p/n_c - (Q-1)/2 = {C['C1a_p_over_nc_minus_(Q-1)/2']}")

# C1b: canonical tensor of L(tau_t, tau_x) in 1+1; normal N = (-s, 1), tangent T = (1, s)
tt, tx, s = sp.symbols('tau_t tau_x s', real=True)
Lf = sp.Function('L')(tt ** 2 - tx ** 2)
J = [sp.diff(Lf, tt), sp.diff(Lf, tx)]           # J^m = dL/d(d_m tau)
dtau = [tt, tx]
Theta = [[J[m] * dtau[nn] - (1 if m == nn else 0) * Lf for nn in range(2)] for m in range(2)]
Nv, Tv = [-s, 1], [1, s]
ThNT = sum(Nv[m] * Theta[m][nn] * Tv[nn] for m in range(2) for nn in range(2))
JN = sum(Nv[m] * J[m] for m in range(2))
C['C1b_ThetaNT_minus_JN_dTtau'] = sp.simplify(ThNT - JN * (tt + s * tx))
out(f"C1b Theta^N_T - J^N d_T tau = {C['C1b_ThetaNT_minus_JN_dTtau']} (tangential energy flux = charge flux x phase rate)")

# C1c: phase continuity -> closure-B jump
v1, v2, h1, h2, P1, P2, p1, p2, Phi = sp.symbols('v1 v2 h1 h2 Pi1 Pi2 p1 p2 Phi', real=True)
psit1 = -(v1 ** 2 / 2 + h1 + Phi)
psit2 = -(v2 ** 2 / 2 + h2 + Phi)
phase_jump_rate = (psit2 + s * v2) - (psit1 + s * v1)          # d/dt [psi] along x = s t
shk1_B = s * (v2 - v1) - ((v2 ** 2 / 2 + h2) - (v1 ** 2 / 2 + h1))   # SHK1 printed: s[v] = [v^2/2 + h]
C['C1c_phase_minus_SHK1_B'] = sp.simplify(phase_jump_rate - shk1_B)
JS = jump_set(P1, v1, h1, p1, P2, v2, h2, p2, s)
C['C1c_bernoulli(jump_set)_plus_SHK1_B'] = sp.simplify(JS['bernoulli'] + shk1_B)
out(f"C1c d/dt[psi] - (s[v] - [v^2/2+h]) = {C['C1c_phase_minus_SHK1_B']}; jump_set Bernoulli + SHK1 B = "
    f"{C['C1c_bernoulli(jump_set)_plus_SHK1_B']}")

# C1d: lab energy of the harness vs j [B_w] given charge and momentum
F1, F2 = sp.symbols('F1 F2', real=True)
E1, E2 = P1 * v1 ** 2 / 2 + F1, P2 * v2 ** 2 / 2 + F2
pr1, pr2 = P1 * h1 - F1, P2 * h2 - F2           # p = Pi h - F
fE1, fE2 = (E1 + pr1) * v1, (E2 + pr2) * v2
Dlab = s * (E2 - E1) - (fE2 - fE1)              # zero iff lab energy conserved
w1s, w2s = v1 - s, v2 - s
j = P1 * w1s
sol_s = sp.solve(sp.Eq(P2 * w2s, P1 * w1s), s)[0]
mom = (P2 * w2s ** 2 + pr2) - (P1 * w1s ** 2 + pr1)
F2sol = sp.solve(sp.Eq(mom.subs(s, sol_s), 0), F2)[0]
Bw = (h2 + w2s ** 2 / 2) - (h1 + w1s ** 2 / 2)
resid_d = sp.simplify((Dlab + j * Bw).subs(s, sol_s).subs(F2, F2sol))
C['C1d_Dlab_plus_j_Bw'] = resid_d
out(f"C1d lab energy jump + j [h + w^2/2] given charge and momentum = {resid_d}")

# C1e: unitary-gauge radial reduction of the P sector
r = sp.symbols('r', positive=True)
Nf, Pf = sp.Function('N')(r), sp.Function('P')(r)
gam, a0s, Ks = sp.symbols('gamma a0 K_', positive=True)
Wf, Ff = sp.Function('W'), sp.Function('F')
Pi_r = sp.diff(r ** 2 * Pf, r) / r ** 2
L_orig = Nf * r ** 2 * (Pf * sp.diff(sp.log(Nf), r) - Wf(Ks * Pf) - gam * Ff(Pi_r))
L_div = -Nf * r ** 2 * (Pi_r + Wf(Ks * Pf) + gam * Ff(Pi_r))
C['C1e_Lorig_minus_Ldiv_minus_totalderiv'] = sp.simplify(sp.expand(L_orig - L_div - sp.diff(r ** 2 * Nf * Pf, r)))
EL = sp.euler_equations(L_div, [Pf], [r])[0].lhs
target = r ** 2 * (sp.diff(Nf * (1 + gam * sp.Subs(sp.diff(Ff(sp.Symbol('x')), sp.Symbol('x')), sp.Symbol('x'), Pi_r).doit()), r)
                   - Nf * Ks * sp.Subs(sp.diff(Wf(sp.Symbol('y')), sp.Symbol('y')), sp.Symbol('y'), Ks * Pf).doit())
C['C1e_EL_P_minus_target'] = sp.simplify(sp.expand(EL - target))
X = sp.Function('X')(r)
C['C1e_charge_divergence'] = sp.simplify(Nf * (sp.diff(r ** 2 * X, r) / r ** 2 + X * sp.diff(sp.log(Nf), r))
                                         - sp.diff(r ** 2 * Nf * X, r) / r ** 2)
out(f"C1e N sqrt(h) P.dlnN - [-N sqrt(h) Pi] - d_r(r^2 N P) = {C['C1e_Lorig_minus_Ldiv_minus_totalderiv']}; "
    f"EL_P - r^2 (d_r[N(1+gamma F')] - N K W') = {C['C1e_EL_P_minus_target']}; "
    f"N(D.X + X.DlnN) - D.(N X) = {C['C1e_charge_divergence']}")
c1_ok = all(sp.simplify(v) == 0 for v in C.values())
RES['item1_checks'] = {k: str(v) for k, v in C.items()}
RES['item1_checks_pass'] = bool(c1_ok)
out(f"item 1 checks: {'ALL PASS' if c1_ok else 'FAIL'}")

# ============================================================== known answers KA1, KA2, KA3
out('')
out('== known answers KA1-KA3')
# KA1: canonical scalar across timelike Sigma, L = -(1/2) g^{mn} d phi d phi -> in the frame of Sigma, L = (phi_T^2 - phi_N^2)/2
pT, pN1, pN2 = sp.symbols('phiT phiN1 phiN2', real=True)
Lsc = lambda pN: (pT ** 2 - pN ** 2) / 2
mom1 = sp.diff(Lsc(pN1), pN1)
mom2 = sp.diff(Lsc(pN2), pN2)
ka1_sol = sp.solve([sp.Eq(mom1, mom2)], [pN2], dict=True)
ka1 = all(sp.simplify(sl[pN2] - pN1) == 0 for sl in ka1_sol) and len(ka1_sol) == 1
KA['KA1_canonical_scalar_no_corner'] = bool(ka1)
out(f"KA1 canonical scalar: [dL/dphi_N] = 0 -> phi_N2 = {[sl[pN2] for sl in ka1_sol]}: only the trivial corner -> "
    f"{'PASS' if ka1 else 'FAIL'}")

# KA2: dust (h = p = 0). corner set -> trivial only; A-pair -> sticky shell with the adhesion loss
d1, d2, u1, u2 = sp.symbols('rho1 rho2 u1 u2', positive=True)
sv = sp.symbols('sv', real=True)
JSd = jump_set(d1, u1, 0, 0, d2, u2, 0, 0, sv)
sol_d = sp.solve([JSd['charge'], JSd['momentum']], [d2, u2], dict=True)
nontriv = [sl for sl in sol_d if sp.simplify(sl[u2] - u1) != 0]
ka2a = (len(nontriv) == 0)
# sticky shell: streams m1 at x1 dot = a, m2 at b collide; shell velocity from momentum; loss
m1, m2, a_, b_ = sp.symbols('m1 m2 a b', real=True)
Vsh = (m1 * a_ + m2 * b_) / (m1 + m2)
loss = (m1 * a_ ** 2 + m2 * b_ ** 2) / 2 - (m1 + m2) * Vsh ** 2 / 2
ka2b = z(loss - m1 * m2 * (a_ - b_) ** 2 / (2 * (m1 + m2)))
KA['KA2_dust_trivial_only'] = bool(ka2a)
KA['KA2_sticky_loss'] = bool(ka2b)
out(f"KA2 dust: charge+momentum solutions {sol_d}; nontrivial (rho2,u2) with rho>0: {len(nontriv)} -> "
    f"{'PASS' if ka2a else 'FAIL'}; sticky loss - m1 m2 (a-b)^2/(2(m1+m2)) = {sp.simplify(loss - m1*m2*(a_-b_)**2/(2*(m1+m2)))} -> "
    f"{'PASS' if ka2b else 'FAIL'}")

# KA3: SHK1 printed pairs. A: s[Pi] = [Pi v], s[Pi v] = [Pi v v + p]; B: s[Pi] = [Pi v], s[v] = [v^2/2 + h]
shkA_c = s * (P2 - P1) - (P2 * v2 - P1 * v1)
shkA_m = s * (P2 * v2 - P1 * v1) - ((P2 * v2 ** 2 + p2) - (P1 * v1 ** 2 + p1))
shkB_v = shk1_B
# compare as equation sets: momentum in the front frame equals SHK1's lab form modulo the charge equation
s_ch = sp.solve(JS['charge'], s)
ka3_m = bool(s_ch) and all(z((JS['momentum'] + shkA_m).subs(s, sc)) for sc in s_ch)
ka3 = (z(JS['charge'] + shkA_c) and ka3_m and z(JS['bernoulli'] + shkB_v))
KA['KA3_SHK1_pairs'] = bool(ka3)
out(f"KA3 jump_set charge + SHK1 A-charge = {sp.simplify(JS['charge'] + shkA_c)}; momentum + SHK1 A-momentum = "
    f"{sp.simplify(JS['momentum'] + shkA_m)} (= 0 on the charge equation: {ka3_m}); Bernoulli + SHK1 B = {sp.simplify(JS['bernoulli'] + shkB_v)} -> "
    f"{'PASS' if ka3 else 'FAIL'}")

# ============================================================== item 2: equal-area theorem and convexity
out('')
out('== item 2: the deciding equation and convexity')
# [B_w] for a charge+momentum (closure A) jump equals Integral_{V1}^{V2} (chord - p) dV  (p-system, V = 1/Pi)
Vv, V1s, V2s, msq = sp.symbols('V V1 V2 m2', positive=True)
pV = sp.Function('pf')
# along the isentrope h(V) = int V dp = [V p] - int p dV; closure A: p + m^2 V const, w = m V
hjump = V2s * pV(V2s) - V1s * pV(V1s) - sp.Integral(pV(Vv), (Vv, V1s, V2s))
m2expr = -(pV(V2s) - pV(V1s)) / (V2s - V1s)
Bjump = hjump + m2expr * (V2s ** 2 - V1s ** 2) / 2
chord_area = (pV(V1s) + pV(V2s)) * (V2s - V1s) / 2 - sp.Integral(pV(Vv), (Vv, V1s, V2s))
eqarea = sp.simplify(Bjump - chord_area)
RES['item2_equal_area_identity_residual'] = str(eqarea)
out(f"deciding identity: [h + w^2/2] on a charge+momentum jump - Integral(chord - p dV) = {eqarea}")

# convexity tests
y, a0y = sp.symbols('y a0', positive=True)
Wp = (a0y ** 2 / K) * (-y / a0y - sp.log(1 - y / a0y))
C2 = {}
C2['C2a_W2'] = str(sp.simplify(sp.diff(Wp, y, 2)))
Lprime = y ** 2 / (a0y + y)        # y mu(y/a0), mu(x) = x/(1+x)
C2['C2b_L2'] = str(sp.factor(sp.diff(Lprime, y)))
out(f"C2a W''(p) = {C2['C2a_W2']}  (> 0 on [0, a0): strictly convex)")
out(f"C2b law Lagrangian L''(y) = {C2['C2b_L2']}  (> 0 for y > 0)")

form = json.loads((REPO / 'action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json').read_text())
qq = sp.symbols('q', positive=True)
pieces = [(sp.Rational(lo), sp.Rational(hi), sp.sympify(e, locals={'q': qq})) for lo, hi, e in form['pieces']]
pieces.append((sp.Integer(1), sp.oo, sp.Integer(1)))
# build f', f exactly with f(0) = f'(0) = 0
fp_pieces, f_pieces = [], []
acc1, acc0 = sp.Integer(0), sp.Integer(0)
for lo, hi, e in pieces:
    fp = sp.integrate(e, (qq, lo, qq)) + acc1
    fv = sp.integrate(fp, (qq, lo, qq)) + acc0
    fp_pieces.append((lo, hi, sp.expand(fp)))
    f_pieces.append((lo, hi, sp.expand(fv)))
    if hi != sp.oo:
        acc1, acc0 = fp.subs(qq, hi), fv.subs(qq, hi)
c6 = f_pieces[0][2].coeff(qq, 6)
C2['C2c_f_first_piece_coefficient'] = str(c6)
C2['C2c_matches_RTS1_122363904/44610575'] = bool(c6 == sp.Rational(122363904, 44610575))
C2['C2c_fprime_at_1'] = str(sp.nsimplify(fp_pieces[-2][2].subs(qq, 1)))
minf2, band_neg = [], []
for lo, hi, e in pieces:
    if hi == sp.oo:
        minf2.append(('[1,oo)', 1.0))
        continue
    poly = sp.Poly(e, qq)
    nroots = poly.count_roots(lo, hi)
    xs = np.linspace(float(lo), float(hi), 20001)
    ev = sp.lambdify(qq, e, 'numpy')(xs)
    minf2.append((f'[{lo},{hi}]', float(np.min(ev)), int(nroots)))
C2['C2c_min_f2_per_piece(min, real roots in closed interval)'] = minf2
f2_ok = all(m[1] >= -1e-12 for m in minf2)
out(f"C2c blend: f = {c6} q^6 on [0,1/2] (RTS1 constant: {C2['C2c_matches_RTS1_122363904/44610575']}); f'(1) = "
    f"{C2['C2c_fprime_at_1']}; min f'' per piece {minf2} -> f'' >= 0: {f2_ok}; f = 0 for q <= 0 (not strictly convex)")

# C2d: p''(V) proportional to 3 f'' + q f'''  (V = 1/q)
pq = None
G3 = []
for lo, hi, e in pieces:
    G3.append((lo, hi, sp.expand(3 * e + qq * sp.diff(e, qq))))
qg = np.arange(0.0005, 3.0000001, 0.0001)


_LCACHE = {}


def piece_eval(plist, qv):
    outv = np.full_like(qv, np.nan)
    for lo, hi, e in plist:
        ck = (id(plist), str(lo), str(hi))
        if ck not in _LCACHE:
            _LCACHE[ck] = sp.lambdify(qq, e, 'numpy')
        fl = _LCACHE[ck]
        hi_f = float(hi) if hi != sp.oo else np.inf
        msk = (qv > float(lo)) & (qv <= hi_f)
        outv[msk] = np.broadcast_to(fl(qv[msk]), qv[msk].shape)
    return outv


g3v = piece_eval(G3, qg)
neg = qg[g3v < 0]
band = (float(neg.min()), float(neg.max())) if neg.size else None
# polish band ends
def g3f(x):
    return float(piece_eval(G3, np.array([x]))[0])
if band:
    lo_b = brentq(g3f, band[0] - 2e-4, band[0] + 1e-4) if g3f(band[0] - 2e-4) * g3f(band[0] + 1e-4) < 0 else band[0]
    hi_b = brentq(g3f, band[1] - 1e-4, band[1] + 2e-4) if g3f(band[1] - 1e-4) * g3f(band[1] + 2e-4) < 0 else band[1]
    band = (lo_b, hi_b)
C2['C2d_band_p_concave_in_V'] = band
ka3b = band is not None and abs(band[0] - 0.540) <= 0.002 and abs(band[1] - 0.908) <= 0.002
KA['KA3_BL2D3_band'] = bool(ka3b)
out(f"C2d p''(V) ~ 3f'' + q f''' < 0 on q in {band} (BL2D3: [0.540, 0.908]) -> {'PASS' if ka3b else 'FAIL'}")
# C2e dust K(Q) and m6
Vp = sp.symbols('Vp', positive=True)
C2['C2e_dust_pV2'] = str(sp.simplify(sp.diff(K / (2 * mu ** 2 * Vp ** 2), Vp, 2)))
C2['C2e_m6_pV2'] = str(sp.simplify(sp.diff(sp.Rational(5, 6) * Vp ** -6, Vp, 2)))
out(f"C2e K(Q) dust p(V) = K/(2 mu^2 V^2): p'' = {C2['C2e_dust_pV2']}; m6 p(V) = (5/6) V^-6: p'' = {C2['C2e_m6_pV2']} "
    f"(both > 0: no corner)")

# C2f equal-area chords for the blend
pp_pieces = [(lo, hi, sp.expand(qq * fp - fv)) for (lo, hi, fp), (_, _, fv) in zip(fp_pieces, f_pieces)]
I_pieces, accI = [], sp.Integer(0)
for lo, hi, e in pp_pieces:
    lo_e = lo if lo > 0 else sp.Rational(1, 10 ** 9)
    Ie = sp.integrate(sp.expand(e / qq ** 2), (qq, lo, qq)) + accI if lo > 0 else sp.integrate(sp.expand(e / qq ** 2), (qq, 0, qq))
    I_pieces.append((lo, hi, Ie))
    if hi != sp.oo:
        accI = Ie.subs(qq, hi)
pgrid = np.arange(0.001, 3.0000001, 0.001)
p_of = lambda x: piece_eval(pp_pieces, np.atleast_1d(np.asarray(x, float)))
I_of = lambda x: piece_eval(I_pieces, np.atleast_1d(np.asarray(x, float)))
pv, Iv = p_of(pgrid), I_of(pgrid)


def area(q1, q2, p1v=None, p2v=None, I1=None, I2=None):
    # Integral_{V1}^{V2} (chord - p) dV, V = 1/q; Integral p dV = -(I(q2) - I(q1)), I = int p/q^2 dq
    p1v = p_of(q1)[0] if p1v is None else p1v
    p2v = p_of(q2)[0] if p2v is None else p2v
    I1 = I_of(q1)[0] if I1 is None else I1
    I2 = I_of(q2)[0] if I2 is None else I2
    return (p1v + p2v) * (1 / q2 - 1 / q1) / 2 + (I2 - I1)


Amat = area(pgrid[:, None], pgrid[None, :], pv[:, None], pv[None, :], Iv[:, None], Iv[None, :])
pairs = []
for i, q1 in enumerate(pgrid):
    row = Amat[i]
    sg = np.sign(row)
    idx = np.where(sg[:-1] * sg[1:] < 0)[0]
    for k in idx:
        if abs(pgrid[k] - q1) <= 0.0025 or abs(pgrid[k + 1] - q1) <= 0.0025:
            continue
        try:
            q2 = brentq(lambda x: area(q1, x), pgrid[k], pgrid[k + 1], xtol=1e-12)
        except ValueError:
            continue
        pairs.append((float(q1), float(q2)))
if pairs:
    pa = np.array(pairs)
    eqa = {'n_pairs_on_grid': int(len(pairs)), 'q_low_side_range': [float(np.min(np.minimum(pa[:, 0], pa[:, 1]))),
                                                                     float(np.max(np.minimum(pa[:, 0], pa[:, 1])))],
           'q_high_side_range': [float(np.min(np.maximum(pa[:, 0], pa[:, 1]))), float(np.max(np.maximum(pa[:, 0], pa[:, 1])))],
           'examples': [pairs[0], pairs[len(pairs) // 2], pairs[-1]]}
    # the most extreme pair (widest)
    wid = pa[np.argmax(np.abs(pa[:, 1] - pa[:, 0]))]
    eqa['widest_pair'] = [float(wid[0]), float(wid[1])]
    # Lax / sonic character of the widest pair, momentum-flux slope m^2 = -(p2-p1)/(V2-V1)
    qa, qb = sorted(wid)
    m2v = -(p_of(qb)[0] - p_of(qa)[0]) / (1 / qb - 1 / qa)
    c2 = lambda x: float(x * piece_eval(pieces, np.array([x]))[0])        # c^2 = Pi F'' in b-units: q f''
    eqa['widest_pair_mass_flux_sq'] = float(m2v)
    eqa['widest_pair_w2_over_c2_low_high'] = [float(m2v / qa ** 2 / c2(qa)), float(m2v / qb ** 2 / c2(qb))]
else:
    eqa = {'n_pairs_on_grid': 0}
C2['C2f_equal_area'] = eqa
out(f"C2f equal-area (all-three-conserved) jumps of the blend, q in (0, 3]: {eqa}")
RES['item2_convexity'] = {k: (v if not isinstance(v, sp.Basic) else str(v)) for k, v in C2.items()}

# word for item 2 from the derived set (S_act = all three: charge from E3, momentum from E4/Israel with S_ab = 0,
# Bernoulli from [tau] = 0); the machine checks C1b-C1d tie them together
S_act = ['charge', 'momentum', 'bernoulli'] if c1_ok else None
if S_act is None:
    w2 = 'NOT DECIDED (item 1 checks failed)'
elif set(S_act) == {'charge', 'momentum'}:
    w2 = 'THE ACTION FIXES CLOSURE A'
elif set(S_act) == {'charge', 'bernoulli'}:
    w2 = 'THE ACTION FIXES CLOSURE B'
else:
    w2 = 'THE ACTION FIXES NEITHER'
RES['item2_S_act'] = S_act
RES['item2_word'] = w2
out(f"item 2 word: {w2}; S_act = {S_act}; count: 3 jump equations, unknowns (downstream Pi, v, front speed s) = 3 per "
    f"upstream state; trivial root always; nontrivial iff the equal-area chord exists (C2f)")

# ============================================================== item 3: the moving front
out('')
out('== item 3a: front from the falling clock to CKC1 held state')
# Newtonian, symbolic, through jump_set (lab frame = downstream rest frame; upstream infall v1 = -u; front speed s = V)
u, V, n1, n2, e2 = sp.symbols('u V n1 n2 e2', positive=True)
h2n = 2 * e2
JSf = jump_set(n1, -u, 0, 0, n2, 0, h2n, n2 * e2, V)
solN = sp.solve([JSf['charge'], JSf['momentum'], JSf['bernoulli']], [V, n1, u], dict=True)
solN = [sl for sl in solN if all(sp.simplify(sl[x]).is_positive is not False for x in (V, n1, u))]
out(f"Newtonian solutions (V, n1, u) with downstream at rest, e2 = h2/2: {solN}")
newt = solN[0] if solN else None
if newt is not None:
    req_e_newt = sp.simplify(newt[u] ** 2 / 2)
    out(f"  required infall energy per unit charge u^2/2 = {req_e_newt} (to compare with e2: price = e2 = c_in)")
    # lab-energy check
    E_lab = sp.simplify((V * (n2 * e2 - n1 * u ** 2 / 2) - (0 - (-n1 * u * u ** 2 / 2))).subs(newt))
    out(f"  lab energy balance residual on the solution: {E_lab}")
else:
    req_e_newt = None

# relativistic (c = 1): upstream dust (eps1 = n1(1 + h1/2), p1 = n1 h1/2, h1 the P9 enthalpy), downstream at rest
bt, g_ = sp.symbols('beta gamma', positive=True)
h1s = sp.symbols('h1', nonnegative=True)
eps1, pr1r = n1 * (1 + h1s / 2), n1 * h1s / 2
w_ = eps1 + pr1r
eps2r, pr2r = n2 * (1 + e2), n2 * e2
sgn_c = -1 if MUT == 'T1' else 1
pr2m = -pr2r if MUT == 'T2' else pr2r
eq_c = sp.Eq(V * (g_ * n1 - n2), sgn_c * (-g_ * bt * n1) - 0)
eq_e = sp.Eq(V * ((w_ * g_ ** 2 - pr1r) - eps2r), w_ * g_ ** 2 * (-bt) - 0)
eq_m = sp.Eq(V * (w_ * g_ ** 2 * (-bt) - 0), (w_ * g_ ** 2 * bt ** 2 + pr1r) - pr2m)
solR = sp.solve([eq_c.subs(h1s, 0), eq_e.subs(h1s, 0), eq_m.subs(h1s, 0)], [V, n1, e2], dict=True)
out(f"relativistic solutions (V, n1, e2) at h1 = 0: {[{k: sp.simplify(v_) for k, v_ in sl.items()} for sl in solR]}")
relok = False
if solR:
    sR = solR[0]
    e2R = sp.simplify(sR[e2].subs(g_, 1 / sp.sqrt(1 - bt ** 2)))
    out(f"  e2 required = {sp.simplify(sR[e2])} (gamma - 1 expected)")
    ser = sp.series(e2R, bt, 0, 6).removeO()
    out(f"  series in beta: {ser}")
    # phase (Bernoulli) check, front frame: gamma (1 + beta V) = 1 + 2 e2  (Q1 = 1, Q2 = 1 + 2 e2)
    ph = sp.simplify((g_ * (1 + bt * sR[V]) - (1 + 2 * sR[e2])))
    out(f"  phase continuity residual gamma(1 + beta V) - Q2 = {ph}")
    # KA5: Newtonian limit
    VN = sp.series(sp.simplify(sR[V].subs(g_, 1 / sp.sqrt(1 - bt ** 2))), bt, 0, 3).removeO()
    n1N = sp.series(sp.simplify((sR[n1] / n2).subs(g_, 1 / sp.sqrt(1 - bt ** 2))), bt, 0, 3).removeO()
    out(f"  V series {VN}; n1/n2 series {n1N}")
    ka5 = (z(sp.series(e2R, bt, 0, 3).removeO() - bt ** 2 / 2) and z(VN.coeff(bt, 1) - sp.Rational(1, 2))
           and z(n1N.subs(bt, 0) - sp.Rational(1, 3)) and z(ph))
    relok = True
    RES['item3a_relativistic_exact'] = {'V': str(sp.simplify(sR[V])), 'n1': str(sp.simplify(sR[n1])),
                                       'e2': str(sp.simplify(sR[e2])), 'e2_series': str(ser), 'phase_residual': str(ph)}
else:
    ka5 = False
KA['KA5_relativistic_to_newtonian'] = bool(ka5)
out(f"KA5 relativistic -> Newtonian (e2 -> beta^2/2, V -> beta/2, n1/n2 -> 1/3, phase holds): {'PASS' if ka5 else 'FAIL'}")
RES['item3a_newtonian_solution'] = [{str(k): str(v_) for k, v_ in sl.items()} for sl in solN]

# ---- numbers per cell (CKC1 conventions)
G = 6.67430e-11
MSUN = 1.98847e30
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
CL = 299792458.0
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
FOOT = ['canonical', 'alt']
CEIL = {'canonical': 1.00, 'alt': 0.765}
MU_P9 = 1e9
LSTAR = 25 * KPC / 1e3
CPF1 = json.loads((REPO / 'closure_2026_11_21/CPF1_clock_past_the_fold/cpf1_screen.json').read_text())['b2']
CKC1 = json.loads((REPO / 'closure_2026_11_28/CKC1_count_key_carrier/ckc1.json').read_text())['U1']


def Xlaw(x):
    return (math.sqrt(1 + 4 * x * x) - 1) / 2


cells = {}
ka4_err = 0.0
for f in FOOT:
    a0 = A0[f]
    rho_DE = 4 * a0 ** 2 / (G * CL ** 2)
    for mlog in ['9.4', '10.45', '10.7', '10.9']:
        for kk in [2, 3]:
            key = f'{f}|{mlog}|{kk}'
            Mb = 10 ** float(mlog) * MSUN
            rM = math.sqrt(G * Mb / a0)
            vf2 = math.sqrt(G * Mb * a0)
            Rk = CPF1[f][f'{mlog}|{kk}']['R_k'] * KPC
            x = Rk / rM
            rho_law = Mb * (2 * x / math.sqrt(1 + 4 * x * x)) / rM / (4 * math.pi * Rk ** 2)
            mu_in = CEIL[f] / MPC
            h_in = 4 * math.pi * G * rho_law / mu_in ** 2
            c_in = h_in / 2
            KE = G * 60.5 * Mb / Rk
            # Newtonian front, from the symbolic solution
            if newt is None:                           # no Newtonian solution from the jump set
                u_req, V_req = float('nan'), float('nan')
            else:                                      # from the symbolic solution of the jump set (e2 = c_in)
                u_req = float(newt[u].subs(e2, c_in))
                V_req = float(newt[V].subs(e2, c_in))
            e_req = u_req ** 2 / 2
            cost_N = e_req / KE
            ref = CKC1[key]['cost_over_KE']
            e_ka4 = abs(cost_N / ref - 1)
            ka4_err = max(ka4_err, math.inf if math.isnan(e_ka4) else e_ka4,
                          abs(c_in / (CKC1[key]['c_in_vf2'] * vf2) - 1))
            # relativistic: e2 = gamma - 1 exactly; required gamma = 1 + c_in/c^2
            gam_req = 1 + c_in / CL ** 2
            beta_req = math.sqrt(1 - 1 / gam_req ** 2)
            beta_N = u_req / CL
            V_R = (gam_req - 1) / (gam_req * beta_req) * CL
            n1_over_n2_R = V_R / CL / (gam_req * (beta_req + V_R / CL))
            u_av = math.sqrt(2 * KE)
            b_av = u_av / CL
            B_R = (1 / math.sqrt(1 - b_av ** 2) - 1) * CL ** 2
            cost_R = c_in / B_R
            dB_pot = KE ** 2 / CL ** 2
            rel_change = cost_R / cost_N - 1
            # P9 enthalpy of the upstream dust at n1 = n2/3
            h1_P9 = 4 * math.pi * G * (rho_law / 3) / (MU_P9 / MPC) ** 2
            # literal framing: upstream speed u_av, downstream rest on mu_in EOS -> rho2 = u_av^2 mu_in^2 /(4 pi G)
            rho2_lit = u_av ** 2 * mu_in ** 2 / (4 * math.pi * G)
            # ---- 3b: the law's polarization state at R_k (P9)
            gN = G * Mb / Rk ** 2
            g = 0.5 * (gN + math.sqrt(gN ** 2 + 4 * gN * a0))
            uu = g / a0
            yy = uu / (1 + uu)
            W = a0 ** 2 / (4 * math.pi * G) * (-yy - math.log1p(-yy))         # J/m^3
            Pi = rho_law                                                       # kg/m^3
            qv = Pi / rho_DE
            fq = qv ** 2 / 2 if qv >= 1 else float('nan')
            gF = 2 * math.pi * G * LSTAR ** 2 * rho_DE ** 2 * fq                # gamma_L F c^2, J/m^3
            gpF = 2 * math.pi * G * LSTAR ** 2 * rho_DE ** 2 * (qv * qv - fq)   # gamma_L (Pi F' - F) c^2
            eP = (W + gF) / Pi                                                  # m^2/s^2 per unit charge
            p2 = -W + gpF                                                       # normal stress
            n1n2_bulk = p2 / (2 * (W + gF) + p2)
            C_law = Xlaw(x)
            cells[key] = dict(R_k_kpc=Rk / KPC, v_f_kms=math.sqrt(vf2) / 1e3, rho_law=rho_law, c_in_vf2=c_in / vf2,
                              KE_max_vf2=KE / vf2, u_req_N_kms=u_req / 1e3, V_req_N_kms=V_req / 1e3,
                              cost_over_KE_N=cost_N, CKC1_cost_over_KE=ref, payable_N=cost_N <= 1,
                              gamma_req_minus_1=gam_req - 1, beta_req_R=beta_req, beta_req_N=beta_N,
                              beta_R_over_beta_N_minus_1=beta_req / beta_N - 1, V_R_kms=V_R / 1e3,
                              n1_over_n2_R=n1_over_n2_R, beta_av=b_av, B_R_over_KE_minus_1=B_R / KE - 1,
                              cost_over_B_R=cost_R, rel_change_cost_R_vs_N=rel_change,
                              potential_depth_bound_rel=dB_pot / KE, payable_R=cost_R <= 1,
                              h1_P9_over_c_in=h1_P9 / c_in, rho2_literal_over_rho_law=rho2_lit / rho_law,
                              q_at_Rk=qv, W_over_Pi_vf2=W / Pi / vf2, gF_over_W=gF / W, eP_vf2=eP / vf2,
                              eP_over_KE=eP / KE, p2_over_W=p2 / W, n1_over_n2_bulk_3b=n1n2_bulk,
                              C_law_Mb=C_law, polarization_charge_inside_front_Mb=0.0)
KA['KA4_CKC1_price_maxrel'] = ka4_err
KA['KA4'] = bool(ka4_err <= 1e-3)  # nan (no solution) compares False
out(f"KA4 Newtonian front price vs CKC1 (16 cells): max rel {ka4_err:.2e} -> {'PASS' if KA['KA4'] else 'FAIL'}")
out('')
out('cell | R_k kpc | c_in/v_f^2 | KE_max/v_f^2 | cost/KE (N) | CKC1 | u_req N km/s | V N km/s | gamma_req-1 | '
    'beta_R/beta_N-1 | beta_av | cost/B_R | rel change R vs N | pot. bound | h1(P9)/c_in | rho2/rho_law (literal)')
for key, c in cells.items():
    out(f"{key} | {c['R_k_kpc']:.1f} | {c['c_in_vf2']:.4g} | {c['KE_max_vf2']:.4g} | {c['cost_over_KE_N']:.4g} | "
        f"{c['CKC1_cost_over_KE']:.4g} | {c['u_req_N_kms']:.0f} | {c['V_req_N_kms']:.0f} | {c['gamma_req_minus_1']:.3e} | "
        f"{c['beta_R_over_beta_N_minus_1']:.2e} | {c['beta_av']:.3e} | {c['cost_over_B_R']:.4g} | "
        f"{c['rel_change_cost_R_vs_N']:.2e} | {c['potential_depth_bound_rel']:.2e} | {c['h1_P9_over_c_in']:.1e} | "
        f"{c['rho2_literal_over_rho_law']:.4g}")

out('')
out('== item 3b: the action at P9, standing state = the law\'s polarization (charge, energy, stress at R_k)')
out('cell | q = Pi/rho_DE | W/(Pi v_f^2) | gamma F / W | e_P/v_f^2 | e_P/KE_max | normal stress / W | '
    'n1/n2 from bulk eqs (no layer) | C_law (M_b) the law needs inside | polarization charge inside a front with P = 0 outside')
for key, c in cells.items():
    out(f"{key} | {c['q_at_Rk']:.1f} | {c['W_over_Pi_vf2']:.4f} | {c['gF_over_W']:.2e} | {c['eP_vf2']:.4f} | "
        f"{c['eP_over_KE']:.4f} | {c['p2_over_W']:.8f} | {c['n1_over_n2_bulk_3b']:.6f} | {c['C_law_Mb']:.2f} | 0 (identity C1e)")

# words
ka_all = all(v for k, v in KA.items() if isinstance(v, bool))
words3 = {}
for f in FOOT:
    cs = [c for k, c in cells.items() if k.startswith(f + '|')]
    if not ka_all:
        wa = 'NOT DECIDED (a known answer fails)'
    elif newt is None or not relok:
        wa = 'NO FRONT SATISFIES THE JUNCTION CONDITIONS'
    else:
        npay = sum(c['payable_R'] for c in cs)
        if npay >= 1:
            wa = f'A FRONT EXISTS AND THE INFALL PAYS FOR IT ({npay} of 8)'
        else:
            mx = max(abs(c['rel_change_cost_R_vs_N']) for c in cs)
            mxb = max(c['potential_depth_bound_rel'] for c in cs)
            wa = (f'A FRONT EXISTS BUT THE PRICE STANDS (relativistic correction of relative size <= {mx:.1e} '
                  f'kinematic, <= {mxb:.1e} potential depth; cost/budget {min(c["cost_over_B_R"] for c in cs):.4g}-'
                  f'{max(c["cost_over_B_R"] for c in cs):.4g}; payable 0 of 8)')
    # 3b: the charge identity: polarization charge enclosed = flux of N(1+gamma F')P through a surface where P = 0
    wb = ('NOT DECIDED (a known answer fails)' if not ka_all else
          'NO FRONT SATISFIES THE JUNCTION CONDITIONS (charge: the polarization charge inside the front is the flux '
          'of N(1 + gamma_L F\')P through its outer side, 0 where P = 0, so the dust charge cannot become the law\'s '
          'charge; bulk equations without the layer need n1/n2 = '
          f'{min(c["n1_over_n2_bulk_3b"] for c in cs):.4f} to {max(c["n1_over_n2_bulk_3b"] for c in cs):.4f} (momentum))')
    words3[f] = {'3a': wa, '3b': wb}
    out(f"[{f}] item 3a: {wa}")
    out(f"[{f}] item 3b: {wb}")
RES['item3_cells'] = cells
RES['item3_words'] = words3
RES['known_answers'] = KA
RES['known_answers_all_pass'] = bool(ka_all)
out('')
out(f"known answers: {json.dumps({k: (v if isinstance(v, bool) else float(v)) for k, v in KA.items()})}")
out(f"ALL KNOWN ANSWERS PASS: {ka_all}")
out(f"runtime {time.time() - T0:.1f} s")
(HERE / f'{TAG}.out').write_text('\n'.join(LINES) + '\n')
(HERE / f'{TAG}.json').write_text(json.dumps(RES, indent=1, default=str))
sys.exit(0 if (ka_all or MUT) else 1)
