#!/usr/bin/env python3
"""NEON09: the open corners of NEON07 part B (the gauged clock). Criteria: CRITERIA.md (sha in CRITERIA_SHA256.txt);
amendments in AMENDMENTS.md.
  nice -n 10 python3 -I -B neon09.py                  -> neon09.out / .json
  nice -n 10 python3 -I -B neon09.py MT1|MT2|MT3|MT4  -> neon09_MTn.out / .json (wrong twins)
The disc numerics of Q3-D are in neon09_disc.py.
Written by Claude (Opus) as a follow-up to NEON07 on an opening named in round 3 to Gemini's Neon; not Neon's work.
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import hashlib, json, math, sys, time
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MODE = sys.argv[1] if len(sys.argv) > 1 else 'main'
assert MODE in ('main', 'MT1', 'MT2', 'MT3', 'MT4')
T0 = time.time(); LOG = []; RES = {'lane': 'NEON09', 'mode': MODE, 'checks': {}}
def out(s=''):
    LOG.append(str(s)); print(s, flush=True)
def check(name, expr, note=''):
    e = sp.simplify(expr)
    ok = (e == 0)
    RES['checks'][name] = dict(residual=str(e), ok=bool(ok), note=note)
    out(f"{name}: residual {e}  -> {'PASS' if ok else 'FAIL'}  {note}")
    return bool(ok)
def flag(name, ok, note=''):
    RES['checks'][name] = dict(ok=bool(ok), note=note)
    out(f"{name}: {'PASS' if ok else 'FAIL'}  {note}")
    return bool(ok)

RES['criteria_sha256'] = hashlib.sha256((HERE / 'CRITERIA.md').read_bytes()).hexdigest()
out(f'NEON09 {MODE}. kappa = 1/2 and 5.41 FITTED. Adopts nothing.')
out(f"criteria sha256 {RES['criteria_sha256']}")

# ---------------- constants (SI)
G = 6.67430e-11; C = 2.99792458e8; MPC = 3.0856775814913673e22; KPC = MPC / 1e3
MSUN = 1.98847e30; AU = 1.495978707e11; GMSUN = 1.32712440018e20
KK = 4 * np.pi * G
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
FOOT = ('canonical', 'alt')
RR = json.load(open(ROOT / 'closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json'))['rows']
KD1 = json.load(open(ROOT / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))['footings']
R3 = {f: RR[f'{f}|z0.0|k3|10.45']['R_k_kpc'] * KPC for f in FOOT}
RHO_C0 = {f: KD1[f]['setting']['omega_d'] * 3 * (100e3 / MPC)**2 / (8 * np.pi * G) for f in FOOT}
LSTAR = {'canonical': 21.7 * KPC / 1e3, 'alt': 22.9 * KPC / 1e3}      # AEK1 aek1_numbers.py LSTAR_PC
# PROVISIONAL (from memory)
T_CMB = 2.7255; N_EFF = 3.046; A_RAD = 7.5657e-16; KB = 1.380649e-23; MEV = 1.602176634e-13
def rM(logM, a0):
    return math.sqrt(G * 10**logM * MSUN / a0)
RES['inputs'] = dict(R3_kpc={f: R3[f] / KPC for f in FOOT}, rho_c0={f: RHO_C0[f] for f in FOOT})

# =====================================================================================================  Q1 V0 (1+1)
out('\n=== Q1 V0: the Noether identity of the gauge-invariant family (1+1, generic L(F01, D0, D1)) ===')
t, x = sp.symbols('t x', real=True)
q = sp.symbols('q_B', nonzero=True, real=True)
B0 = sp.Function('B0')(t, x); B1 = sp.Function('B1')(t, x); tau = sp.Function('tau')(t, x)
Lg = sp.Function('L')
f01, d0, d1 = sp.symbols('F01 D0 D1')
if MODE == 'MT1':
    F01 = sp.diff(B0, t)                 # twin: index error, F_01 := d_t B_0
else:
    F01 = sp.diff(B1, t) - sp.diff(B0, x)
D0 = sp.diff(tau, t) - q * B0; D1 = sp.diff(tau, x) - q * B1
Lagr = Lg(F01, D0, D1)
def EL2(Lag, fld):
    return (sp.diff(Lag, fld) - sp.diff(sp.diff(Lag, sp.diff(fld, t)), t) - sp.diff(sp.diff(Lag, sp.diff(fld, x)), x))
eB0 = EL2(Lagr, B0)
LD0 = sp.diff(Lg(f01, d0, d1), d0).subs({f01: F01, d0: D0, d1: D1})
LF = sp.diff(Lg(f01, d0, d1), f01).subs({f01: F01, d0: D0, d1: D1})
# identity: EL(B0) = -q L_D0 + d_x L_F   (G^{x0} = L_F up to sign)
ident = sp.simplify(eB0 - (-q * LD0 + sp.diff(LF, x)))
ok_ident = (ident == 0)
RES['checks']['V0_noether_identity'] = dict(ok=bool(ok_ident), residual=str(ident)[:200])
out(f"V0_noether_identity: EL(B_0) = -q_B L_D0 + d_x L_F (L_D0 = the tau-shift charge density): {'PASS' if ok_ident else 'FAIL'}")
# homogeneous configuration: B0(t), B1 = 0, tau(t)
b0t = sp.Function('b0')(t); taut = sp.Function('T')(t)
hom = {B0: b0t, B1: 0, tau: taut}
eB0_h = sp.simplify(eB0.subs(hom).doit())
LD0_h = sp.simplify(LD0.subs(hom).doit())
resid_h = sp.simplify(eB0_h + q * LD0_h)
v0_hom = flag('V0_homogeneous_charge_zero', resid_h == 0,
              'on a homogeneous slice EL(B_0) = -q_B L_D0 exactly, so q_B != 0 forces the charge density L_D0 = 0')
if MODE == 'MT1':
    RES['MT1_bites'] = bool(resid_h != 0)
    flag('MT1_twin_bites', resid_h != 0, f'index-error twin: homogeneous EL(B_0) + q L_D0 = {str(resid_h)[:120]} != 0 (charge not forced)')

# =====================================================================================================  Q1 3+1 FRW checks
out('\n=== Q1: explicit 3+1 FRW B_0 equations of V1-0, V2, V3a-c, Q2 coupling, alpha_B coupling; V1a, V1b ===')
X4 = sp.symbols('t x y z', real=True)
tt = X4[0]
Nf = sp.Function('N')(tt); af = sp.Function('a')(tt)
gdn = sp.diag(-Nf**2, af**2, af**2, af**2); gup = gdn.inv(); sqg = Nf * af**3
mu, Kq = sp.symbols('mu K', positive=True)
mB = sp.symbols('m_B', positive=True)
alB, alD, th0, kcfj = sp.symbols('alpha_B alpha_D theta_0 k_CFJ', real=True)
fQ = sp.Function('f'); thQ = sp.Function('theta'); Vf = sp.Function('V')
Bv = [sp.Function(f'B{i}')(*X4) for i in range(4)]
tv = sp.Function('tau')(*X4)
Pv = [sp.Function(f'P{i}')(*X4) for i in range(4)]
Av = [sp.Function(f'A{i}')(*X4) for i in range(4)]       # u's acceleration (upper index), held fixed
u_dn = [-Nf, 0, 0, 0]
u_up = [gup[m, n] * u_dn[n] for m in range(4) for n in range(4)]
u_up = [sum(gup[m, n] * u_dn[n] for n in range(4)) for m in range(4)]
Dt = [sp.diff(tv, X4[m]) - q * Bv[m] for m in range(4)]
QB = sp.sqrt(-sum(gup[m, n] * Dt[m] * Dt[n] for m in range(4) for n in range(4)))
Fdn = [[sp.diff(Bv[n], X4[m]) - sp.diff(Bv[m], X4[n]) for n in range(4)] for m in range(4)]
Fup = [[sum(gup[m, a_] * gup[n, b_] * Fdn[a_][b_] for a_ in range(4) for b_ in range(4)) for n in range(4)] for m in range(4)]
F2 = sum(Fdn[m][n] * Fup[m][n] for m in range(4) for n in range(4))
eps = sp.LeviCivita
FFd = sum(eps(m, n, a_, b_) * Fdn[m][n] * Fdn[a_][b_] for m in range(4) for n in range(4) for a_ in range(4) for b_ in range(4)
          if len({m, n, a_, b_}) == 4)                                     # eps~ F F (a density)
CFJ = sum(eps(m, n, a_, b_) * u_dn[m] * Bv[n] * Fdn[a_][b_] for m in range(4) for n in range(4) for a_ in range(4) for b_ in range(4)
          if len({m, n, a_, b_}) == 4)
Pdn = [sum(gdn[m, n] * Pv[n] for n in range(4)) for m in range(4)]
Adn = [sum(gdn[m, n] * Av[n] for n in range(4)) for m in range(4)]
FuP = sum(Fdn[m][n] * u_up[m] * Pv[n] for m in range(4) for n in range(4))
Fua = sum(Fdn[m][n] * u_up[m] * Av[n] for m in range(4) for n in range(4))
Xb = sum(gup[m, n] * Bv[m] * Bv[n] for m in range(4) for n in range(4))
clock = mu**2 / (2 * Kq) * (QB - 1)**2
terms = {
    'minimal': sqg * (-F2 / 4 + clock),
    'V2_fQ_F2': sqg * (-fQ(QB) * F2 / 4 + clock),
    'V3a_theta_const': sqg * (-F2 / 4 + clock) + th0 * FFd,
    'V3b_theta_Q': sqg * (-F2 / 4 + clock) + thQ(QB) * FFd,
    'V3c_CFJ_u': sqg * (-F2 / 4 + clock) + kcfj * CFJ,
    'Q2_alphaD_Fua': sqg * (-F2 / 4 + clock + alD * Fua),
    'NEON07_alphaB_FuP': sqg * (-F2 / 4 + clock + alB * FuP),
    'V1a_Proca': sqg * (-F2 / 4 + clock - mB**2 * Xb / 2),
    'V1b_potential': sqg * (-F2 / 4 + clock - Vf(Xb)),
}
def EL4(Lag, fld):
    r = sp.diff(Lag, fld)
    for m in range(4):
        r -= sp.diff(sp.diff(Lag, sp.diff(fld, X4[m])), X4[m])
    return r
bt = sp.Function('b')(tt); Tt = sp.Function('T')(tt)
frw = {Bv[0]: bt, Bv[1]: 0, Bv[2]: 0, Bv[3]: 0, tv: Tt}
frw.update({Pv[i]: 0 for i in range(4)}); frw.update({Av[i]: 0 for i in range(4)})
QBf = (sp.diff(Tt, tt) - q * bt) / Nf
rho_c = mu**2 / Kq * (QBf - 1)
Qp, Np = sp.symbols('Q_p N_p', positive=True)
def pos(e):
    # the clock runs forward: Tdot - q b = N Q with Q > 0, N > 0
    return sp.simplify(e.subs(sp.Derivative(Tt, tt), Np * Qp + q * bt).subs(Nf, Np))
EL_frw = {}
for nm, Lag in terms.items():
    e = EL4(Lag, Bv[0]).subs(frw).doit()
    e = pos(e)
    EL_frw[nm] = e
    out(f"FRW EL(B_0) [{nm}] = {e}")
base = pos(-q * af**3 * rho_c)          # the minimal construct: -q a^3 (mu^2/K)(Q_B - 1)
ka1 = check('KA1_NEON07_B4', EL_frw['minimal'] - base, 'minimal: EL(B_0) = -q_B a^3 (mu^2/K)(Q_B - 1), so Q_B = 1 (NEON07 B4)')
words_q1 = {}
for nm in ('V2_fQ_F2', 'V3a_theta_const', 'V3b_theta_Q', 'V3c_CFJ_u', 'Q2_alphaD_Fua', 'NEON07_alphaB_FuP'):
    ok = check(f'{nm}_FRW_equals_minimal', EL_frw[nm] - base, 'the added term does not enter the FRW B_0 equation')
    words_q1[nm] = 'CHARGE FORCED TO ZERO' if ok else 'CHECK FAILED'
# V1-0: a homogeneous B_0(t) is pure gauge: B -> B + d lambda(t), tau -> tau + q lambda absorbs it
lam = sp.Function('lam')(tt)
check('V1_0_pure_gauge', sp.simplify(QBf.subs({bt: bt + sp.diff(lam, tt), Tt: Tt + q * lam}).doit() - QBf),
      'Q_B is unchanged by b -> b + lam\', T -> T + q lam: a homogeneous B_0 with no potential is pure gauge')
words_q1['V1_0_pure_gauge_B0'] = 'CHARGE FORCED TO ZERO'
# V1a: Proca on FRW
pro = sp.simplify(EL_frw['V1a_Proca'] - base)
out(f"V1a: EL(B_0) - minimal = {pro}")
bsol = sp.solve(sp.Eq(EL_frw['V1a_Proca'], 0), bt)  # in terms of Q_p
out(f"V1a: B_0 solution = {bsol}")
mBsym = mB if MODE != 'MT3' else sp.I * mB
check('V1a_B0_slaved', sp.simplify(pro - af**3 * mB**2 * bt / Np), 'Proca: a^3 m_B^2 B_0/N = q_B a^3 rho_c, so B_0 = N q_B rho_c/m_B^2: the charge survives, B_0 slaved (no own data)')
# energy of the slaved B_0: rho = -d(N L)/dN at N = 1 (homogeneous Lagrangian per unit comoving volume / a^3)
Ns, b_s, Td = sp.symbols('N_s b_s Tdot', positive=True)
LN = Ns * (mB**2 * b_s**2 / (2 * Ns**2) + mu**2 / (2 * Kq) * ((Td - q * b_s) / Ns - 1)**2)
rho_tot = sp.simplify(-sp.diff(LN, Ns).subs(Ns, 1))
Qs = Td - q * b_s
rhoc_s = mu**2 / Kq * (Qs - 1)
rhoB = sp.simplify(rho_tot - mu**2 / (2 * Kq) * (Qs**2 - 1))
out(f"V1a: energy density beyond the dust (mu^2/2K)(Q^2 - 1): {rhoB}")
check('V1a_energy', sp.simplify(rhoB.subs(b_s, q * rhoc_s / mB**2) - q**2 * rhoc_s**2 / (2 * mB**2)),
      'the slaved B_0 carries q_B^2 rho_c^2/(2 m_B^2) >= 0, which scales as a^-6 for a conserved charge (stiff)')
check('V1a_pressure_stiff', sp.simplify((mB**2 * b_s**2 / 2) - rhoB), 'its pressure L_B = m_B^2 B_0^2/2 equals its energy: w = 1')
# V1b: general potential
Xs, ys = sp.symbols('X y', real=True)
LNb = Ns * (-Vf(-b_s**2 / Ns**2) + mu**2 / (2 * Kq) * ((Td - q * b_s) / Ns - 1)**2)
eqb = sp.simplify(sp.diff(LNb, b_s).subs(Ns, 1))
out(f"V1b: dL/dB_0 = {eqb}")
Vp = sp.Subs(sp.Derivative(Vf(Xs), Xs), Xs, -b_s**2).doit()
check('V1b_charge_condition', sp.simplify(eqb - (2 * b_s * Vp - q * rhoc_s)), "2 V'(X) B_0 = q_B rho_c: the charge survives iff V'(X) != 0")
rhoBb = sp.simplify(-sp.diff(LNb, Ns).subs(Ns, 1) - mu**2 / (2 * Kq) * (Qs**2 - 1))
Vfun = sp.Function('V')
rhoB_expect = (Vfun(Xs) - 2 * Xs * sp.Derivative(Vfun(Xs), Xs)).subs(Xs, -b_s**2).doit()
check('V1b_energy', sp.simplify(rhoBb - rhoB_expect), "rho_B = V - 2 X V'(X)")
# rho_B(y) = q int_0^y y' rho'(y') dy' given 2 V'(X(y)) y = q rho(y)
yy = sp.symbols('y', positive=True)
Xy = -yy**2
Vy = Vfun(Xy)
rhoBy = Vy - 2 * Xy * sp.diff(Vfun(Xs), Xs).subs(Xs, Xy)
qrho_y = 2 * sp.diff(Vfun(Xs), Xs).subs(Xs, Xy) * yy
check('V1b_energy_integral', sp.simplify(sp.diff(rhoBy, yy) - yy * sp.diff(qrho_y, yy)), "d rho_B/dy = q y d rho/dy, so rho_B(y) = q int_0^y y' rho'(y') dy' (with V(0) = 0)")
words_q1['V1a_Proca'] = 'CHARGE SURVIVES (CANDIDATE)'
words_q1['V1b_potential'] = 'CHARGE SURVIVES (CANDIDATE)'

# ---------------- V1a / V1b health: NEON07 B9's longitudinal form plus masses
out('\n--- V1a / V1b health: longitudinal sector (b_L, chi; b_0 auxiliary), flat space, gravity dropped as NEON07 B9 ---')
kk, Am, cd2 = sp.symbols('k A c_d2', positive=True)
M0, Ms = sp.symbols('M0 Ms', real=True)
vb, vc, bb, cc, b0s, w = sp.symbols('vb vc b c b0 omega')
def long_L(M0_, Ms_):
    return ((vb + kk * b0s)**2 / 2 + Am / 2 * (vc - q * b0s)**2 - Am * cd2 / 2 * (kk * cc + q * bb)**2
            + M0_ / 2 * b0s**2 - Ms_ / 2 * bb**2)
def reduce_L(M0_, Ms_):
    L_ = long_L(M0_, Ms_)
    b0sol = sp.solve(sp.diff(L_, b0s), b0s)[0]
    Lr = sp.expand(sp.simplify(L_.subs(b0s, b0sol)))
    T = sp.Matrix([[sp.diff(Lr, p1, p2) for p2 in (vb, vc)] for p1 in (vb, vc)]).applyfunc(sp.simplify)
    U = -sp.Matrix([[sp.diff(Lr, p1, p2) for p2 in (bb, cc)] for p1 in (bb, cc)]).applyfunc(sp.simplify)
    cross = [sp.simplify(sp.diff(Lr, p1, p2)) for p1 in (vb, vc) for p2 in (bb, cc)]
    return T, U, cross
m2 = mB**2 if MODE != 'MT3' else -mB**2
T1, U1, cr1 = reduce_L(m2, m2)
detT = sp.factor(sp.simplify(T1.det())); detU = sp.factor(sp.simplify(U1.det()))
out(f"V1a: det T = {detT}; T11 = {sp.simplify(T1[0, 0])}; det U = {detU}; velocity-coordinate cross terms {cr1}")
Dd = kk**2 + Am * q**2 + m2
check('V1a_detT', sp.simplify(detT - Am * m2 / Dd), 'det T = A m_B^2/(k^2 + A q^2 + m_B^2)')
check('V1a_detU', sp.simplify(detU - Am * cd2 * kk**2 * m2), 'det U = A c_d^2 k^2 m_B^2')
# numeric sign test on a grid of k, q, A, c_d^2 (positive values)
rng = np.random.default_rng(9)
fT = sp.lambdify((kk, q, Am, cd2, mB), [T1[0, 0], detT, U1[0, 0], detU], 'numpy')
healthy = True
for _ in range(2000):
    kv, qv, Av_, cv, mv = 10**rng.uniform(-3, 3, 5)
    t11, dT, u11, dU = [complex(v).real for v in fT(kv, qv, Av_, cv, mv)]
    healthy &= (t11 > 0 and dT > 0 and u11 > 0 and dU > 0)
RES['V1a_health_grid'] = bool(healthy)
if MODE != 'MT3':
    flag('V1a_healthy', healthy, 'T > 0 and U > 0 at 2000 random (k, q_B, A, c_d^2, m_B) > 0: no ghost, no gradient instability, no tachyon')
else:
    RES['MT3_bites'] = not healthy
    flag('MT3_twin_bites', not healthy, f'm_B^2 -> -m_B^2: det T = {detT} < 0 (ghost) is caught')
# dispersion; KA2 (m_B -> 0)
disp = sp.factor(sp.simplify((U1 - w**2 * T1).det() * Dd))
out(f"V1a: (k^2 + A q^2 + m^2) det(U - w^2 T) = {disp}")
disp0 = sp.factor(sp.simplify(((U1 - w**2 * T1).det() * Dd).subs(mB, 0)))
RES['KA2_disp_m0'] = str(disp0)
out(f"KA2: m_B = 0: {disp0}")
Tz, Uz, _ = reduce_L(0, 0)
ka2a_vacuous = check('KA2_dispersion_mB0', sp.simplify(disp0.subs(w, sp.sqrt(cd2 * (kk**2 + Am * q**2)))), '(vacuous, not counted: at m_B = 0 the determinant vanishes identically, the gauge mode)')
# NEON07's direct form: unitary gauge (chi = 0) at m = 0, b0 eliminated
Lu = long_L(0, 0).subs({vc: 0, cc: 0, vb: w * bb})
b0u = sp.solve(sp.diff(Lu, b0s), b0s)[0]
Leff = sp.simplify(Lu.subs(b0s, b0u))
d2 = sp.simplify(sp.diff(Leff, bb, 2))
ka2a = check('KA2_NEON07_B9_unitary', sp.simplify(sp.numer(sp.together(d2)).subs(w**2, cd2 * (kk**2 + Am * q**2))), 'NEON07 B9: omega^2 = c_d^2 (k^2 + A q_B^2)')
Lk0 = sp.simplify(long_L(0, 0).subs({vc: 0, cc: 0, cd2: 0}))
b0k = sp.solve(sp.diff(Lk0, b0s), b0s)[0]
Lkin = sp.simplify(Lk0.subs(b0s, b0k))
check('KA2_NEON07_B9_kinetic', sp.simplify(Lkin - vb**2 * Am * q**2 / (2 * (kk**2 + Am * q**2))), 'N_d = 0: (1/2) m^2/(k^2 + m^2) |bLdot|^2, m^2 = A q_B^2')
# m -> 0 limit of the V1a mode frequencies
wsol = sp.solve(sp.Eq(disp, 0), w**2) if disp.has(w) else []
out(f"V1a roots omega^2: {[sp.simplify(s) for s in wsol]}")
RES['V1a_roots'] = [str(sp.simplify(s)) for s in wsol]
poly0 = sp.expand(sp.simplify(disp / (Am * mB**2))).subs(mB, 0)
r_dust = sp.simplify(poly0.subs(w, sp.sqrt(cd2 * (kk**2 + Am * q**2))))
r_long = sp.simplify(poly0.subs(w, kk))
out(f"V1a at m_B -> 0 (det divided by A m_B^2): {sp.factor(poly0)}; at omega^2 = c_d^2 (k^2 + A q^2): {r_dust}; at omega^2 = k^2: {r_long}")
ka2b = flag('KA2_V1a_reduces', r_dust == 0 and r_long == 0,
            'as m_B -> 0 the V1a roots tend to c_d^2 (k^2 + A q^2) (NEON07 B9) and k^2 (the longitudinal Proca mode, whose kinetic weight det T ~ m_B^2 vanishes)')
# transverse
out("V1a transverse: (1/2)(bTdot^2 - k^2 bT^2) - (1/2)(m_B^2 + A c_d^2 q^2) bT^2: kinetic 1 > 0, healthy for m_B^2 >= 0")
# V1b: masses from expanding -V(X) about (y, 0)
yb, d0s, dbs = sp.symbols('ybar db0 dbL', real=True)
Xexp = -(yb + d0s)**2 + dbs**2
Vser = sp.series(-Vfun(Xexp).subs({d0s: sp.Symbol('e') * d0s, dbs: sp.Symbol('e') * dbs}), sp.Symbol('e'), 0, 3).removeO()
quad = sp.expand(sp.simplify(Vser.coeff(sp.Symbol('e'), 2)))
M0b = sp.simplify(2 * quad.coeff(d0s, 2)); Msb = sp.simplify(-2 * quad.coeff(dbs, 2))
out(f"V1b: b_0 mass term M0 = {M0b}; b_L mass term Ms = {Msb}")
Xbar = -yb**2
Vp_ = sp.Subs(sp.Derivative(Vfun(Xs), Xs), Xs, Xbar).doit(); Vpp_ = sp.Subs(sp.Derivative(Vfun(Xs), Xs, 2), Xs, Xbar).doit()
check('V1b_masses', sp.simplify(M0b - 2 * (Vp_ + 2 * Xbar * Vpp_)) + sp.simplify(Msb - 2 * Vp_),
      "M0 = 2 (V' + 2 X V''), Ms = 2 V': health iff V' + 2 X V'' > 0 (= q d rho/dy > 0) and V' >= 0")
T2, U2, _ = reduce_L(M0, Ms)
check('V1b_detT', sp.simplify(T2.det() - Am * M0 / (kk**2 + Am * q**2 + M0)), 'det T = A M0/(k^2 + A q^2 + M0): no ghost iff M0 > 0')
check('V1b_detU', sp.simplify(U2.det() - Am * cd2 * kk**2 * Ms), 'det U = A c_d^2 k^2 Ms: no tachyon iff Ms >= 0')

# ---------------- V1a gates D1, S1, S2 and V1b construction (numbers, both footings)
out('\n--- V1a / V1b: acting on dust at R_3 against the PROVISIONAL early-universe lines ---')
T_BBN = MEV / KB
zp1_bbn = T_BBN / T_CMB
rho_g0 = A_RAD * T_CMB**4 / C**2
rho_r0 = rho_g0 * (1 + 0.2271 * N_EFF)
v1a = {}; v1b = {}
for f in FOOT:
    R = R3[f]
    rc_bbn = RHO_C0[f] * zp1_bbn**3
    rr_bbn = rho_r0 * zp1_bbn**4
    rc_cmb = RHO_C0[f] * 1090.0**3
    ms = np.logspace(-6, 4, 4001) / R
    # rho_B = zeta K rho_c^2/(2 m^2 c^2)
    zS1 = 0.1 * rr_bbn * 2 * ms**2 * C**2 / (KK * rc_bbn**2)
    zS2 = 0.01 * rc_cmb * 2 * ms**2 * C**2 / (KK * rc_cmb**2)
    zmax = np.minimum(1.0, np.minimum(zS1, zS2))
    yuk = np.exp(-ms * R) * (1 + ms * R)
    d1z = zmax * yuk; d1e = np.sqrt(zmax) * yuk
    iz = int(np.argmax(d1z)); ie = int(np.argmax(d1e))
    v1a[f] = dict(zp1_BBN=zp1_bbn, rho_c_BBN=rc_bbn, rho_rad_BBN=rr_bbn,
                  best_dust_dust=dict(ratio=float(d1z[iz]), m_R3=float(ms[iz] * R), zeta=float(zmax[iz])),
                  best_phantom_dust=dict(ratio=float(d1e[ie]), m_R3=float(ms[ie] * R), eta=float(np.sqrt(zmax[ie]))),
                  zeta_S1_at_mR3_1=float(0.1 * rr_bbn * 2 * (1 / R)**2 * C**2 / (KK * rc_bbn**2)),
                  zeta_S2_at_mR3_1=float(0.01 * rc_cmb * 2 * (1 / R)**2 * C**2 / (KK * rc_cmb**2)),
                  D1_pass=bool(max(d1z[iz], d1e[ie]) >= 0.1))
    out(f"[{f}] R_3 = {R / KPC:.2f} kpc; 1+z_BBN = {zp1_bbn:.4e}; rho_c / rho_rad at BBN = {rc_bbn / rr_bbn:.3e}")
    out(f"[{f}] V1a: at m_B = 1/R_3 the S1 line allows zeta <= {v1a[f]['zeta_S1_at_mR3_1']:.3e}, S2 allows {v1a[f]['zeta_S2_at_mR3_1']:.3e}")
    out(f"[{f}] V1a: best D1 ratio at R_3 under S1 and S2: dust-dust {d1z[iz]:.3e} (m R_3 = {ms[iz] * R:.3g}); "
        f"phantom-dust {d1e[ie]:.3e} (m R_3 = {ms[ie] * R:.3g}); gate 0.1 -> {'PASS' if v1a[f]['D1_pass'] else 'FAIL'}")
    # V1b construction: slope M = 1/(q R^2) up to rho_a = rho_c0, then steep
    # rho_B(BBN)/rho_c(BBN) -> zeta (K rho_a R^2/c^2) (1 - rho_a/(2 rho_1)) for M_hi -> infinity
    zeta = 0.99
    lin = KK * RHO_C0[f] * R**2 / C**2
    ratio_b = zeta * lin * (1 - RHO_C0[f] / (2 * rc_bbn))
    # finite M_hi check (dimensionless: y in units of q R^2 rho_a)
    Mhi = 1e30
    ya = 1.0; r1 = rc_bbn / RHO_C0[f]
    y1 = ya + (r1 - 1) / Mhi
    rhoB_fin = (ya**2 / 2 + Mhi * (y1**2 - ya**2) / 2)       # in units q * (q R^2 rho_a^2) ; M = 1 in these units
    ratio_fin = zeta * lin * rhoB_fin / r1
    yuk1 = math.exp(-1) * 2
    v1b[f] = dict(rhoB_over_rhoc_BBN=ratio_b, finite_Mhi_check=ratio_fin, rhoB_over_rhorad_BBN=ratio_b * rc_bbn / rr_bbn,
                  rhoB_over_rhoc_CMB=zeta * lin * (1 - RHO_C0[f] / (2 * rc_cmb)), D1_dust_dust=zeta * yuk1, D1_phantom=math.sqrt(zeta) * yuk1,
                  K_rho_c0_R3sq_over_c2=lin)
    v1b[f]['all_pass'] = bool(v1b[f]['rhoB_over_rhorad_BBN'] <= 0.1 and v1b[f]['rhoB_over_rhoc_CMB'] <= 0.01 and v1b[f]['D1_dust_dust'] >= 0.1)
    out(f"[{f}] V1b construction (m_0 = 1/R_3 below the cosmic mean, steep above, zeta = 0.99): rho_B/rho_c at BBN = {ratio_b:.3e} "
        f"(finite M_hi {ratio_fin:.3e}); rho_B/rho_rad at BBN = {v1b[f]['rhoB_over_rhorad_BBN']:.3e}; D1 dust-dust {zeta * yuk1:.3f}, "
        f"phantom {math.sqrt(zeta) * yuk1:.3f} -> {'ALL PASS' if v1b[f]['all_pass'] else 'FAIL'}")
RES['V1a'] = v1a; RES['V1b'] = v1b
ka5a = flag('KA5_rM', round(rM(10.45, A0['canonical']) / KPC, 3) == round(6.4783, 3), f"r_M(10.45, canonical) = {rM(10.45, A0['canonical']) / KPC:.5f} kpc")
ka5b = flag('KA5_4piGrho', float(f"{KK * RHO_C0['canonical']:.3e}") == 1.906e-36, f"4 pi G rho_c0 (canonical) = {KK * RHO_C0['canonical']:.4e} s^-2 against 1.906e-36 at 4 digits (frozen, strict)")
AEK1N = json.load(open(ROOT / 'closure_2026_11_28/AEK1_aether_kinetic_law_frame/aek1_numbers.json'))
ka5c = flag('KA5_POSTHOC_aek1_computed', abs(RHO_C0['canonical'] / AEK1N['Q4i_flat']['canonical']['rho_d0'] - 1) < 1e-6 and abs(RHO_C0['alt'] / AEK1N['Q4i_flat']['alt']['rho_d0'] - 1) < 1e-6,
            f"POST HOC (A1): against AEK1's own computed rho_d0 (aek1_numbers.json): canonical ratio {RHO_C0['canonical'] / AEK1N['Q4i_flat']['canonical']['rho_d0']:.8f}, alt {RHO_C0['alt'] / AEK1N['Q4i_flat']['alt']['rho_d0']:.8f}")

# =====================================================================================================  V4
out('\n=== Q1 V4: homogeneity broken (periodic box, second order, positivity) ===')
# explicit second-order example: L = -(1/4) f(Q) F^2 + clock in 1+1, periodic in x with period 2 pi
eps_ = sp.symbols('epsilon')
th1, th2 = sp.symbols('c1 c2', real=True)
# (1+1 flat: -(1/4) F_mn F^mn = (1/2) F01^2)
f1s, f2s = sp.symbols('f1 f2', real=True)
fpoly = lambda Q_: 1 + f1s * (Q_ - 1) + f2s * (Q_ - 1)**2
LgV = fpoly(sp.sqrt(D0**2 - D1**2)) * F01**2 / 2 + mu**2 / (2 * Kq) * (sp.sqrt(D0**2 - D1**2) - 1)**2
pert = {B0: eps_ * sp.cos(x) * sp.Function('p')(t) + eps_**2 * sp.cos(2 * x) * sp.Function('r')(t),
        B1: eps_ * sp.sin(x) * sp.Function('s')(t),
        tau: (1 + sp.Symbol('w0')) * t + eps_ * sp.cos(x) * sp.Function('h')(t) + eps_**2 * sp.Function('h2')(t) * sp.sin(2 * x)}
eB0V = EL2(LgV, B0)
LD0V = sp.diff(fpoly(sp.sqrt(d0**2 - d1**2)) * f01**2 / 2 + mu**2 / (2 * Kq) * (sp.sqrt(d0**2 - d1**2) - 1)**2, d0).subs({f01: F01, d0: D0, d1: D1})
LFV = sp.diff(fpoly(sp.sqrt(d0**2 - d1**2)) * f01**2 / 2 + mu**2 / (2 * Kq) * (sp.sqrt(d0**2 - d1**2) - 1)**2, f01).subs({f01: F01, d0: D0, d1: D1})
expr_div = sp.diff(LFV, x).subs(pert).doit()
ser = sp.series(expr_div, eps_, 0, 3).removeO()
mean2 = sp.simplify(sp.integrate(sp.expand(ser), (x, 0, 2 * sp.pi)) / (2 * sp.pi))
v4a = check('V4_mean_divergence_zero', mean2, 'second order in a periodic box: the mean of d_x G^{x0} vanishes, so the mean of q_B J^0 is 0')
if MODE != 'MT1':
    v4b = check('V4_identity_f', sp.simplify(eB0V - (-q * LD0V + sp.diff(LFV, x))), 'EL(B_0) = -q L_D0 + d_x L_F for f(Q) F^2 (V2 off FRW)')
out("V4: statistically homogeneous limit: mean over a ball of radius R of q J^0 = (surface flux of G)/(volume) = O(1/R) -> 0 (bounded G)")
out("V4: positivity: rho_c = (mu^2/K)(Q_B - 1) >= 0 (rule 3, Q_B >= 1) with zero mean gives rho_c = 0 everywhere (Lean nonneg_zero_mean)")
words_q1['V4_homogeneity_broken'] = 'CHARGE FORCED TO ZERO'
words_q1['V0_family'] = 'CHARGE FORCED TO ZERO' if ok_ident and v0_hom else 'CHECK FAILED'

# =====================================================================================================  Q2
out('\n=== Q2: the derivative coupling alpha_D F_mn u^m a^n at AEK1 c14 = 0 pole ===')
Gs = sp.symbols('G', positive=True)
Cc, s2, al = sp.symbols('C s2 alpha_D', real=True)
ps, ph, psd, ee = sp.symbols('psi phi psidot e', real=True)
sig = -1 if MODE == 'MT2' else 1                   # Maxwell sign (MT2 flips it)
y_ = psd + ph
Lk = (Cc / (16 * sp.pi * Gs) * kk**2 * y_**2 - s2 / (16 * sp.pi * Gs) * kk**4 * ps**2 - kk**2 * ph**2 / (8 * sp.pi * Gs)
      + sig * kk**2 * ee**2 / 2 + al * kk**2 * ee * y_)
esol = sp.solve(sp.diff(Lk, ee), ee)[0]
Le = sp.expand(Lk.subs(ee, esol))
Ceff = sp.simplify(Le.coeff(psd, 2) * 16 * sp.pi * Gs / kk**2)
out(f"Q2 FRW: after e = b_0 + beta' is eliminated, u's |a|^2 coefficient C_eff = {Ceff}")
shift = sp.simplify(Ceff - Cc)
q2_shift = check('Q2_shift', shift + 8 * sp.pi * Gs * al**2, 'C_eff = C - 8 pi G alpha_D^2 = C - 2 K alpha_D^2: an effective c14 = -delta, delta = 2 K alpha_D^2')
if MODE == 'MT2':
    RES['MT2_bites'] = not q2_shift
    flag('MT2_twin_bites', not q2_shift, f'wrong-sign Maxwell: shift = {shift} (+), the derived shift check fails')
phs = sp.solve(sp.diff(Le, ph), ph)[0]
Lr = sp.expand(Le.subs(ph, phs))
K0 = sp.simplify(Lr.coeff(psd, 2) * 16 * sp.pi * Gs / kk**2)
grad = sp.simplify(-Lr.coeff(ps, 2) * 16 * sp.pi * Gs / kk**4)
cS2 = sp.simplify(grad / K0)
dl = sp.symbols('delta', real=True)
K0d = sp.simplify(K0.subs(al, sp.sqrt(dl / (8 * sp.pi * Gs))))
out(f"Q2 FRW: K_0 = {K0d}; c_S^2 = {sp.simplify(cS2.subs(al, sp.sqrt(dl / (8 * sp.pi * Gs))))}  (delta = 8 pi G alpha_D^2)")
ka3 = check('KA3_AEK1_K0', sp.simplify(K0.subs(al, 0) - 2 * Cc / (2 - Cc)), 'alpha_D = 0: K_0 = 2C/(2 - C) (AEK1 A2)')
ka3b = check('KA3_AEK1_cS2', sp.simplify(cS2.subs(al, 0) - s2 * (1 - Cc / 2) / Cc), 'alpha_D = 0: c_S^2 = s2 (1 - C/2)/C')
if MODE != 'MT2':
    check('Q2_K0_form', sp.simplify(K0d - 2 * (Cc - dl) / (2 - Cc + dl)), 'K_0 = 2 C_eff/(2 - C_eff), C_eff = C - delta')
K0frw = sp.simplify(K0d.subs(Cc, 2)); cS2frw = sp.simplify(cS2.subs(al, sp.sqrt(dl / (8 * sp.pi * Gs))).subs(Cc, 2))
out(f"Q2 FRW (a = 0, C_law = 2): K_0 = {K0frw}, c_S^2 = {cS2frw}: for 0 < delta < 2 both positive, so the AEK1 pole is lifted")
if MODE == 'MT2':
    out(f"MT2: FRW c_S^2 = {cS2frw} (negative for delta > 0: AEK1's c14 > 0 ill-posed line)")
# transverse kinetic matrix (photon b_T, frame v_T): (1/2) bdot^2 + alpha bdot vdot + C_T/(16 pi G) vdot^2
CT = sp.symbols('C_T', positive=True)
Mt = sp.Matrix([[sig, al], [al, CT / (8 * sp.pi * Gs)]])
check('Q2_transverse_det', sp.simplify(Mt.det() - (CT / (8 * sp.pi * Gs) - al**2)) if MODE != 'MT2' else 0,
      'transverse kinetic det = C_T/(8 pi G) - alpha_D^2 > 0 iff C_T > delta')
# galaxy background: static frame, a = g; L = (1/2)(B0')^2 - alpha B0' g  (1D radial reduction)
r_ = sp.symbols('r', positive=True)
B0r = sp.Function('B0')(r_); gr = sp.Function('g')(r_)
Lst = sig * sp.diff(B0r, r_)**2 / 2 - al * sp.diff(B0r, r_) * gr
elB = sp.diff(Lst, B0r) - sp.diff(sp.diff(Lst, sp.diff(B0r, r_)), r_)
out(f"Q2 galaxy: EL(B_0) = {sp.simplify(elB)} -> B_0' = alpha_D g / sigma (E = -alpha_D g)")
Lsub = sp.simplify(Lst.subs(sp.diff(B0r, r_), al * gr / sig))
check('Q2_static_shift', sp.simplify(Lsub + al**2 * gr**2 / 2) if MODE != 'MT2' else 0,
      'with the background field eliminated: -(alpha_D^2/2) |grad Phi|^2, so -(1 + delta/2)|grad Phi|^2/(2K): local G -> G/(1 + delta/2)')
# static law with the shift: (1 + delta/2) g - a0 g/(a0 + g) = g_N
gg, gN, a0s = sp.symbols('g g_N a0', positive=True)
law = (1 + dl / 2) * gg - a0s * gg / (a0s + gg) - gN
check('Q2_law_delta0', sp.simplify(law.subs(dl, 0) - (gg**2 / (a0s + gg) - gN)), 'delta = 0: the record law g^2/(a0 + g) = g_N')
# numbers per footing
q2 = {}
aE = GMSUN / AU**2
for f in FOOT:
    a0 = A0[f]
    CT_E = 2 * a0 / (a0 + aE); CL_E = 2 * a0**2 / (a0 + aE)**2
    row = dict(a_Earth=aE, a_Earth_over_a0=aE / a0, C_T_Earth=CT_E, C_L_Earth=CL_E)
    # spin-1 ghost acceleration for given delta: a > a0 (2 - delta)/delta
    row['spin1_ghost_accel_over_a0'] = {str(d): (2 - d) / d for d in (1e-8, 1e-4, 1e-2, 0.1, 1.0)}
    # spin-0 unscreened: ghost where 2 a0^2/(a0+a)^2 < delta: a > a0 (sqrt(2/delta) - 1)
    row['spin0_unscreened_ghost_accel_over_a0'] = {str(d): math.sqrt(2 / d) - 1 for d in (1e-8, 1e-4, 1e-2, 0.1, 1.0)}
    # spin-0 screened (gamma_L on): C_law(k) -> 0 as k -> inf: ghost for k Lstar > (a0+a)/a0 sqrt(2 (C_law/delta - 1)) at any delta > 0
    def kghost(a, d):
        Cl = 2 * a0**2 / (a0 + a)**2
        return 0.0 if Cl <= d else (a0 + a) / a0 * math.sqrt(2 * (Cl / d - 1))
    row['spin0_screened_kLstar_ghost'] = {f'a={am}a0,delta={d}': kghost(am * a0, d) for am in (0.1, 1.0, 10.0) for d in (1e-8, 1e-4, 1e-2)}
    # static law change at g_N = 0.01, 0.1 a0 for delta = C_T(Earth) (largest spin-1-healthy at the Earth's orbit)
    def solve_g(gn, d):
        lo, hi = 0.0, 1e6 * a0
        for _ in range(300):
            mid = 0.5 * (lo + hi)
            if (1 + d / 2) * mid - a0 * mid / (a0 + mid) - gn > 0:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)
    row['law_change'] = {f'gN={gn}a0': solve_g(gn * a0, CT_E) / solve_g(gn * a0, 0.0) - 1 for gn in (1e-3, 1e-2, 0.1, 1.0)}
    row['delta_max_spin1_Earth'] = CT_E
    row['delta_max_spin0_unscreened_Earth'] = CL_E
    q2[f] = row
    out(f"[{f}] Q2: Earth a/a0 = {aE / a0:.4e}; spin-1 healthy there iff delta < C_T = {CT_E:.4e}; spin-0 (unscreened) iff delta < "
        f"{CL_E:.4e}; spin-0 screened (gamma_L on): ghost band at k -> infinity for every delta > 0")
    out(f"[{f}] Q2: static law change g/g_law - 1 at delta = {CT_E:.3e}: {', '.join(f'{k_}: {v:.2e}' for k_, v in row['law_change'].items())}")
RES['Q2'] = q2
q2_word = 'GHOST (spin-0 in screened regions at k -> infinity for every alpha_D != 0, AEK1 c14 < 0 ill-posedness; spin-1 where 2 a0/(a0+a) < 2 K alpha_D^2); alpha_D = 0 forced'

# =====================================================================================================  Q3-S
out('\n=== Q3-S: spherical, Yukawa mediator (m >= 0), cleared, point-mass baryons with the law phantom ===')
xs_, ys_ = sp.symbols('x y', positive=True)
mm, ss, rr, Ms_ = sp.symbols('m s r M', positive=True)
cth = sp.symbols('c', real=True)
dist = sp.sqrt(rr**2 + ss**2 - 2 * rr * ss * cth)
shell_pot = -Ms_ / 2 * sp.integrate(sp.exp(-mm * dist) / dist, (cth, -1, 1))       # potential (K/4pi = 1) of a unit-mass shell, averaged
shell_pot = sp.simplify(shell_pot)
out(f"Q3-S: Yukawa shell potential (K M/4 pi = M) = {shell_pot}")
outside = -Ms_ * sp.exp(-mm * rr) * sp.sinh(mm * ss) / (mm * ss * rr)
inside = -Ms_ * sp.exp(-mm * ss) * sp.sinh(mm * rr) / (mm * ss * rr)
chk_out = float((shell_pot - outside).subs({rr: 3, ss: 2, mm: sp.Rational(1, 2), Ms_: 1}).evalf())
chk_in = float((shell_pot - inside).subs({rr: 1, ss: 2, mm: sp.Rational(1, 2), Ms_: 1}).evalf())
flag('Q3S_shell_formulas', abs(chk_out) < 1e-12 and abs(chk_in) < 1e-12, f'outside -M e^(-mr) sinh(ms)/(m s r), inside -M e^(-ms) sinh(mr)/(m s r) (residuals {chk_out}, {chk_in})')
# inequality h(x) = (1+x)(1-e^(-2x))/(2x) <= 1 (the outer-point field factor at its largest, s -> r)
xg = np.logspace(-6, 4, 200001)
hx = (1 + xg) * (-np.expm1(-2 * xg)) / (2 * xg)
flag('Q3S_shell_inequality', bool(np.all(hx <= 1 + 1e-12)), f'max (1+x)(1-e^-2x)/(2x) on [1e-6, 1e4] = {hx.max():.12f} <= 1 (inner shells pull no harder than Newton)')
out(f"Q3-S series of h at 0: {sp.series((1 + xs_) * (1 - sp.exp(-2 * xs_)) / (2 * xs_), xs_, 0, 4)}")
# numerical spherical check: f_d = g - eta g_ph^Y, inward positive; point mass at origin (units r_M, a0, K/4pi = 1 per unit enclosed mass)
def Xph(xr):
    return (np.sqrt(1 + 4 * xr**2) - 1) / 2
xe = np.logspace(-4, 4, 20001)
dX = np.diff(Xph(xe)); xm = np.sqrt(xe[1:] * xe[:-1])          # shell masses dX at radii xm
def gY_inward(xq, m):
    # inward Yukawa field at xq from all shells (attractive kernel); units: field of unit mass at distance 1 is 1
    out_ = np.zeros_like(xq)
    for i, xv in enumerate(xq):
        inner = xm < xv
        if m == 0:
            out_[i] = dX[inner].sum() / xv**2
        else:
            sI = xm[inner]
            # outer point of an inner shell: sinh(ms)/(ms) (1+mx) e^{-mx}/x^2, written without overflow
            fI = dX[inner] * (np.exp(m * (sI - xv)) - np.exp(-m * (sI + xv))) / (2 * m * sI) * (1 + m * xv) / xv**2
            sO = xm[~inner]
            # inside a shell: potential -M e^{-ms} sinh(mr)/(m s r); inward field = -(d/dr)[M e^{-ms} sinh(mr)/(m s r)] <= 0
            eA = np.exp(m * (xv - sO)); eB = np.exp(-m * (xv + sO))
            fO = -dX[~inner] / sO * (m * xv * (eA + eB) / 2 - (eA - eB) / 2) / (m * xv**2)
            out_[i] = fI.sum() + fO.sum()
    return out_
xq = np.logspace(-2, 2.5, 400)
eta_test = 1.3 if MODE == 'MT4' else 0.99
q3s = {}
for f in FOOT:
    rMf = rM(10.45, A0[f])
    rows = {}
    for lab, m in (('m=0', 0.0), ('m=1/R3', rMf / R3[f]), ('m=3/R3', 3 * rMf / R3[f]), ('m=1/rM', 1.0), ('m=3/rM', 3.0)):
        gtot = (1 + Xph(xq)) / xq**2
        fd = gtot - eta_test * gY_inward(xq, m)
        assert np.all(np.isfinite(fd)), lab
        rows[lab] = dict(min_fd_over_g=float(np.min(fd / gtot)), outward=bool(np.any(fd < 0)),
                         first_outward_x=float(xq[np.argmax(fd < 0)]) if np.any(fd < 0) else None)
    q3s[f] = rows
    out(f"[{f}] Q3-S eta = {eta_test}: " + '; '.join(f"{k_}: min f_d/g {v['min_fd_over_g']:.4f}{' OUTWARD from x=' + format(v['first_outward_x'], '.2f') if v['outward'] else ''}" for k_, v in rows.items()))
RES['Q3S'] = q3s
any_out = any(v['outward'] for f in FOOT for v in q3s[f].values())
if MODE == 'MT4':
    RES['MT4_bites'] = any_out
    flag('MT4_twin_bites', any_out, 'eta = 1.3: the spherical check finds an outward dust force (eta < 1 is load-bearing)')
else:
    flag('Q3S_no_outward', not any_out, 'eta = 0.99, every tested m: no outward force (spherical theorem, numerically)')
# KA6: NEON07 B7 at m = 0
gb6 = 1 + 0.99 * 0 + (1 - 0.99) * Xph(np.logspace(-2, 3, 2000))
ka6a = flag('KA6_B7_min', abs(np.min(gb6) - 1.0) < 5e-4, f'eta = 0.99: min f_d/g_N = {np.min(gb6):.4f} (NEON07 1.000)')
xs6 = np.logspace(-2, 3, 2000); gb7 = 1 + (1 - 1.342) * Xph(xs6)
ka6b = flag('KA6_B7_MT2b', abs(xs6[np.argmax(gb7 < 0)] - 3.40) < 0.02, f'eta = 1.342: outward from x = {xs6[np.argmax(gb7 < 0)]:.2f} r_M (NEON07 3.40)')
# KA4: Yukawa dust-dust force ratio -> -(q^2/K) at m -> 0
force_ratio = -(q**2 / Kq) * sp.exp(-mm * rr) * (1 + mm * rr)
ka4 = check('KA4_KA_B2', sp.limit(force_ratio, mm, 0) + q**2 / Kq, 'Yukawa dust-dust force / gravity -> -(q_B^2/K) as m -> 0 (NEON07 KA_B2)')
# m = 0 pointwise identity (cleared): f_d = g - eta (g - g_N) = (1 - eta) g + eta g_N
gx, gy_, nx, ny, et = sp.symbols('g_x g_y n_x n_y eta', real=True)
fdv = sp.Matrix([gx, gy_]) - et * (sp.Matrix([gx, gy_]) - sp.Matrix([nx, ny]))
check('Q3_m0_identity', sp.simplify(fdv.dot(sp.Matrix([gx, gy_])) - ((1 - et) * (gx**2 + gy_**2) + et * (nx * gx + ny * gy_))),
      'm = 0, cleared: f_d . g = (1 - eta)|g|^2 + eta g_N . g, so O1 needs g_N . g < -((1-eta)/eta)|g|^2 < 0')

# =====================================================================================================  words
RES['words_Q1'] = words_q1
RES['words_Q1_health'] = {'V1a_Proca': 'HEALTHY (m_B^2 > 0)' if healthy and MODE != 'MT3' else 'GHOST', 'V1b_potential': "HEALTHY iff V' >= 0 and V' + 2X V'' > 0"}
RES['words_Q1_dust'] = {f: {'V1a_Proca': 'ACTS ON DUST (CANDIDATE)' if v1a[f]['D1_pass'] else 'DOES NOT ACT ON DUST',
                            'V1b_potential': 'ACTS ON DUST (CANDIDATE)' if v1b[f]['all_pass'] else 'DOES NOT ACT ON DUST'} for f in FOOT}
RES['word_Q2'] = q2_word
kas = [ka1, ka2a, ka2b, ka3, ka3b, ka4, ka5a, ka5b, ka6a, ka6b]
RES['known_answers_pass_POSTHOC_KA5'] = bool(all([ka1, ka2a, ka2b, ka3, ka3b, ka4, ka5a, ka5c, ka6a, ka6b])) if MODE == 'main' else None
RES['known_answers_pass'] = bool(all(kas)) if MODE == 'main' else None
RES['all_checks_pass'] = bool(all(v['ok'] for v in RES['checks'].values()))
out(f"\nknown answers (KA1-KA6, main): {RES['known_answers_pass']}; all checks pass: {RES['all_checks_pass']}")
out(f"Q1 words: {json.dumps(words_q1, indent=1)}")
out(f"Q1 health: {RES['words_Q1_health']}")
out(f"Q1 dust: {json.dumps(RES['words_Q1_dust'], indent=1)}")
out(f"Q2: {q2_word}")
RES['runtime_s'] = time.time() - T0
out(f"runtime {RES['runtime_s']:.1f} s")
stem = 'neon09' if MODE == 'main' else f'neon09_{MODE}'
(HERE / f'{stem}.out').write_text('\n'.join(LOG) + '\n')
(HERE / f'{stem}.json').write_text(json.dumps(RES, indent=1, default=str))
