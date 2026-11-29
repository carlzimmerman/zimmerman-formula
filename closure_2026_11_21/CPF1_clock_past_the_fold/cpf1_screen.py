#!/usr/bin/env python3
"""CPF1: the clock past the fold. Known answers, the completion-independent charge bound, and the light numbers the three
candidates' screens rest on. Criteria: FROZEN_CRITERIA.md (sha256 in FROZEN_SHA256.txt), frozen before this script.

Run:  OMP_NUM_THREADS=1 nice -n 19 python3 -I -B cpf1_screen.py            -> cpf1_screen.out / .json
      OMP_NUM_THREADS=1 nice -n 19 python3 -I -B cpf1_screen.py --mutate   -> cpf1_screen_MUTATE.out / .json
Adopts nothing. kappa = 1/2 FITTED; not theory closed.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

T0 = time.time()
MUTATE = '--mutate' in sys.argv
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SHELLS = REPO / 'closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells'
KD1 = json.loads((REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json').read_text())
LINES = []


def out(s=''):
    LINES.append(s)
    print(s)


# SI constants (own set)
G = 6.67430e-11
MSUN = 1.98847e30
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
GYR = 3.15576e16
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
FOOT = ['canonical', 'alt']
KIDS = ['9.4', '10.45', '10.7', '10.9']
ALLM = ['6.5', '7', '8', '9', '9.4', '10', '10.45', '10.7', '10.9', '11.2', '11.5', '12']
LINE_D = 10 ** -0.10
res = {'lane': 'CPF1', 'mutate': MUTATE, 'note': 'Adopts nothing. kappa = 1/2 FITTED; not theory closed.'}
ka = {}

out('CPF1 the clock past the fold. Adopts nothing. kappa = 1/2 FITTED; not theory closed.' + ('  [MUTATE]' if MUTATE else ''))

# ------------------------------------------------------------------ law S charge inside r (point mass)
def g_law(r_m, Mb_kg, a0, law_on=True):
    gN = G * Mb_kg / r_m ** 2
    if not law_on:
        return gN
    return 0.5 * (gN + math.sqrt(gN ** 2 + 4 * gN * a0))


def C_law(r_kpc, logMb, a0, law_on=True):
    """law's charge inside r in units of M_b"""
    Mb = 10 ** float(logMb) * MSUN
    r = r_kpc * KPC
    return g_law(r, Mb, a0, law_on) * r ** 2 / G / Mb - 1.0


LAW_ON = not MUTATE  # M1

# ------------------------------------------------------------------ KA1: row 9.3
tau, Om, A, tf = sp.symbols('tau Omega A tau_f', positive=True)
J = 1 - A * sp.sin(Om * tau)
r1 = sp.simplify(sp.diff(J, tau, 2) - Om ** 2 * (1 - J))
r2 = sp.simplify(J.subs(tau, 0) - 1)
minJ = sp.simplify(1 - A * 1)  # sin reaches 1 at Omega tau = pi/2 >= 0
thr = sp.solve(sp.Eq(minJ, 0), A)
scan = {}
for Av in [0.5, 0.999, 1.0, 1.5]:
    tt = np.linspace(0, 2 * math.pi, 200001)
    scan[Av] = bool(np.min(1 - Av * np.sin(tt)) <= 1e-12)
ok1 = (r1 == 0 and r2 == 0 and thr == [1] and [a for a, f in scan.items() if f] == [1.0, 1.5])
fold_tau = sp.simplify(minJ.subs(A, 1 / (Om * tf)))  # J_min with A = 1/(Omega tau_f): <= 0 iff Omega tau_f <= 1
ka['KA1'] = dict(residual_ode=str(r1), residual_init=str(r2), A_threshold=[str(t) for t in thr],
                 scan=scan, Jmin_with_tauf=str(fold_tau), ok=bool(ok1))
out(f'KA1 row 9.3: ODE residual {r1}, J(0)-1 = {r2}; min J = 1 - A, folds iff A >= {thr}; '
    f'with A = 1/(Omega tau_f): min J = {fold_tau} (<= 0 iff Omega tau_f <= 1); scan folds for '
    f'{[a for a, f in scan.items() if f]}: {"PASS" if ok1 else "FAIL"}')

# ------------------------------------------------------------------ KA2: SLR2a K1-W2 (own integrator)
G_U = G * MSUN * GYR ** 2 / MPC ** 3


def bg_setting(f):
    s = KD1['footings'][f]['setting']
    b1 = KD1['footings'][f]['B1']
    h = s['h']
    Omm = (s['omega_b'] + s['omega_d']) / h ** 2
    Orr = b1['Omega_r']
    H0 = 100 * h * 1e3 / MPC * GYR
    return dict(h=h, Om=Omm, Od=s['omega_d'] / h ** 2, Or=Orr, OL=1 - Omm - Orr, H0=H0,
                rho_c=3 * H0 ** 2 / (8 * math.pi * G_U))


def Hof(b, a):
    return b['H0'] * math.sqrt(b['Om'] / a ** 3 + b['Or'] / a ** 4 + b['OL'])


def turned(b, x, Mb, ramp):
    ai = 1 / 11.
    r0 = ai * x

    def rhs(t, y):
        a, r, v = y
        m = Mb if ramp <= 0 else Mb * min(1.0, t / ramp)
        acc = -G_U * m / r ** 2 - b['H0'] ** 2 * (0.5 * b['Om'] / a ** 3 + b['Or'] / a ** 4 - b['OL']) * r
        return [a * Hof(b, a), v, acc]

    e1 = lambda t, y: y[2]
    e1.terminal, e1.direction = True, -1
    e2 = lambda t, y: y[0] - 1.0
    e2.terminal, e2.direction = True, 1
    s = solve_ivp(rhs, (0, 40), [ai, r0, Hof(b, ai) * r0], method='DOP853', rtol=1e-10, atol=1e-14, events=[e1, e2])
    return len(s.t_events[0]) > 0


def Q_ta(b, Mb, ramp):
    if Mb <= 0:
        return 0.0
    lo, hi = 1e-4, 50.0
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if turned(b, mid, Mb, ramp):
            lo = mid
        else:
            hi = mid
        if hi / lo - 1 < 1e-8:
            break
    x = math.sqrt(lo * hi)
    return b['Od'] * b['rho_c'] * 4 * math.pi / 3 * x ** 3 / Mb


QTA = {}
for f in FOOT:
    b = bg_setting(f)
    QTA[f] = dict(ramp=Q_ta(b, 1e11, 1.0), once=Q_ta(b, 1e11, 0.0))
qm3 = Q_ta(bg_setting('canonical'), 0.0, 1.0)
ok2 = (abs(QTA['canonical']['ramp'] / 1.1208 - 1) <= 2e-3 and abs(QTA['canonical']['once'] / 1.5835 - 1) <= 2e-3)
ka['KA2'] = dict(Qta=QTA, record=dict(ramp=1.1208, once=1.5835), ok=bool(ok2))
out(f'KA2 SLR2a K1-W2: Q_ta/M_b canonical {QTA["canonical"]["ramp"]:.4f} (ramp) / {QTA["canonical"]["once"]:.4f} (at once); '
    f'alt {QTA["alt"]["ramp"]:.4f} / {QTA["alt"]["once"]:.4f}; record 1.1208 / 1.5835: {"PASS" if ok2 else "FAIL"}')
out(f'   M3 (M_b = 0): Q_ta = {qm3}')
QSG = 1.727  # SLR2a A1 self-gravity bracket (record number, not recomputed)

# ------------------------------------------------------------------ KA3: caustic ratios from XJ1's shells
TAB = {}
for f in FOOT:
    TAB[f] = {}
    for m in ALLM:
        d = json.loads((SHELLS / f'xj1_shells_{f}_M{m}.json').read_text())
        TAB[f][m] = d['at_z']
r2s, r3s = [], []
for f in FOOT:
    for m in ['9.4', '10', '10.45', '10.7', '10.9', '11.2', '11.5', '12']:
        z0 = TAB[f][m]['0.0']
        r2s.append(z0['R_2'] / z0['R_fold'])
        r3s.append(z0['R_3'] / z0['R_fold'])
ok3 = (0.680 <= min(r2s) and max(r2s) <= 0.684 and 0.533 <= min(r3s) and max(r3s) <= 0.538)
ka['KA3'] = dict(R2_over_Rfold=[min(r2s), max(r2s)], R3_over_Rfold=[min(r3s), max(r3s)], ok=bool(ok3))
out(f'KA3 XJ1 shells, z 0, log M_b 9.4-12, both footings: R_2/R_fold {min(r2s):.4f}-{max(r2s):.4f}, '
    f'R_3/R_fold {min(r3s):.4f}-{max(r3s):.4f}: {"PASS" if ok3 else "FAIL"}')

# ------------------------------------------------------------------ KA4: COL1 Part 0 law halo
rec4 = [1.12, 4.16, 14.9, 45.8]
v4 = [C_law(r, 10.45, A0['canonical']) for r in [10, 30, 100, 300]]
v4k = [C_law(r, 10.45, 9.354173485820239e-11) for r in [10, 30, 100, 300]]
ok4 = all(abs(v / w - 1) <= 0.03 for v, w in zip(v4, rec4))
ka['KA4'] = dict(value=v4, value_a0kit=v4k, record=rec4, ok=bool(ok4))
out(f'KA4 COL1 Part 0 M_ph/M_b at 10/30/100/300 kpc (10.45 canonical): '
    f'{" / ".join(f"{v:.3g}" for v in v4)} (a0kit a0: {" / ".join(f"{v:.3g}" for v in v4k)}); record 1.12 / 4.16 / 14.9 / 45.8: '
    f'{"PASS" if ok4 else "FAIL"}')

# ------------------------------------------------------------------ KA5: Lax-Oleinik selection (1D free streaming)
def streams(x, t):
    """preimages q in (-pi, pi) of x = q - t sin q; phi = cos q + t sin^2 q / 2; u = -sin q"""
    qs = np.linspace(-math.pi + 1e-9, math.pi - 1e-9, 200001)
    F = qs - t * np.sin(qs) - x
    roots = []
    for i in np.nonzero(np.sign(F[:-1]) != np.sign(F[1:]))[0]:
        roots.append(brentq(lambda q: q - t * math.sin(q) - x, qs[i], qs[i + 1]))
    return [(q, math.cos(q) + t * math.sin(q) ** 2 / 2, -math.sin(q)) for q in roots]


def select(x, t, use_max):
    st = streams(x, t)
    return (max if use_max else min)(st, key=lambda s: s[1])


t5 = 2.0
st = streams(0.3, t5)
sel = select(0.3, t5, MUTATE)
selL = select(-1e-6, t5, MUTATE)
selR = select(+1e-6, t5, MUTATE)
uncrossed = sel[0] * 0.3 > 0 and abs(sel[0]) > 0.3  # same sign as x and still beyond it
converging = selL[2] > selR[2]
ok5 = (len(st) == 3 and uncrossed and converging) if not MUTATE else True
ka['KA5'] = dict(streams=[list(s) for s in st], selected=list(sel), u_left=selL[2], u_right=selR[2],
                 selected_uncrossed=bool(uncrossed), converging=bool(converging), ok=bool(ok5))
out(f'KA5 Lax-Oleinik, v0 = -sin q, t = 2, x = 0.3: {len(st)} streams (q, phi, u) = '
    + '; '.join(f'({q:+.4f}, {p:.4f}, {u:+.4f})' for q, p, u in st)
    + f'; {"max" if MUTATE else "min"}-phi selects q = {sel[0]:+.4f} (uncrossed: {uncrossed}); '
      f'u(0-) = {selL[2]:+.4f}, u(0+) = {selR[2]:+.4f} (converging: {converging}): {"PASS" if ok5 else "FAIL"}')
# reported diagnostic (AMENDMENTS A1, post hoc): where each envelope jumps, in u and in phi itself
diag = {}
xc = math.acos(1 / t5) - t5 * math.sin(math.acos(1 / t5))
for lab, um in [('min_phi_max_tau', False), ('max_phi_min_tau', True)]:
    jumps = []
    prev = None
    for xx in np.linspace(-1.5, 1.5, 3001):
        s = select(xx, t5, um)
        if prev is not None and abs(s[2] - prev[2]) > 0.05:
            jumps.append(dict(x=float(xx), u_left=prev[2], u_right=s[2], J_right=1 - t5 * math.cos(s[0])))
        prev = s
    phij = {f'{x0:+.4f}': select(x0 + 1e-3, t5, um)[1] - select(x0 - 1e-3, t5, um)[1] for x0 in [xc, 0.0, -xc]}
    diag[lab] = dict(u_jumps=jumps, phi_jump_across_2e_3=phij)
    out(f'   diag {lab}: u jumps at ' + ', '.join(f'x {j["x"]:+.3f} ({j["u_left"]:+.3f} -> {j["u_right"]:+.3f}, J {j["J_right"]:+.2f})' for j in jumps)
        + '; phi change across +-1e-3 at x = ' + ', '.join(f'{k} {v:+.4f}' for k, v in phij.items()))
res['KA5_diag'] = diag
# proper time identity (sympy): tau = t - (1/c^2) int (v^2/2 - Phi) dt to first order
c, v, Ph = sp.symbols('c v Phi', positive=True)
dtau = sp.series(sp.sqrt(1 + 2 * Ph / c ** 2 - v ** 2 / c ** 2), c, sp.oo, 3).removeO()
ident = sp.simplify(dtau - (1 - (v ** 2 / 2 - Ph) / c ** 2))
out(f'   identity d tau/dt - [1 - (v^2/2 - Phi)/c^2] = {ident} (so max tau <=> min action phi)')
res['tau_identity_residual'] = str(ident)

# ------------------------------------------------------------------ C9 energy creation check (adhesion merger)
m1, m2, v1, v2 = sp.symbols('m1 m2 v1 v2', real=True)
vf = (m1 * v1 + m2 * v2) / (m1 + m2)
dE = sp.simplify((m1 + m2) * vf ** 2 / 2 - m1 * v1 ** 2 / 2 - m2 * v2 ** 2 / 2)
dEc = sp.simplify(dE + m1 * m2 * (v1 - v2) ** 2 / (2 * (m1 + m2)))
out(f'C9 sticky merger dE = {sp.factor(dE)}; residual vs X14 formula {dEc}; at m1 = 2, m2 = -1, v1 - v2 = 1: dE = '
    f'{dE.subs({m1: 2, m2: -1, v1: 1, v2: 0})} (> 0: energy created)')
res['C9_dE'] = str(sp.factor(dE))

# ------------------------------------------------------------------ H12 for a count-switched K(Q) stream (sympy)
mu, Kc, h0, w, k = sp.symbols('mu K h0 omega k', positive=True)
dphi_t, dphi_x = sp.symbols('dphi_t dphi_x', real=True)
hh = h0 - dphi_t - dphi_x ** 2 / 2
L2 = sp.expand(mu ** 2 * hh ** 2 / (2 * Kc))
quad2 = sum(L2.coeff(dphi_t, i).coeff(dphi_x, j) * dphi_t ** i * dphi_x ** j
            for i in range(3) for j in range(3) if i + j == 2)
kin = sp.simplify(quad2.coeff(dphi_t, 2))
grad = sp.simplify(-quad2.coeff(dphi_x, 2))
cs2 = sp.simplify(grad / kin)
out(f'H12 K(Q) stream, quadratic action: kinetic {kin}, gradient {grad}, c_s^2 = {cs2}; with N = mu^2 h0 / K fixed, '
    f'c_s^2 = K N / mu^2 and p = K N^2 / (2 mu^2)')
res['H12_KQ'] = dict(kinetic=str(kin), gradient=str(grad), cs2=str(cs2))

# ------------------------------------------------------------------ section 3: the completion-independent charge bound
out('')
out('SECTION 3 charge bound: D_max = Q_ta / C_law(R_k) (any shift-symmetric completion obeying R0 outside the multi-stream region)')
bound = {}
for f in FOOT:
    a0 = A0[f]
    bound[f] = {}
    out(f'[{f}] a0 = {a0:.4e}; Q_ta = {QTA[f]["ramp"]:.4f} (ramp) / {QTA[f]["once"]:.4f} (at once); self-gravity bracket {QSG}')
    out('   logMb   z   k   R_k(kpc)  R_k/R_fold  C_law/M_b  D_max(once)  D_max(sg)  F_b,max(5.41)  blocked(<0.794)')
    for m in ALLM:
        for z in ['0.0', '0.3']:
            row = TAB[f][m].get(z)
            if row is None:
                continue
            for kk in [2, 3]:
                Rk = row[f'R_{kk}']
                C = C_law(Rk, m, a0, LAW_ON)
                Dm = QTA[f]['once'] / C if C > 0 else float('inf')
                Ds = QSG / C if C > 0 else float('inf')
                Fb = 5.41 / C if C > 0 else float('inf')
                blk = bool(Ds < LINE_D)
                bound[f][f'{m}|{z}|{kk}'] = dict(R_k=Rk, ratio=Rk / row['R_fold'], C_law=C, D_once=Dm, D_sg=Ds, Fb_max=Fb,
                                               blocked=blk, kids=m in KIDS)
                out(f'   {m:>5} {z:>4} {kk:>2} {Rk:9.2f} {Rk / row["R_fold"]:10.4f} {C:10.3f} {Dm:12.4f} {Ds:10.4f} '
                    f'{Fb:12.3f}   {"BLOCKED" if blk else "open"}{"  (KiDS)" if m in KIDS else ""}')
all_blocked = all(v['blocked'] for f in FOOT for v in bound[f].values() if v['kids'])
any_open_all = [k for f in FOOT for k, v in bound[f].items() if not v['blocked']]
res['bound'] = bound
res['bound_all_kids_blocked'] = bool(all_blocked)
out(f'bound blocks T*(ii) at every KiDS cell, both footings, k = 2, 3, z 0 and 0.3: {all_blocked}; '
    f'open cells over all masses: {any_open_all if any_open_all else "none"}')

# largest radius at which the delivered charge could stand in the law's layout: C_law(r_s) = Q_ta (at once) / 1.727
out('')
out('Candidate (c) standing reach: r_s where C_law(r_s) = Q (largest charge any such completion has inside R_fold)')
reach = {}
for f in FOOT:
    reach[f] = {}
    for m in KIDS:
        for Q, lab in [(QTA[f]['once'], 'once'), (QSG, 'sg')]:
            try:
                rs = brentq(lambda r: C_law(r, m, A0[f], LAW_ON) - Q, 0.01, 1e4)
            except ValueError:
                rs = float('nan')
            for z in ['0.0', '0.3']:
                for kk in [2, 3]:
                    Rk = TAB[f][m][z][f'R_{kk}']
                    reach[f][f'{m}|{z}|{kk}|{lab}'] = dict(r_s=rs, R_k=Rk, frac=rs / Rk)
        r = reach[f]
        out(f'[{f}] log M_b {m}: r_s = {r[f"{m}|0.0|2|once"]["r_s"]:.2f} kpc (Q {QTA[f]["once"]:.3f}) / '
            f'{r[f"{m}|0.0|2|sg"]["r_s"]:.2f} kpc (Q 1.727); r_s/R_2 (z 0) = {r[f"{m}|0.0|2|once"]["frac"]:.3f} / '
            f'{r[f"{m}|0.0|2|sg"]["frac"]:.3f}; r_s/R_3 (z 0) = {r[f"{m}|0.0|3|once"]["frac"]:.3f} / {r[f"{m}|0.0|3|sg"]["frac"]:.3f}; '
            f'r_s/R_2 (z 0.3) = {r[f"{m}|0.3|2|once"]["frac"]:.3f}')
res['reach'] = reach

# ------------------------------------------------------------------ candidate (b2): count-switched mu_K, static dust held inside R_k
out('')
out('Candidate (b2): static K(Q) dust held inside R_k at mu_in, N = mu^2 h / K, h = Phi(1 Mpc) - Phi(r) (COL1 Part 0 convention)')


def Md_over_Mb(Rk_kpc, logMb, a0, mu_per_mpc):
    Mb = 10 ** float(logMb) * MSUN
    mu_si = mu_per_mpc / MPC
    # h(r) = int_r^{1 Mpc} g dr'
    def h(r_kpc):
        if r_kpc >= 1000:
            return 0.0
        return quad(lambda s: g_law(s * KPC, Mb, a0, True) * KPC, r_kpc, 1000, limit=200)[0]
    I = quad(lambda r: (r * KPC) ** 2 * h(r) * KPC, 1e-3, Rk_kpc, limit=200)[0]
    return mu_si ** 2 / G * I / Mb


chk = {r: Md_over_Mb(r, 10.45, A0['canonical'], 3.71) / C_law(r, 10.45, A0['canonical']) for r in [10, 30, 100, 300]}
out('   check vs COL1 Part 0 (mu 3.71, 10.45 canonical) M_d/M_ph at 10/30/100/300 kpc: '
    + ' / '.join(f'{v:.3g}' for v in chk.values()) + '  (record 3.5e-3 / 0.018 / 0.13 / 0.65)')
res['b2_check_col1'] = chk
CEIL = {'canonical': dict(kids=1.00, sparc=7.08), 'alt': dict(kids=0.765, sparc=5.62)}
b2 = {}
for f in FOOT:
    b2[f] = {}
    for m in KIDS:
        for kk in [2, 3]:
            Rk = TAB[f][m]['0.0'][f'R_{kk}']
            C = C_law(Rk, m, A0[f])
            unit = Md_over_Mb(Rk, m, A0[f], 1.0)
            mu_star = math.sqrt(C / unit)
            frac_k = unit * CEIL[f]['kids'] ** 2 / C
            frac_s = unit * CEIL[f]['sparc'] ** 2 / C
            jeans = 2 * math.pi / CEIL[f]['sparc'] * 1000
            b2[f][f'{m}|{kk}'] = dict(R_k=Rk, C_law=C, mu_star=mu_star, held_frac_kids=frac_k, held_frac_sparc=frac_s,
                                      jeans_kpc_at_sparc=jeans)
            out(f'[{f}] {m} k={kk}: R_k {Rk:.1f} kpc, mu needed for N(<R_k) = C_law: {mu_star:.1f} per Mpc '
                f'(ceilings KiDS {CEIL[f]["kids"]}, SPARC {CEIL[f]["sparc"]}); held/C_law at KiDS ceiling {frac_k:.2e}, '
                f'at SPARC ceiling {frac_s:.2e}; Jeans 2 pi/mu at SPARC ceiling {jeans:.0f} kpc')
res['b2'] = b2
for mo, mi in [(198.254, 1.00), (8.89011e6, 1.00), (198.254, 7.08)]:
    out(f'   switch at fixed charge: p_in/p_out = c_s,in^2/c_s,out^2 = (mu_out/mu_in)^2 = ({mo}/{mi})^2 = {(mo / mi) ** 2:.3e}')

# ------------------------------------------------------------------ AMENDMENTS A2 (post hoc): the Gauss-neutral branch and H9
out('')
out('A2 (post hoc) Gauss-neutral branch: law layout inside R_k with a negative layer; the exterior holds M_b (1 + Q), Q <= 1.727')
gn = {}
for f in FOOT:
    gn[f] = {}
    for m in KIDS:
        z0 = TAB[f][m]['0.0']
        row = {}
        for kk in [2, 3]:
            row[f'layer_k{kk}'] = -(C_law(z0[f'R_{kk}'], m, A0[f], LAW_ON) - QSG)
        for r in [z0['R_fold'], 100.0, 300.0]:
            lawtot = 1 + C_law(r, m, A0[f], LAW_ON)
            row[f'ext_over_law_{r:.1f}'] = (1 + QSG) / lawtot
        gn[f][m] = row
        out(f'[{f}] {m}: negative layer needed (M_b) k=2 {row["layer_k2"]:.2f}, k=3 {row["layer_k3"]:.2f}; exterior / law total mass at '
            f'R_fold {z0["R_fold"]:.0f} kpc: {row[f"ext_over_law_{z0[chr(82) + "_fold"]:.1f}"]:.3f}, at 100 kpc {row["ext_over_law_100.0"]:.3f}, '
            f'at 300 kpc {row["ext_over_law_300.0"]:.3f}')
res['A2_gauss_neutral'] = gn

# ------------------------------------------------------------------ summary
ka_ok = all(v['ok'] for v in ka.values())
res['known_answers'] = ka
res['all_known_answers_pass'] = bool(ka_ok)
out('')
out(f'all known answers pass: {ka_ok}')
if MUTATE:
    out(f'MUTATE bites: M1 (law off) bound blocks at KiDS = {all_blocked} (must be False); '
        f'M2 (max-phi) selects uncrossed = {uncrossed} and converging = {converging} (both must be False); M3 Q_ta = {qm3} (must be 0)')
    res['mutate_bites'] = dict(M1=not all_blocked, M2=(not uncrossed and not converging), M3=(qm3 == 0.0))
out(f'runtime {time.time() - T0:.1f} s')
res['runtime_s'] = time.time() - T0
suffix = '_MUTATE' if MUTATE else ''
(HERE / f'cpf1_screen{suffix}.out').write_text('\n'.join(LINES) + '\n')
(HERE / f'cpf1_screen{suffix}.json').write_text(json.dumps(res, indent=1, default=str))
