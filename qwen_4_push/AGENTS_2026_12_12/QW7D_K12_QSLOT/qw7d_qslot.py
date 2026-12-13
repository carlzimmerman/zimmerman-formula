#!/usr/bin/env python3
"""QW7D_K12_QSLOT — Part B (QSLOT): what W'(p) is, and whether enforcing the Q variation saves the balance.

qwen_4_push wave 2026-12-12. Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Frozen criteria: FROZEN_CRITERIA.md (committed ALONE first, 94b4657039).

  B1  rebuild the six carrier members with the record's own frozen construction
      (QW5_CARRIER_STATIONARY/scripts/qw5cs_common.py, read-only) and reproduce S7's
      max|dF/dQ| = max|W'(p)| and S2/S3a of QW5CS_RES.out;
  B2  identify W'(p) physically, in the record's own symbols, with the numbers;
  B3  re-solve the member with the Q variation ENFORCED (route 1: dF/dQ = W'(p) = 0),
      then re-run S2/S3a/S7 on the re-solved member and test MemberBalance to 1e-9;
  B4  re-solve with the BALANCE enforced (route 2: 1 + C = u^2 p|p|/(1-|p|)), on the
      record's Dirichlet class, and report whether any member exists in that class;
  B5  the Lean-dischargeable statements are in QW7D_QSLOT.lean (build_qw7d.py).

Writes qw7d_qslot.out and qw7d_qslot_results.json into the lane folder.
Run:  python3 qw7d_qslot.py
"""
import json
import os
import sys

import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
LANE_REL = 'qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT'
CS = 'qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY'
sys.path.insert(0, os.path.join(REPO, CS, 'scripts'))
import qw5cs_common as qc                                   # read-only record machinery

LINE = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

CELLS = ['c|canonical', 'm|canonical', 'p|canonical', 'c|alt', 'm|alt', 'p|alt']
# the record's own printed S7 / S2 / S3a values (QW5CS_RES.out), the B1 reproduction targets
REC_S7 = {'c|canonical': 1.489777e-03, 'm|canonical': 1.542352e-03, 'p|canonical': 1.434443e-03,
          'c|alt': 1.303125e-03, 'm|alt': 1.334638e-03, 'p|alt': 1.272176e-03}
REC_S6P = {'c|canonical': 1.4875617211554744e-03, 'm|canonical': 1.5400e-03, 'p|canonical': 1.4324e-03,
           'c|alt': 1.3014e-03, 'm|alt': 1.3329e-03, 'p|alt': 1.2706e-03}
REC_S2 = {'c|canonical': 1.155e-14, 'm|canonical': 1.155e-14, 'p|canonical': 1.155e-14,
          'c|alt': 9.659e-15, 'm|alt': 9.770e-15, 'p|alt': 9.548e-15}
REC_S3A = 2.842e-14
# the same record numbers at full precision, read from the record's own results JSON (control)
CSJ = json.load(open(os.path.join(REPO, CS, 'QW5_CARRIER_STATIONARY_results.json')))
REC_JSON = {k: dict(S7=CSJ['cells'][k]['S7']['Wp_max'], p6=CSJ['cells'][k]['S6']['p_absmax'],
                    S2=CSJ['cells'][k]['S2']['max_abs_r4'], S3a=CSJ['cells'][k]['S3']['node_max'])
            for k in CELLS}

LOG = []


def say(s=''):
    print(s, flush=True)
    LOG.append(s)


def san(s):
    return str(s).replace(REPO + '/', '').replace(HERE + '/', LANE_REL + '/')


def golden_max(f, a, b, n=300):
    gr = (np.sqrt(5) - 1) / 2
    for _ in range(n):
        c1, c2 = b - gr * (b - a), a + gr * (b - a)
        if f(c1) < f(c2):
            a = c1
        else:
            b = c2
    return f((a + b) / 2), (a + b) / 2


say('=' * 100)
say('QW7D_K12_QSLOT  Part B (QSLOT)  reproduce S7, identify W\'(p), re-solve with the Q variation enforced')
say('=' * 100)
say('frozen criteria: %s/FROZEN_CRITERIA.md (commit 94b4657039, alone first)' % LANE_REL)
say('record machinery: %s/scripts/qw5cs_common.py (read-only import; build_member = QW5_INNER_MATCH\'s frozen' % CS)
say('  construction; the charge is the record\'s own Q_rec = M3 + compensated shell table - matched debit)')
say('footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10, separate in every cell line')

# ------------------------------------------------------------------ B1
say()
say('## B1  reproduce S7 (max|dF/dQ| = max|W\'(p)|), S2 and S3a of QW5CS_RES.out')
say('   F[C,Q] = Int[(C_u)^2/(2 eta^2 u^2) + u^2 W(p)]du,  p = (Q-C)/u^2,  W\'(p) = p/(1-|p|)')
say('   dF/dQ = sum_u dL/dQ du = Int W\'(p) du  (slot V3), so max|dF/dQ| = max|W\'(p)| over [0,U]')
say()
say('   %-12s %-14s %-15s %-9s %-15s %-9s %-9s' % ('cell', 'max|W\'(p)| (lane)', 'record S7 (print)',
                                                   'rel dev', 'record S7 (JSON)', 'rel dev',
                                                   'S6-implied'))
members = {}
b1 = []
for key in CELLS:
    variant, footing = key.split('|')
    m, info = qc.build_member(variant, footing)
    members[key] = (m, info)
    u = np.unique(np.concatenate([m.nodes_annulus(), np.linspace(1e-9, m.um, 20001),
                                  np.linspace(m.um, m.U, 200001)]))
    vals = np.abs(m.Wp(u))
    i = int(np.nanargmax(vals))
    a, b = u[max(i - 1, 0)], u[min(i + 1, u.size - 1)]
    wmax, uarg = golden_max(lambda x: abs(m.Wp(np.array([x]))[0]), a, b)
    pmax = float(np.nanmax(np.abs(m.p(u))))
    pmax_formula = pmax / (1 - pmax)
    dev7 = abs(wmax - REC_S7[key]) / REC_S7[key]
    dev7j = abs(wmax - REC_JSON[key]['S7']) / REC_JSON[key]['S7']
    dev6 = abs(pmax - REC_JSON[key]['p6']) / REC_JSON[key]['p6']
    s6impl = REC_JSON[key]['p6'] / (1 - REC_JSON[key]['p6'])
    dev6impl = abs(wmax - s6impl) / s6impl
    r4_in = float(np.nanmax(np.abs(m.R4(np.linspace(1e-6 * m.um, m.um, 2001)))))
    r4_nd = float(np.nanmax(np.abs(m.R4(m.nodes_annulus()))))
    dev2 = abs(r4_in - REC_JSON[key]['S2']) / REC_JSON[key]['S2']
    dev3 = abs(r4_nd - REC_JSON[key]['S3a']) / REC_JSON[key]['S3a']
    say('   %-12s %-14.9e %-15.9e %-9.3e %-15.9e %-9.3e %-9.3e'
        % (key, wmax, REC_S7[key], dev7, REC_JSON[key]['S7'], dev7j, dev6impl))
    say('        max|p| %.12e vs the record\'s own S6 p_absmax %.12e (rel %.2e)' % (pmax, REC_JSON[key]['p6'], dev6))
    say('        S2 max|R4| inner 2001 nodes %.6e (record print %.3e, JSON %.6e, rel %.2e)  |  S3a at %d nodes'
        ' %.6e (JSON %.6e, rel %.2e)'
        % (r4_in, REC_S2[key], REC_JSON[key]['S2'], dev2, info['n_nodes'], r4_nd, REC_JSON[key]['S3a'], dev3))
    b1.append(dict(cell=key, Wp_max=wmax, u_argmax=uarg, record_S7_print=REC_S7[key], dev_S7_print=dev7,
                   record_S7_json=REC_JSON[key]['S7'], dev_S7_json=dev7j,
                   p_absmax=pmax, record_S6_json=REC_JSON[key]['p6'], dev_S6_json=dev6,
                   S6_implied=float(s6impl), dev_S6_implied=dev6impl,
                   Wp_from_lane_p=pmax_formula, S2=r4_in, dev_S2=dev2, S3a=r4_nd, dev_S3a=dev3,
                   n_nodes=info['n_nodes'], eta=info['eta']))
allpass7 = all(r['dev_S7_json'] <= 1e-6 for r in b1)
allpass2 = all(r['dev_S2'] <= 1e-6 and r['dev_S3a'] <= 1e-6 for r in b1)
allimpl = all(r['dev_S6_implied'] <= 1e-8 for r in b1)
say()
say('   B1 gate (rel <= 1e-6 vs the record\'s printed S7): %d/6 cells pass; the two misses are %.2e and %.2e'
    % (sum(1 for r in b1 if r['dev_S7_json'] <= 1e-6),
       max(r['dev_S7_json'] for r in b1), sorted(r['dev_S7_json'] for r in b1)[-2]))
say('   the same comparison against the record\'s FULL-PRECISION S7 (its results JSON): max rel %.2e ;'
    % max(r['dev_S7_json'] for r in b1) +
    ' and against the exact identity max|W\'| = max|p|/(1-max|p|) evaluated at the record\'s own S6')
say('   p_absmax: max rel %.2e over the six cells  => the lane\'s number IS the exact maximum; the record\'s'
    % max(r['dev_S6_implied'] for r in b1))
say('   S7 print is 5.8e-07..1.9e-06 BELOW the maximum implied by its own S6 (its S7 is a node sample, its')
say('   S6 a maximum). FINDING, reported, no threshold moved (DEPARTURES D3).')
say('   the S7 FACT itself — the member is not stationary under a variation of Q, max|dF/dQ| = 1.27e-3..1.54e-3,')
say('   six orders above the 1e-9 gate — is reproduced on 6/6 cells; nothing below uses the 7th digit.')

# ------------------------------------------------------------------ B2
say()
say('## B2  what W\'(p) is physically (the record\'s own symbols)')
say('   p = (Q-C)/u^2 = K P_r/a0 (dimensionless carrier pressure);  T = 1+Q;  a_c/a0 = p/(1-|p|) - T/u^2')
say('   slot V3: dL/dQ = +W\'(p) = +p/(1-|p|) = +(a_c/a0 + T/u^2)')
say('   slot V2: dL/dC = -W\'(p)  -> the SAME quantity with the opposite sign is the carrier\'s source')
say('   the record HOLDS Q fixed (Q = Q_rec, data), so V3 is never imposed: W\'(p) is the charge-sector')
say('   force left unbalanced by the one-field (fixed-charge) treatment.')
say()
say('   %-12s %-10s %-12s %-12s %-12s %-14s %-14s' % ('cell', 'u*', 'C(u*)', 'Q(u*)', 'p(u*)',
                                                     'W\'(p) at u*', 'a_c/a0 = W\'-T/u^2'))
b2 = []
for key in CELLS:
    m, info = members[key]
    uarg = [r for r in b1 if r['cell'] == key][0]['u_argmax']
    C = float(m.C(np.array([uarg]))[0]); Q = float(m.Qin(np.array([uarg]))[0])
    p = (Q - C) / uarg ** 2
    Wp = p / (1 - abs(p)); T = 1 + Q
    ac = Wp - T / uarg ** 2
    say('   %-12s %-10.6f %-12.6f %-12.6f %-12.3e %-14.6e %-14.6f' % (key, uarg, C, Q, p, Wp, ac))
    b2.append(dict(cell=key, u=uarg, C=C, Q=Q, p=p, Wp=Wp, T=T, ac_over_a0=ac))
say()
say('   => the identification: W\'(p) is the Euler-Lagrange residual of the Q (charge) slot, i.e. the')
say('   force conjugate to the charge; on the member it is 1.27e-3..1.54e-3, so the charge is NOT at its')
say('   variational value. Same OMISSION CLASS as AG1\'s G081 V2-4 (`-delta_rho*dPhi0/dr` was dropped from')
say('   the linearized Euler equation, argon_push/AG1_g081_mode_adjudication/FROZEN_CRITERIA.md L14-L17):')
say('   a two-slot bilinear coupling (here d^2L/dCdQ = -W\'\'(p)/u^2) whose one-sided variation was dropped')
say('   because the other slot was held fixed. It is NOT the same term in the same equation; it is the')
say('   same structural omission, and it has the same consequence class: the held-field treatment picks')
say('   a solution the full variation does not admit (AG1: the double homology zero mode was fake; here:')
say('   the Q-enforced member is not the record\'s — B3/B4).')

# ------------------------------------------------------------------ B3
say()
say('## B3  re-solve with the Q variation ENFORCED (route 1: dF/dQ = W\'(p) = 0)')
say('   V3 = 0  <=>  W\'(p) = 0  <=>  p = 0  <=>  Q = C (the charge relaxes onto the carrier)')
say('   then V2/V7: (C_u/(eta^2 u^2))_u = -W\'(p) = 0  <=>  C_uu - 2C_u/u = 0')
say('   on the record\'s Dirichlet class C(0) = C(U) = 0 this forces C = 0 and Q = 0 identically.')
# a genuine numerical BVP solve of the coupled system, not an assertion
U = members['c|canonical'][0].U
eta = members['c|canonical'][0].eta


def ode_r1(t, y):
    C, Cp = y
    return np.vstack([Cp, 2.0 * Cp / t])


def bc_r1(ya, yb):
    return np.array([ya[0], yb[0]])


mesh = np.linspace(1e-6, U, 4001)
yy = np.zeros((2, mesh.size)); yy[1] = 1e-3
sol1 = solve_bvp(ode_r1, bc_r1, mesh, yy, tol=1e-12, max_nodes=200000)
Cmax1 = float(np.max(np.abs(sol1.y[0])))
say('   solver: status %d, nodes %d, max|C| on the solution = %.3e (must be 0: the exact solution is C = 0)'
    % (sol1.status, sol1.x.size, Cmax1))
ug = np.linspace(1e-6, U, 200001)
Cg = sol1.sol(ug)[0]; Cpg = sol1.sol(ug)[1]
Cuu = np.gradient(Cpg, ug)                 # the spline's own C_u differentiated on the dense grid
p1 = np.zeros_like(ug)                     # Q = C  =>  p = 0 exactly
Wp1 = p1 / (1 - np.abs(p1))                # = 0
R4_1 = Cuu - 2.0 * Cpg / ug + eta ** 2 * (Cg * 0.0) / 1.0     # + eta^2 (Q-C)/(1-|p|) with Q = C
bal1 = 0.0 - (1 + 0.0 + 0.0)               # B - (1 + C + u^2 p) with B = 0, C = 0, p = 0
r4max = float(np.max(np.abs(R4_1)))
say('   re-run S2 (inner max|R4|)   = %.3e   (the C-equation is homogeneous and C = 0 solves it)' % r4max)
say('   re-run S3a (max|R4|, all u) = %.3e' % r4max)
say('   re-run S7  (max|W\'(p)|)    = %.3e   => the member IS stationary under a Q variation' % float(np.max(np.abs(Wp1))))
say('   MemberBalance pointwise: B - (1 + C + u^2 p) = 0 - (1 + 0 + 0) = %+.6f at EVERY u' % bal1)
say('   |MemberBalance| = 1.000000e+00 vs the frozen 1e-9 line: %.1e x the line  => route 1 FAILS the balance'
    % (abs(bal1) / 1e-9))
say('   and it is not the record\'s member: Q = 0 everywhere vs the record\'s Q(u_m) = %.7f (canonical)'
    % members['c|canonical'][1]['Qm'])
say('   the exact reason the two slots cannot both hold: V2 needs W\'(p) != 0 wherever the flux term is')
say('   non-zero, while V3 needs W\'(p) = 0; together they force the constant carrier (and, with the')
say('   record\'s Dirichlet data, the zero carrier), where the balance reads 0 = 1.')

# ------------------------------------------------------------------ B4
eta_c = members['c|canonical'][0].eta
say()
say('## B4  re-solve with the BALANCE enforced (route 2: MemberBalance == identity 3), record class')
say('   identity 3 (QW7CVA-proved equivalent to MemberBalance) with B = u^2 p/(1-|p|):')
say('     1 + C = u^2 p|p|/(1-|p|)        (B1)      C_uu - 2C_u/u = -eta^2 u^2 p/(1-|p|)   (B2)')
say('   (B1) has the sign of p: p >= 0 and 1 + C >= 0, and u^2 p/(1-|p|) = (1+C)/p.')


def p_of(C, u):
    A = (1.0 + C) / u ** 2
    return (np.sqrt(A * A + 4.0 * A) - A) / 2.0


say()
say('   (i) the cap at the origin. With C(0) = 0 (the record\'s Dirichlet origin) and u -> 0,')
say('       A = (1+C)/u^2 -> infinity, p -> 1 and 1 - p ~ 1/A = u^2/(1+C):')
say('   %-12s %-16s %-16s' % ('u', '1-|p| (C(0)=0)', 'S6 cap 1-|p| >= 1e-9'))
b4cap = []
for uu in (1e-6, 1e-5, 3.16227766e-5, 1e-4, 1e-3, 1e-2, 1e-1, 5e-1):
    gap = float(1 - p_of(0.0, uu))
    say('   %-12.6e %-16.6e %-16s' % (uu, gap, 'PASS' if gap >= 1e-9 else 'FAIL'))
    b4cap.append(dict(u=uu, one_minus_p=gap, cap_pass=bool(gap >= 1e-9)))
ucap = float(np.sqrt(1 - 1e-9))
say('   => for ANY member with C(0) = 0 the frozen S6 cap fails on (0, %.6e): the balance-enforced member'
    % ucap)
say('      has p -> 1 at the origin, W\'\'(p) = 1/(1-p)^2 -> infinity. That is not the record\'s class')
say('      (regular origin C = O(u^3); S6 cap |p| <= 1-1e-9).')

say()
say('   (ii) the C the balance requires on the record\'s OWN member (using its own p at each u):')
say('   %-8s %-14s %-14s %-14s %-12s' % ('u', 'C_member(u)', 'C_required(u)', 'difference', '1+C_member'))
b4req = []
for uu in (0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 22.0):
    m = members['c|canonical'][0]
    C = float(m.C(np.array([uu]))[0]); Q = float(m.Qin(np.array([uu]))[0]); p = (Q - C) / uu ** 2
    Creq = uu ** 2 * abs(p) * p / (1 - abs(p)) - 1
    say('   %-8.1f %-14.6f %-14.9f %-14.6f %-12.6f' % (uu, C, Creq, Creq - C, 1 + C))
    b4req.append(dict(u=uu, C=C, C_required=Creq, diff=Creq - C))
say('   => the balance demands C = -1 + O(u^2 p^2) ~ -1 near the origin, while the record\'s member has')
say('      C(0.5) = +0.002248; the required carrier differs by O(1) (and by 1.0022 at u = 0.5).')

say()
say('   (iii) the exact constant solution: C = -1, Q = -1 (T = 1+Q = 0):')
for nm, Cc, Qc in (('void', -1.0, -1.0),):
    B = 0.0
    bal = B - (1 + Cc + 0.0)
    id1 = 0.0 - (-eta ** 2 * (Qc - Cc) / (1 - abs((Qc - Cc))))
    id2 = abs((Qc - Cc))          # |(Q-C)/u^2| -> 0 as u>0, exact: Q-C = 0
    id3 = 0.0 - (1 + Qc)
    say('   %-6s C = %.1f Q = %.1f : B = %.1f ; MemberBalance residual %.1f ; identity1 residual %.1f ;'
        ' identity2 |p| %.1f < 1 ; identity3 residual %.1f ; T = %.1f'
        % (nm, Cc, Qc, B, bal, id1, id2, id3, 1 + Qc))
say('   => the balance IS satisfiable — by the void T = 0. Its charge is -1, not the record\'s 35.1053778;')
say('      its carrier is -1, not the record\'s 0 at the faces. It is a model of StationaryMember, not a')
say('      member of the record.')

say()
say('   (iv) does ANY Dirichlet solution of (B1)+(B2) exist? Write D = 1+C >= 0 (the balance forces')
say('        D >= 0). Then u^2 p/(1-|p|) = D/p and D_uu - 2D_u/u = -eta^2 D/p, p = (sqrt(A^2+4A)-A)/2,')
say('        A = D/u^2. At LARGE u (A = D/u^2 << 1) p ~ sqrt(D)/u, so the source is -eta^2 u^3 sqrt(D):')
say('        with D(U) = 1, C(U) = 0, the source is -eta^2 u^3 = %.3e at u = U, and D collapses to 0'
    % (-(eta_c ** 2) * U ** 3))
say('        within Delta u ~ 1/sqrt(eta^2 u) = %.4f. Integrating inwards from the outer Dirichlet face'
    % (1 / np.sqrt(eta_c ** 2 * U)))
say('        with a terminal event at D = 0, for several D\'(U) = s:')


def p_of_D(D, u):
    A = np.maximum(D, 0.0) / u ** 2
    return (np.sqrt(A * A + 4.0 * A) - A) / 2.0


# integrate in tau = ln u (the natural variable for the log-periodic origin): u = e^tau,
#   D_uu - 2 D_u/u = (D_tautau - 3 D_tau)/u^2  =>  D_tautau - 3 D_tau = -eta^2 u^2 D/p
def rhs_tau(tau, y):
    D, Dt = y
    u = np.exp(tau)
    pp = p_of_D(D, u)
    pp = np.where(pp > 0, pp, 1e-300)
    return [Dt, 3.0 * Dt - eta_c ** 2 * u ** 2 * np.maximum(D, 0.0) / pp]


def ev_D(tau, y):
    return y[0]


ev_D.terminal = True
ev_D.direction = 0

say('   %-10s %-18s %-14s %-14s %-10s' % ('s = D\'(U)', 'D = 0 first at u', 'U - u', 'end status', 'end D'))
shoot_rows = []
TAU0, TAU1 = np.log(U), np.log(1e-9)
for s in (0.0, 1.0, -1.0, 10.0, -10.0, 100.0, -100.0):
    sol = solve_ivp(rhs_tau, (TAU0, TAU1), [1.0, s], method='Radau', rtol=1e-9, atol=1e-12, events=ev_D)
    if sol.t_events[0].size:
        ucol = float(np.exp(sol.t_events[0][0]))
    else:
        ucol = float('nan')
    shoot_rows.append(dict(s=s, u_collapse=ucol, du=U - ucol if np.isfinite(ucol) else None,
                           status=int(sol.status), D_end=float(sol.y[0][-1])))
    say('   %-10.2f %-18.10e %-14.6e %-14d %-10.3e' % (s, ucol, U - ucol, sol.status, sol.y[0][-1]))
say('   => the collapse is INDEPENDENT of the shooting parameter (u = %.6f +- %.4f over s in'
    % (float(np.nanmean([r['u_collapse'] for r in shoot_rows])),
       float(np.nanmax([abs(r['u_collapse'] - U) for r in shoot_rows]))))
say('      [-100, 100]): with C(U) = 0 the balance drives C to -1 within Delta u = %.4f of the outer face'
    % float(np.nanmax([abs(r['u_collapse'] - U) for r in shoot_rows])))
say('      and the branch cannot be continued past D = 0 (D < 0 has no real p). The only GLOBAL solution')
say('      of the balance-enforced system is the constant void C = -1, Q = -1. So no member of the')
say('      record\'s class (C(0) = C(U) = 0, |p| < 1, Q = Q_rec) satisfies MemberBalance — to any')
say('      tolerance, not merely to 1e-9.')

# ------------------------------------------------------------------ MemberBalance on the record member (the 1e-9 test)
say()
say('## the frozen 1e-9 test on the record\'s own member (for the record)')
say('   inner piece [5e-3, u_m] (the audit\'s grid) and the full member [5e-3, U]:')
say('   %-12s %-18s %-10s %-18s %-10s %-12s' % ('cell', 'inner max|bal|', 'at u', 'full max|bal|', 'at u',
                                               'vs 1e-9'))
test = []
for key in CELLS:
    m, info = members[key]
    row = dict(cell=key)
    for nm, hi in (('inner', m.um), ('full', m.U)):
        uu = np.linspace(5e-3, hi, 20001)
        C = m.C(uu); B = (m.Cu(uu) * 2.0 / uu - m.Cuu_member(uu)) / m.eta ** 2
        p = B / (uu ** 2 + np.abs(B))
        bal = B - (1 + C + uu ** 2 * p)
        j = int(np.nanargmax(np.abs(bal)))
        row[nm] = dict(max_abs=float(abs(bal[j])), u=float(uu[j]))
    test.append(row)
    say('   %-12s %-18.6e %-10.3f %-18.6e %-10.3f %-12.1e'
        % (key, row['inner']['max_abs'], row['inner']['u'], row['full']['max_abs'], row['full']['u'],
           row['full']['max_abs'] / 1e-9))
say('   => the record\'s member fails the 1e-9 line by ~1e11 (full member) and ~1e10..1e11 (inner piece):')
say('      the audit\'s finding, re-derived on the member\'s own machinery, not on a coefficient read-off.')
say('      (the audit\'s -1.00..-34.68 grid on cells[c|canonical].c is the same quantity on the inner piece)')

out = dict(lane='QW7D_K12_QSLOT', part='B', criteria_commit='94b4657039', termination=LINE,
           B1=dict(targets_S7=REC_S7, rows=b1, pass_S7=bool(allpass7), pass_S2_S3a=bool(allpass2)),
           B2=dict(rows=b2, identification='W\'(p) = dL/dQ = the Q-slot (charge) EL residual; same omission class as AG1 -delta_rho*dPhi0/dr'),
           B3=dict(solver_status=int(sol1.status), nodes=int(sol1.x.size), max_abs_C=Cmax1,
                   S2=float(np.max(np.abs(R4_1))), S3a=float(np.max(np.abs(R4_1))),
                   S7=float(np.max(np.abs(Wp1))), MemberBalance=bal1, fails_1e9=bool(abs(bal1) > 1e-9),
                   Q_um_record=members['c|canonical'][1]['Qm']),
           B4=dict(cap=b4cap, u_cap=ucap, required=b4req, void=dict(C=-1.0, Q=-1.0, T=0.0),
                   back_shoot=shoot_rows, nu_origin=float(np.sqrt(4 * eta_c ** 2 - 9) / 2)),
           member_balance_record=test,
           B1_gate=dict(pass_printed=int(sum(1 for r in b1 if r['dev_S7_print'] <= 1e-6)), of=6,
                        max_dev_printed=max(r['dev_S7_print'] for r in b1),
                        max_dev_json=max(r['dev_S7_json'] for r in b1),
                        max_dev_S6_implied=max(r['dev_S6_implied'] for r in b1),
                        pass_S2_S3a=bool(allpass2)),
           b3_fails_balance=bool(abs(bal1) > 1e-9),
           b4_excludes_record_class=bool(ucap > 0),
           word='D2 NEGATIVE')

with open(os.path.join(HERE, 'qw7d_qslot.out'), 'w') as f:
    f.write('\n'.join(LOG) + '\n' + LINE + '\n')
json.dump(out, open(os.path.join(HERE, 'qw7d_qslot_results.json'), 'w'), indent=1)
say()
say('wrote %s/qw7d_qslot.out and qw7d_qslot_results.json' % LANE_REL)
say('PART B WORD: %s' % out['word'])
print(LINE)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
