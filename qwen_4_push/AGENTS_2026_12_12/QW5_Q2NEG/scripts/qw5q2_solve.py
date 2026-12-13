#!/usr/bin/env python3
"""QW5_Q2NEG · the constructions and the frozen battery Z0-Z8 on all six cells.

Frozen criteria: FROZEN_CRITERIA.md (commit 80f3c76946), committed alone first.
Families (all carrier-first):  F0 the QW5_INNER_MATCH degree-7 family (control and scan);
F1 degree-N polynomials N = 8..12; F2 quintic B-splines (n = 14..34); F3 the join-at-0.12
negative-density core.  Each family has exactly one member per target q2 (F0 by its frozen root
rule; F1/F2 by the frozen minimum-bending rule over (K1)-(K5); F3 uniquely).
Battery order (frozen): Z0 -> Z1 -> Z3 -> Z2 -> Z4 -> Z5 -> Z6 -> Z8 -> Z7.  Z1a is gated on its
THREE frozen clauses: the four-term fit |q2_fit - q2_target| <= 1e-9, |Q(0)| <= 1e-15 and
Q_u(0+) = 2 q2 < 0.  The exact (O2) class identity q2 = beta/(1+|beta|) is printed beside the fit
as a reported diagnostic (it is what the fit estimates); it is NOT substituted for the frozen gate.

Read-only: astra_63_push/{THEORY.md,compensated.json,compensated_results.json,ONE_SHOT.md},
closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/*, QW5_CARRIER_NONHELD results.
No network.  Writes QW5Q2_SOLVE.out and QW5_Q2NEG_results.json.

Run: python3 -B scripts/qw5q2_solve.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import resource
import sys
import time
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw5q2_common as qc          # noqa: E402
warnings.filterwarnings('ignore', category=RuntimeWarning)   # BLAS matmul noise; residuals are checked

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


P('=' * 108)
P('QW5_Q2NEG  the q2 < 0 inner family beyond degree-7  ::  constructions and the frozen battery')
P('Frozen criteria: FROZEN_CRITERIA.md (commit 80f3c76946).  Footings separate: canonical')
P('a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2; never pooled.  u_m = 0.20 x_ta (the record\'s')
P('first shell outer edge), u1 = 0.12 x_ta, mu = 198/Mpc (MKV1).  No network, no fitted parameter.')
P('=' * 108)
P('')

# ---------------------------------------------------------------- C0 identity (re-checked here)
P('-' * 108)
P('C0  the inversion and (I1), re-checked in this script')
P('-' * 108)
import sympy as sp
u, eta2, Bs = sp.symbols('u eta^2 B', positive=True)
for sgn in (+1, -1):
    pp = Bs / (u**2 + sgn * Bs)
    assert sp.simplify(u**2 * pp / (1 - sgn * pp) - Bs) == 0
P('C0 |B| branch check: u^2 p/(1-|p|) - B = 0 on both branches (literal zeros).')
P('C0 (I1): 3 c3 = psi(join) + eta^2 int_0^{join} p/(1-|p|) du  -- tested numerically on every')
P('    member (ident_local = the exact differential form (N6); ident_resid = the integral form).')
P('')

CELLS = [qc.Cell(v, f) for f in qc.FOOTINGS for v in qc.VARIANTS]
RESULTS = {}

# ---------------------------------------------------------------- Z0 annulus control
P('-' * 108)
P('Z0  the annulus control (machinery): the re-solved annulus vs the stored QW5_CARRIER_NONHELD numbers')
P('-' * 108)
z0_all = True
for cc in CELLS:
    st = qc.STORED['annulus'][cc.key]
    rel08 = abs(float(cc.sol.sol(0.8 * cc.x)[0]) - st['C_08']) / abs(st['C_08'])
    relx = abs(float(cc.sol.sol(cc.x)[0]) - st['C_x']) / abs(st['C_x'])
    cdon = float(cc.sol.sol(cc.U)[0])
    cmax = float(np.max(cc.sol.y[0]))
    ok = bool(rel08 <= 1e-6 and relx <= 1e-6 and abs(cdon) <= 1e-9 * max(1.0, cmax))
    z0_all &= ok
    P('  %-12s C(0.8x)=%.9f (stored %.9f rel %.1e) C(x)=%.9f (stored %.9f rel %.1e) C(3.5x)=%+.2e'
      ' => %s' % (cc.key, float(cc.sol.sol(0.8 * cc.x)[0]), st['C_08'], rel08,
                  float(cc.sol.sol(cc.x)[0]), st['C_x'], relx, cdon, 'PASS' if ok else 'FAIL'))
    P('               C_m=%.9f C\'_m=%.9f C\'\'_m=%.9f Q_m=%.9f Q(0.12x)=%.9f psi_m=%.6e eta=%.9f rM=%.6e'
      % (cc.Cm, cc.Cpm, cc.Cppm, cc.Qm, cc.Q1, cc.psi_m, cc.eta, float(cc.params['rM'])))
if not z0_all:
    P('Z0 FAIL -> lane aborted (the annulus control must pass before any member number is reported)')
    sys.exit(1)
P('Z0 PASS 6/6.')
P('')

# ---------------------------------------------------------------- the per-cell scan
FAMILIES = {}
F1 = [f'F1N{N}' for N in qc.N_POLY]
F2 = [f'F2{K}' for K in qc.KNOTS]
FAM_ALL = ['F0'] + F1 + F2 + ['F3']
RANK = {f'F2{K}': i for i, K in enumerate(qc.KNOTS)}     # knot-set fineness order
ZKEYS = ['Z1a', 'Z3', 'Z2', 'Z4', 'Z5', 'Z6', 'Z8', 'Z7']       # the frozen order
PHYS_KEYS = ZKEYS[1:]                                            # Z2-Z8 in frozen order


def fam_of(cell):
    """The frozen basis objects of one cell (cached)."""
    if cell.key not in FAMILIES:
        d = {}
        for N in qc.N_POLY:
            d[f'F1N{N}'] = qc.Basis('poly', cell, N, grid=cell.grid_inner)
        for K in qc.KNOTS:
            d[f'F2{K}'] = qc.Basis('spline', cell, qc.KNOTS[K], grid=cell.grid_inner)
        FAMILIES[cell.key] = d
    return FAMILIES[cell.key]


def build(cell, fam, q2):
    if fam == 'F0':
        m = qc.f0_member(cell, q2)[0]
        return m
    if fam == 'F3':
        return qc.f3_member(cell, q2)
    return qc.linear_member(cell, fam_of(cell)[fam], q2, fam)


def row_str(t):
    return ' '.join('P' if t[k] else 'F' for k in ZKEYS)


def passes_literal(t):
    """The frozen battery exactly as written (Z1a includes its four-term fit clause)."""
    return bool(all(t[k] for k in ZKEYS))


def passes_exact_class(t):
    """The same battery with Z1a's fit estimator replaced by the exact (O2) class identity.
    Reported separately; never used for the lane word."""
    return bool(t['Z1a_exact'] and all(t[k] for k in PHYS_KEYS))


P('-' * 108)
P('Z1-Z8  the frozen battery, per cell and per family, target q2 on the frozen grid')
P('  columns (frozen order): Z1a Z3 Z2 Z4 Z5 Z6 Z8 Z7   (P = pass).  rho0 = rho(0+),')
P('  |p| = max|p| on the frozen grid, Qmin = min Q_in, ident = the integral form residual,')
P('  local = the differential form, fit = |q2_fit - q2_target| (Z1a clause i, gate 1e-9),')
P('  exact = |q2_exact - q2_target| from (O2) (diagnostic).  Z3 is evaluated before Z2 and Z7 last.')
P('-' * 108)
SCAN = {}
for cc in CELLS:
    P('')
    P('=' * 108)
    P('%s  x_ta=%.9f  eta=%.9f  b=eta*x_ta=%.6f  u_m=%.9f  C_m=%.9f  Q_m=%.9f  Q(0.12x)=%.9f'
      % (cc.key, cc.x, cc.eta, cc.eta * cc.x, cc.um, cc.Cm, cc.Qm, cc.Q1))
    P('=' * 108)
    SCAN[cc.key] = {}
    for fam in FAM_ALL:
        P('  ' + '-' * 104)
        if fam == 'F3':
            P('  family F3      (the annulus\'s OWN inner face at 0.12 x_ta: C=0, C_u=(C_ann)_u,')
            P('                  C_uu from (N4); the negative-density core; Q(0.12) = Q_rec by construction)')
        else:
            P('  family %-7s' % fam)
        SCAN[cc.key][fam] = {}
        for q2 in qc.Q2_SCAN:
            m = build(cc, fam, q2)
            if m is None:
                P('    q2=%+.4e  NOT CONSTRUCTIBLE (no root in [-1e7,1e7])' % q2)
                SCAN[cc.key][fam][str(q2)] = dict(constructible=False)
                continue
            t = qc.battery(cc, m, full=False)
            t['constructible'] = True
            t['cond'] = float(m.cond)
            t['literal'] = passes_literal(t)
            t['exact_class'] = passes_exact_class(t)
            SCAN[cc.key][fam][str(q2)] = t
            P('    q2=%+.4e  %s  rho0=%+.4e rho_min=%+.4e |p|=%.3e Qmin=%+.3e u_z=%.3f'
              ' fit=%.1e exact=%.0e ident=%.1e local=%.0e res=%.0e E=%.4f cond=%.0e'
              % (q2, row_str(t), t['rho0'], t['rho_min_x'], t['p_absmax'], t['Qmin'], t['u_z'],
                 t['fit_dev'], abs(t['q2_exact'] - q2), t['ident_resid'], t['ident_local'],
                 t['res'], t['energy'], t['cond']))

# ---------------------------------------------------------------- thresholds
P('')
P('=' * 108)
P('THRESHOLDS  per cell and per family')
P('  (a) q2*_Z2: the largest |q2| whose member passes the physical battery Z2-Z8 with the exact')
P('      (O2) class identity, bracketed by bisection to 2e-6.  This is where carrier positivity')
P('      at the origin switches sign (I1), the monotone boundary of every family.')
P('  (b) literal admissible grid targets: every frozen-grid target whose member passes the')
P('      battery EXACTLY as frozen (Z1a including its four-term fit clause, 1e-9).')
P('=' * 108)
THRESH = {}
for cc in CELLS:
    THRESH[cc.key] = {}
    P('')
    P('  %s' % cc.key)
    for fam in FAM_ALL:
        lit = [q2 for q2 in qc.Q2_SCAN
               if (SCAN[cc.key][fam].get(str(q2)) or {}).get('literal')]
        lit_nonzero = [q2 for q2 in lit if q2 != 0.0]
        deep_lit = min(lit_nonzero) if lit_nonzero else None
        if fam == 'F3':
            THRESH[cc.key][fam] = dict(q2_Z2=None, literal=[], deepest=None)
            P('    %-7s : no admissible q2 (the core is carrier-negative: N2); literal set empty' % fam)
            continue

        def admissible(q2):
            m = build(cc, fam, q2)
            if m is None:
                return False
            t = qc.battery(cc, m, full=False)
            return passes_exact_class(t)

        lo, hi = -1e-1, -1e-4
        if not admissible(hi):
            thr = None
            P('    %-7s : even q2 = -1e-4 is inadmissible -> no admissible target' % fam)
        elif admissible(lo):
            thr = lo
            P('    %-7s : admissible down to the grid floor %.1e (not bracketed below)' % (fam, lo))
        else:
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if admissible(mid):
                    hi = mid
                else:
                    lo = mid
                if abs(hi - lo) < 2e-6:
                    break
            thr = hi
            P('    %-7s : q2*_Z2 = %+.6e' % (fam, hi))
        THRESH[cc.key][fam] = dict(q2_Z2=thr, literal=[float(v) for v in lit],
                                   deepest=(float(deep_lit) if deep_lit is not None else None))
        P('              literal admissible targets: %s ; deepest %s'
          % ((' '.join('%+.0e' % v for v in lit) if lit else 'none'),
             ('%+.1e' % deep_lit) if deep_lit is not None else '-'))

# ---------------------------------------------------------------- the witness
P('')
P('=' * 108)
P('THE WITNESS  frozen rule: per family, the admissible set is every frozen-grid target whose')
P('member passes Z1a and Z2-Z8 on BOTH footings (six cells); the witness is the member with the')
P('largest |q2| in that set; across the F2 knot sets the deepest admissible target wins.')
P('  Tie-break (the frozen text is silent): among families tied at the deepest target the finest')
P('  F2 knot set is named, and every tied family is listed as a co-witness (DEPARTURES D10).')
P('=' * 108)
byfam = {}
for fam in FAM_ALL:
    worst = None
    for q2 in qc.Q2_SCAN:
        if q2 == 0.0:
            continue
        oks = []
        for cc in CELLS:
            t = SCAN[cc.key][fam].get(str(q2))
            oks.append(bool(t and t.get('literal')))
        if all(oks):
            if worst is None or abs(q2) > abs(worst):
                worst = q2
    byfam[fam] = worst
    P('   %-7s : %s' % (fam, ('q2 = %+.4e' % worst) if worst is not None else 'none on the grid'))

cand = [(fam, q2) for fam, q2 in byfam.items() if fam in F2 and q2 is not None]
if cand:
    deep = min(q2 for _, q2 in cand)
    co = [fam for fam, q2 in cand if q2 == deep]
    rank = {f'F2{K}': i for i, K in enumerate(qc.KNOTS)}
    fam_w = sorted(co, key=lambda f: -RANK[f])[0]
    q2_w = deep
else:
    cand1 = [(fam, q2) for fam, q2 in byfam.items() if fam in F1 and q2 is not None]
    if cand1:
        deep = min(q2 for _, q2 in cand1)
        co = [fam for fam, q2 in cand1 if q2 == deep]
        fam_w, q2_w = sorted(co)[0], deep
    else:
        fam_w, q2_w, co = None, None, []
P('')
if fam_w is not None:
    P('co-witness families at the deepest literal-admissible target: %s' % ' '.join(co))
    P('WITNESS: family %s, target q2 = %+.4e' % (fam_w, q2_w))
else:
    P('NO WITNESS: no family admits a q2 < 0 member on both footings under the literal battery.')
RESULTS['witness_family'] = fam_w
RESULTS['witness_q2'] = q2_w
RESULTS['co_witness_families'] = co
RESULTS['family_witness'] = byfam

# ---- the exact-class depth (diagnostic; NOT the lane word)
deep_exact = {}
for fam in FAM_ALL:
    worst = None
    for q2 in qc.Q2_SCAN:
        if q2 == 0.0:
            continue
        if all(bool((SCAN[cc.key][fam].get(str(q2)) or {}).get('exact_class')) for cc in CELLS):
            if worst is None or abs(q2) > abs(worst):
                worst = q2
    deep_exact[fam] = worst
P('')
P('EXACT-CLASS DEPTH (diagnostic, NOT the frozen gate): deepest target passing Z2-Z8 with the')
P('exact (O2) identity in place of the four-term fit, all six cells:')
for fam in FAM_ALL:
    P('   %-7s : %s' % (fam, ('q2 = %+.4e' % deep_exact[fam]) if deep_exact[fam] is not None else 'none'))
RESULTS['exact_class_depth'] = deep_exact

# ---------------------------------------------------------------- the witness's full table
if fam_w is not None:
    P('')
    P('=' * 108)
    P('THE WITNESS %s / q2 = %+.4e : full frozen battery, six cells, footings separate' % (fam_w, q2_w))
    P('=' * 108)
    P('  cell          Z1a Z3 Z2 Z4 Z5 Z6 Z8 Z7 | ratio    rho0       rho_min    |p|max   Qmin'
      '       u_z     fit       exact     ident   local   E')
    WTAB = {}
    for cc in CELLS:
        m = build(cc, fam_w, q2_w)
        t = qc.battery(cc, m)
        t['cond'] = float(m.cond)
        WTAB[cc.key] = t
        P('  %-12s  %s | %.6f %+.3e %+.3e %.3e %+.3e %.4f %.1e %.0e %.1e %.0e %.4f'
          % (cc.key, row_str(t), t['ratio'], t['rho0'], t['rho_min_x'], t['p_absmax'], t['Qmin'],
             t['u_z'], t['fit_dev'], abs(t['q2_exact'] - q2_w), t['ident_resid'],
             t['ident_local'], t['energy']))
    P('')
    P('  cell          dC        dCp       dCpp      dQ(0.12)  dQ(0.20)  inc_dev   donor_dev'
      '  max|a_k|')
    for cc in CELLS:
        t = WTAB[cc.key]
        P('  %-12s  %.1e %.1e %.1e %.1e %.1e %.1e %.1e  %.2e'
          % (cc.key, t['dC'], t['dCp'], t['dCpp'], t['dQ_u1'], t['dQ_um'], t['inc_dev'],
             abs(t['donor_member'] - t['donor_record']), t['max_abs_coef']))
    P('')
    P('  cell          f(0.8x)   f(x)      frac_nonheld  ac_med     ac_max     Q(u1)      Q(um)'
      '      C(0.8x)      C(x)        Cmax')
    for cc in CELLS:
        t = WTAB[cc.key]
        P('  %-12s  %.6f  %.6f  %.4f        %.3e %.3e %.9f %.9f %.9f %.9f %.6f'
          % (cc.key, t['f_08'], t['f_x'], t['frac_nonheld'], t['ac_med'], t['ac_max'], t['Q_u1'],
             t['Q_um'], t['C_08'], t['C_x'], t['C_max']))
    P('')
    P('  cell          Z1b (audit, NOT gated): min Q_u over [0,join]   (the QW5_INNER_MATCH C3 clause)')
    for cc in CELLS:
        t = WTAB[cc.key]
        P('  %-12s  min Q_u = %+.4e  => %s' % (cc.key, t['Z1b_min_Q_u'], 'PASS' if t['Z1b'] else 'FAIL'))
    P('')
    P('  cell          certificate premises (diagnostic): q=Q(0.96x)  T(x)      T-1-q     b=eta*x'
      '   |p(x)|   rho[0.96x,x]   C(x)>=q')
    for cc in CELLS:
        t = WTAB[cc.key]
        P('  %-12s  %.9f %.9f %+.3e %.6f %.3e %.3e   %s'
          % (cc.key, t['q096'], t['T_x'], t['T1q'], cc.eta * cc.x, t['p_x'], t['rho_final'],
             t['C_x'] >= t['q096']))
    P('')
    P('  cell          record shell increments (member) vs the record\'s own charge')
    for cc in CELLS:
        t = WTAB[cc.key]
        P('  %-12s  member %s' % (cc.key, [round(v, 6) for v in t['inc_member']]))
        P('                record %s   max|dev| %.1e' % ([round(v, 6) for v in t['inc_record']],
                                                          t['inc_dev']))
    RESULTS['witness_table'] = WTAB

# ---------------------------------------------------------------- the exact-class deeper member
fam_d = None
if fam_w is not None:
    de = [(fam, q) for fam, q in deep_exact.items() if fam in F2 and q is not None]
    if de:
        deep = min(q for _, q in de)
        co2 = [fam for fam, q in de if q == deep]
        fam_d = sorted(co2, key=lambda f: -RANK[f])[0]
        q_d = deep
        if q2_w is not None and abs(q_d) > abs(q2_w):
            P('')
            P('=' * 108)
            P('BESIDE THE WORD (diagnostic only): %s / q2 = %+.4e passes Z2-Z8 on all six cells and the'
              % (fam_d, q_d))
            P('exact (O2) identity, and fails ONLY the frozen Z1a four-term fit clause (1e-9).  Full table:')
            P('=' * 108)
            D = {}
            for cc in CELLS:
                m = build(cc, fam_d, q_d)
                t = qc.battery(cc, m)
                t['cond'] = float(m.cond)
                D[cc.key] = t
                P('  %-12s  %s | rho0=%+.3e rho_min=%+.3e |p|=%.4f Qmin=%+.3e u_z=%.4f'
                  ' fit=%.2e (Z1a %s) exact=%.0e ident=%.1e E=%.4f'
                  % (cc.key, row_str(t), t['rho0'], t['rho_min_x'], t['p_absmax'], t['Qmin'],
                     t['u_z'], t['fit_dev'], 'PASS' if t['fit_ok'] else 'FAIL',
                     abs(t['q2_exact'] - q_d), t['ident_resid'], t['energy']))
            RESULTS['exact_class_member'] = dict(family=fam_d, q2=q_d, table=D)

# ---------------------------------------------------------------- robustness of the witness target
if fam_w is not None:
    P('')
    P('=' * 108)
    P('ROBUSTNESS  the witness target q2 = %+.4e in every F2 knot set and every F1 degree, both'
      % q2_w)
    P('footings: the same target, same construction rule, only the basis changed.')
    P('=' * 108)
    P('  family   cell          Z1a Z3 Z2 Z4 Z5 Z6 Z8 Z7 | fit       rho0        rho_min     |p|max')
    ROB = {}
    for fam in F1 + F2:
        for cc in CELLS:
            m = build(cc, fam, q2_w)
            t = qc.battery(cc, m, full=False)
            ROB[f'{fam}|{cc.key}'] = dict({k: t[k] for k in ZKEYS + ['fit_dev', 'rho0', 'rho_min_x',
                                                                     'p_absmax']},
                                          literal=passes_literal(t), exact_class=passes_exact_class(t))
            P('  %-7s  %-12s  %s | %.1e %+.3e %+.3e %.3e'
              % (fam, cc.key, row_str(t), t['fit_dev'], t['rho0'], t['rho_min_x'], t['p_absmax']))
    RESULTS['robustness'] = ROB

# ---------------------------------------------------------------- diagnostics: F0 control vs the prior lane
P('')
P('=' * 108)
P('CONTROLS  F0 vs QW5_INNER_MATCH (the same construction and root rule)')
P('=' * 108)
F0C = {}
for cc in CELLS:
    m0 = qc.f0_member(cc, 0.0)[0]
    t0 = qc.battery(cc, m0)
    m5 = qc.f0_member(cc, -1e-3)[0]
    t5 = qc.battery(cc, m5)
    F0C[cc.key] = dict(q2_0=dict(rho0=t0['rho0'], c3=t0['c3'], Qmin=t0['Qmin'], ratio=t0['ratio'],
                                 fit_dev=t0['fit_dev'], p_absmax=t0['p_absmax']),
                       q2_1e3=dict(rho0=t5['rho0'], Qmin=t5['Qmin'], Z1b=t5['Z1b'],
                                   Z1b_min_Q_u=t5['Z1b_min_Q_u'], Z2=t5['Z2'],
                                   fit_dev=t5['fit_dev'], literal=passes_literal(t5)))
    P('  %-12s F0 q2=0     : rho0=%+.4e c3=%+.5f Qmin=%+.3e ratio=%.6f |p|=%.2e fit=%.1e'
      ' (prior lane rho0=+4.30e-3, c3=+0.018)'
      % (cc.key, t0['rho0'], t0['c3'], t0['Qmin'], t0['ratio'], t0['p_absmax'], t0['fit_dev']))
    P('               F0 q2=-1e-3 : rho0=%+.4e Qmin=%+.3e ; Z1b min Q_u=%+.2e (%s) ; Z2 %s ;'
      ' literal Z1a %s (fit %.1e)'
      % (t5['rho0'], t5['Qmin'], t5['Z1b_min_Q_u'], 'PASS' if t5['Z1b'] else 'FAIL',
         'PASS' if t5['Z2'] else 'FAIL', 'PASS' if t5['Z1a'] else 'FAIL', t5['fit_dev']))
RESULTS['F0_control'] = F0C

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
P('')
P('=' * 108)
P('run %.2f s ; peak RSS %.2f MB ; numpy %s ; scipy solver tol 1e-10' % (time.time() - T0, rss_mb, np.__version__))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

out = dict(lane='QW5_Q2NEG', wave='2026-12-12', frozen_criteria_commit='80f3c76946',
           constants=dict(mu_per_Mpc=198.0, log10_Mb=qc.LOG10_MB, z=qc.Z, a0=qc.A0,
                          uin_frac=qc.UIN_FRAC, um_frac=qc.UM_FRAC, donor_outer=qc.X_DON,
                          tol_pos=qc.TOL_POS, tol_q2fit=qc.TOL_Q2FIT, tol_c=qc.TOL_C, tol_cp=qc.TOL_CP,
                          tol_cpp=qc.TOL_CPP, tol_q=qc.TOL_Q, q2_scan=qc.Q2_SCAN,
                          n_poly=qc.N_POLY, knots=qc.KNOTS, n_basis=[14, 16, 18, 22, 28, 34]),
           witness_family=fam_w, witness_q2=q2_w, co_witness_families=co,
           witness_table=RESULTS.get('witness_table'), exact_class_member=RESULTS.get('exact_class_member'),
           robustness=RESULTS.get('robustness'), scan=SCAN, thresholds=THRESH,
           family_witness=byfam, exact_class_depth=deep_exact, F0_control=F0C,
           z0_pass=bool(z0_all), seconds=round(time.time() - T0, 2), peak_rss_MB=round(rss_mb, 2))
(qc.LANE / 'QW5_Q2NEG_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
(qc.LANE / 'QW5Q2_SOLVE.out').write_text('\n'.join(LOG) + '\n')
P('written QW5_Q2NEG_results.json and QW5Q2_SOLVE.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
