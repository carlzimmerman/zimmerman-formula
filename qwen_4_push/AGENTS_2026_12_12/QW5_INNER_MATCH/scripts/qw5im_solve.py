#!/usr/bin/env python3
"""QW5_INNER_MATCH C1-C7, C9, C10 - build the FULL member 0 -> 3.5 x_ta and run the frozen carrier tests.

Frozen construction (FROZEN_CRITERIA.md, commit 4ddab68c5b): per cell (variant c/m/p x footing canonical/alt)
the annulus member of QW5_CARRIER_NONHELD is re-solved on [0.12 x_ta, 3.5 x_ta]; on [0, u_m] with
u_m = 0.20 x_ta (the record's first shell outer edge) a degree-7 carrier polynomial in s = u/u_m is fixed by
the eight frozen conditions (C(0)=C'(0)=C''(0)=C''''(0)=0; C(u_m), C'(u_m) continuous; Q(u_m)=Q_rec(u_m);
Q(0.12 x_ta)=Q_rec(0.12 x_ta)).  The central charge profile is the carrier-first inverse
Q = C + u^2 B/(u^2+|B|), B = (2C'/u - C'')/eta^2, so (N4) holds identically.  The FULL member is the
composite pair.

Frozen order: C1 annulus control; C2 origin class; C3 construction admissibility/matching; C4 the two-radius
nondecreasing-carrier test FIRST; C5 positivity on (0, x_ta]; C6 endpoints; C7 matched donors; C9 held
audit; C10 certificate premises (diagnostic).  C8 (the six W1 CENTRAL controls) is scripts/qw5im_score.py.
The q2<=0 class scan is run after the canonical member.

No parameter is fitted.  Read-only: astra_63_push/compensated_results.json, compensated.json,
closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/{rgk1_layout_eval.py,rgk1_layout.npz},
qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/QW5_CARRIER_NONHELD_results.json (the stored annulus
control only).  Writes QW5IM_SOLVE.out, QW5_INNER_MATCH_results.json.

Run: python3 -B scripts/qw5im_solve.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import math
import os
import resource
import runpy
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
assert (REPO / 'astra_63_push' / 'THEORY.md').is_file(), 'run from inside the repository checkout'
RGK1 = REPO / 'closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule'
rgk = runpy.run_path(str(RGK1 / 'rgk1_layout_eval.py'))
NODES = dict(np.load(RGK1 / 'rgk1_layout.npz'))
RESULTS = json.loads((REPO / 'astra_63_push' / 'compensated_results.json').read_text())
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
STORED = json.loads((LANE.parent / 'QW5_CARRIER_NONHELD' / 'QW5_CARRIER_NONHELD_results.json').read_text())
MPC = 3.0856775814913673e22
MU_BENCH = 198.0 / MPC                  # MKV1 conditional constant-stiffness benchmark
VARIANTS = ['c', 'm', 'p']
FOOTINGS = ['canonical', 'alt']
LOG10_MB, Z = 10.75, 0.3
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X_DON = 3.5
EDGES = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 4.00])
UIN_FRAC = 0.12
UM_FRAC = 0.20                          # frozen matching radius = the record's first shell outer edge
TOL_POS = -1e-15
TOL_DON = 1e-9
TOL_RES = 1e-6
TOL_Q2 = 1e-6
TOL_C2 = 1e-9
TOL_C4 = 1e-9
TOL_MATCH_C = 1e-9
TOL_MATCH_CP = 1e-8
TOL_MATCH_Q = 1e-9
TOL_MATCH_Q012 = 1e-7
Q2_SCAN = [0.0, -1e-3, -5e-3, -1e-2, -5e-2, -1e-1, -2e-1, -5e-1]
ROOT_SCAN_HALF = 1e7
ROOT_SCAN_N = 20001

cuts = np.array(COMP['log10_Mb_edges'])
w_row = np.array(COMP['tenths_of_XMb'][int(np.searchsorted(cuts, LOG10_MB)) - 1], float) / 10.0
shell_edges = np.array(COMP['shell_edges'], float)
donor_edges = COMP['donor_edges']
assert list(donor_edges) == [1, 3.5], 'the record donor edges are 1 and 3.5'


def vfrac(u, a, b):
    u = np.asarray(u, float)
    out = np.zeros_like(u)
    m = (u > a) & (u < b)
    out[m] = (u[m]**3 - a**3) / (b**3 - a**3)
    out[u >= b] = 1.0
    return out


def cell(variant, footing):
    i = int(np.argmin(abs(NODES['LMG'] - LOG10_MB)))
    j = int(np.argmin(abs(NODES['ZG'] - Z)))
    p = rgk['node_params'](NODES, FOOTINGS.index(footing), VARIANTS.index(variant), i, j)
    st = RESULTS['rows'][f'{variant}|{footing}']['static']
    return p, st


def charge_factory(p, x_ta):
    X = float(p['X'])
    total = w_row.sum() * X
    shells = [(w * X, a * x_ta, b * x_ta) for w, a, b in zip(w_row, shell_edges[:-1], shell_edges[1:])]

    def Q(u):
        u = np.asarray(u, float)
        q = rgk['M3'](p, u)
        for W, a, b in shells:
            q = q + W * vfrac(u, a, b)
        q = q - total * vfrac(u, donor_edges[0] * x_ta, donor_edges[1] * x_ta)
        return q
    return Q


def solve_annulus(Q, x, eta, n0=1500, y0=(1e-3, 1e-4), tol=1e-10):
    u1 = UIN_FRAC * x
    U = X_DON * x
    feats = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 3.5]) * x
    feats = feats[(feats > u1) & (feats < U)]
    mesh = np.unique(np.concatenate([np.linspace(u1, U, n0), feats]))

    def ode(t, y):
        C, Cp = y
        pp = (Q(t) - C) / t**2
        a = np.abs(pp)
        den = np.where(a >= 1.0, np.nan, 1.0 - a)
        return np.vstack([Cp, 2.0 * Cp / t - eta * eta * (Q(t) - C) / den])

    def bc(ya, yb):
        return np.array([ya[0], yb[0]])

    yy = np.zeros((2, mesh.size))
    yy[0] = y0[0]
    yy[1] = y0[1]
    return solve_bvp(ode, bc, mesh, yy, tol=tol, max_nodes=300000)


def derivs(u, coef, um):
    ss = np.asarray(u, float) / um
    C = sum(c * ss**k for k, c in enumerate(coef))
    Cp = sum(k * c * ss**(k - 1) for k, c in enumerate(coef) if k >= 1) / um
    Cpp = sum(k * (k - 1) * c * ss**(k - 2) for k, c in enumerate(coef) if k >= 2) / um**2
    return C, Cp, Cpp


def QofC(u, coef, um, eta):
    C, Cp, Cpp = derivs(u, coef, um)
    B = (2.0 * Cp / u - Cpp) / eta**2
    pp = B / (u * u + np.abs(B))
    return C + u**2 * pp, pp, B, C, Cp


def build_member_poly(um, Cm, Cpm, Cppm, a4, t):
    """degree-7 carrier in s = u/um; conditions C(0)=C'(0)=C''(0)=0, a4 fixed, C(1),C'(1),C''(1) prescribed."""
    D = 7
    A = np.zeros((7, D + 1))
    b = np.zeros(7)
    for k in range(D + 1):
        A[0, k] = 1.0 if k == 0 else 0.0
        A[1, k] = 1.0 if k == 1 else 0.0
        A[2, k] = 2.0 if k == 2 else 0.0
        A[3, k] = 1.0 if k == 4 else 0.0
        A[4, k] = 1.0
        A[5, k] = k
        A[6, k] = k * (k - 1) if k >= 2 else 0.0
    b[:] = [0.0, 0.0, 0.0, a4, Cm, Cpm * um, Cppm * um**2]
    nfix = 7
    return np.linalg.solve(A[:, :nfix], b - A[:, nfix] * t).tolist() + [t]


TOL_ZERO = 1e-12


def find_root(um, Cm, Cpm, Cppm, a4, Qr012, eta):
    def g(t):
        coef = build_member_poly(um, Cm, Cpm, Cppm, a4, t)
        return float(QofC(np.array([UIN_FRAC * um / UM_FRAC]), coef, um, eta)[0][0]) - Qr012
    ts = np.linspace(-ROOT_SCAN_HALF, ROOT_SCAN_HALF, ROOT_SCAN_N)
    gs = np.array([g(t) for t in ts])
    sgn = np.where(np.sign(gs[:-1]) != np.sign(gs[1:]))[0]
    roots = []
    for i in sgn:
        try:
            roots.append(float(brentq(g, ts[i], ts[i + 1], xtol=1e-15, rtol=1e-15, maxiter=600)))
        except Exception:
            pass
    roots = sorted(roots, key=abs)
    return roots, len(sgn)


# ------------------------------------------------------------------ C0 identity (re-checked in this script)
P('=' * 100)
P('QW5_INNER_MATCH  C1-C7, C9, C10  the FULL member 0 -> 3.5 x_ta')
P('=' * 100)
u, eta_s, B_s, Cs_ = sp.symbols('u eta B C', real=True)
Cs = sp.Function('C')
Bexpr = (2 * sp.diff(Cs(u), u) / u - sp.diff(Cs(u), u, 2)) / eta_s**2
for sgn in (+1, -1):
    pp = B_s / (u**2 + sgn * B_s)
    ident = sp.simplify(u**2 * pp / (1 - sgn * pp) - B_s)
    P('C0 literal zero (inversion, |B| = %+d B) : %s' % (sgn, ident))
    assert ident == 0
P('C0 :: the carrier-first inversion holds as a literal zero on both |B| branches (full derivation:'
  ' scripts/qw5im_derive.py -> QW5IM_DERIVE.out).')
P('')

cells = {}
canon_pass = True
scan_rows = {}

for footing in FOOTINGS:
    for variant in VARIANTS:
        key = f'{variant}|{footing}'
        p, st = cell(variant, footing)
        x = float(p['xta'])
        eta = MU_BENCH * float(p['rM'])
        eta_fake = eta
        Q = charge_factory(p, x)
        u1 = UIN_FRAC * x
        um = UM_FRAC * x
        U = X_DON * x
        Cm_st = float(st['T'][0])       # stored A = T(0.8x)
        Cx_st = float(st['T'][1])       # stored B = T(x)

        P('-' * 100)
        P('%s  eta=%.9f  b=eta*x_ta=%.6f  x_ta=%.9f  u_m=0.20 x_ta=%.9f  u1=%.9f  X=%.6f  rM=%.6e'
          % (key, eta, eta * x, x, um, u1, float(p['X']), float(p['rM'])))
        # ---------------- C1 annulus control
        sol = solve_annulus(Q, x, eta)
        c08 = float(sol.sol(0.8 * x)[0])
        cx = float(sol.sol(x)[0])
        cdon = float(sol.sol(U)[0])
        Cmax = float(np.max(sol.y[0]))
        rms = float(np.max(np.abs(sol.rms_residuals)))
        stored = STORED['annulus'][key]
        rel08 = abs(c08 - stored['C_08']) / abs(stored['C_08'])
        relx = abs(cx - stored['C_x']) / abs(stored['C_x'])
        c1 = bool(rel08 <= 1e-6 and relx <= 1e-6 and abs(cdon) <= TOL_DON * max(1.0, Cmax))
        P('C1 annulus control : C(0.8x)=%.9f (stored %.9f, rel %.2e) ; C(x)=%.9f (stored %.9f, rel %.2e) ;'
          ' C(3.5x)=%+.2e (tol %.0e)  => %s'
          % (c08, stored['C_08'], rel08, cx, stored['C_x'], relx, cdon, TOL_DON * max(1.0, Cmax),
             'PASS' if c1 else 'FAIL'))
        P('    solver: residual %.2e (tol %.0e) ; Cmax=%.6f ; stored A=%.6f B=%.6f'
          % (rms, TOL_RES, Cmax, Cm_st, Cx_st))
        if not c1:
            P('C1 FAIL -> lane aborted (the annulus control must pass before any member number is reported)')
            cells[key] = dict(ok=False, C1=False)
            canon_pass = False
            continue

        # ---------------- construction, canonical target q2 = 0
        Qm = float(Q(np.array([um]))[0])
        Cm = float(sol.sol(um)[0])
        Cpm = float(sol.sol(um)[1])
        pm = (Qm - Cm) / um**2
        Bm = um**2 * pm / (1 - abs(pm))
        Cppm = 2.0 * Cpm / um - eta**2 * Bm
        # numerical check of C'' from the annulus solution
        h = 1e-3
        Cppm_num = (float(sol.sol(um + h)[1]) - float(sol.sol(um - h)[1])) / (2 * h)
        Qr012 = float(Q(np.array([u1]))[0])
        rows = {}
        for q2t in Q2_SCAN:
            c4t = -eta**2 * q2t / (4.0 * (1.0 - abs(q2t)))
            a4 = c4t * um**4
            roots, nb = find_root(um, Cm, Cpm, Cppm, a4, Qr012, eta)
            if not roots:
                rows[q2t] = dict(q2_target=q2t, root=None, bracketed=nb, constructible=False)
                P('    class scan q2=%+.4g : NO ROOT in [-%.0e,%.0e] (%d brackets) -> NOT CONSTRUCTIBLE'
                  % (q2t, ROOT_SCAN_HALF, ROOT_SCAN_HALF, nb))
                continue
            t = roots[0]
            coef = build_member_poly(um, Cm, Cpm, Cppm, a4, t)
            ui = np.linspace(1e-6, um, 20001)
            Qi, pi, Bi, Ci, Cpi = QofC(ui, coef, um, eta)
            rhoi = Cpi / (4 * np.pi * ui**2)
            # fitted origin series
            mfit = ui <= 1e-2 * um
            Mfit = np.vstack([ui[mfit]**2, ui[mfit]**3, ui[mfit]**4]).T
            cf = np.linalg.lstsq(Mfit, Qi[mfit], rcond=None)[0]
            cu = [coef[k] / um**k for k in range(8)]
            row = dict(
                q2_target=q2t, root=t, roots=roots, bracketed=nb, constructible=True,
                c=[float(v) for v in cu],
                q2_fit=float(cf[0]), q3_fit=float(cf[1]), q4_fit=float(cf[2]),
                c2=float(cu[2]), c3=float(cu[3]), c4=float(cu[4]),
                C_012=float(np.interp(u1, ui, Ci)), Q_012=float(np.interp(u1, ui, Qi)),
                Q_rec_012=Qr012, Q_um=float(Qi[-1]), Q_rec_um=Qm,
                C_um=float(Ci[-1]), Cp_um=float(Cpi[-1]),
                rho_0=float(rhoi[1]), rho_min_inner=float(rhoi.min()), Cp_min=float(Cpi.min()),
                p_min=float(pi.min()), p_max=float(pi.max()), p_absmax=float(np.max(np.abs(pi))),
                Q_min=float(Qi.min()), Q_monotone=bool(np.all(np.diff(Qi) >= -1e-12)),
            )
            # C2 / C3 on the inner pair (target-relative)
            row['C2_q2'] = bool(abs(row['q2_fit'] - q2t) <= TOL_Q2 and abs(row['p_absmax']) < 1.0 - TOL_ZERO)
            row['C2_c2'] = bool(abs(row['c2']) <= TOL_C2)
            row['C2_c4'] = bool(abs(row['c4'] - c4t) <= TOL_C4 * max(1.0, abs(c4t)))
            row['C2_rho0'] = bool(row['rho_0'] >= 0.0)
            row['C2'] = bool(row['C2_q2'] and row['C2_c2'] and row['C2_c4'] and row['C2_rho0'])
            row['C3_Cp'] = bool(row['Cp_min'] >= -1e-12)
            row['C3_p'] = bool(row['p_absmax'] < 1.0)
            row['C3_Qmono'] = bool(row['Q_monotone'])
            row['C3_matchC'] = bool(abs(row['C_um'] - Cm) <= TOL_MATCH_C * max(1.0, Cmax))
            row['C3_matchCp'] = bool(abs(row['Cp_um'] - Cpm) <= TOL_MATCH_CP * (1.0 + abs(Cpm)))
            row['C3_matchQ'] = bool(abs(row['Q_um'] - Qm) <= TOL_MATCH_Q * max(1.0, Qm))
            row['C3_matchQ012'] = bool(abs(row['Q_012'] - Qr012) <= TOL_MATCH_Q012 * max(1.0, Qr012))
            row['C3'] = bool(row['C3_Cp'] and row['C3_p'] and row['C3_Qmono'] and row['C3_matchC']
                            and row['C3_matchCp'] and row['C3_matchQ'] and row['C3_matchQ012'])
            rows[q2t] = row
            P('    class scan q2=%+.4g : root a7=%+.6f (brackets %d) q2_fit=%+.2e c2=%.1e c4=%+.4e c3=%+.5f'
              % (q2t, t, nb, row['q2_fit'], row['c2'], row['c4'], row['c3']))
            P('        C(0.12)=%.6f Q(0.12)=%.6f (rec %.6f) Q(u_m)=%.6f (rec %.6f) rho(0+)=%.3e Cp_min=%.2e'
              ' max|p|=%.2e Q monotone=%s'
              % (row['C_012'], row['Q_012'], Qr012, row['Q_um'], Qm, row['rho_0'], row['Cp_min'],
                 row['p_absmax'], row['Q_monotone']))
            P('        C2 %s | C3 %s  [q2:%s c2:%s c4:%s rho0:%s | Cp:%s p:%s Qmono:%s matchC:%s matchCp:%s'
              ' matchQ:%s matchQ012:%s]'
              % ('PASS' if row['C2'] else 'FAIL', 'PASS' if row['C3'] else 'FAIL',
                 row['C2_q2'], row['C2_c2'], row['C2_c4'], row['C2_rho0'], row['C3_Cp'], row['C3_p'],
                 row['C3_Qmono'], row['C3_matchC'], row['C3_matchCp'], row['C3_matchQ'], row['C3_matchQ012']))
        scan_rows[key] = {str(q): rows[q] for q in Q2_SCAN}

        # ---------------- the canonical member (q2 = 0) gets the full test suite
        row0 = rows.get(0.0)
        if not row0 or not row0.get('constructible') or not row0['C2'] or not row0['C3']:
            P('CANONICAL MEMBER NOT ADMISSIBLE for %s -> REJECTED' % key)
            cells[key] = dict(ok=False, C1=True, canonical_ok=False, scan=scan_rows[key])
            canon_pass = False
            continue
        coef = build_member_poly(um, Cm, Cpm, Cppm, 0.0, row0['root'])
        # composite dense grid
        ua = np.linspace(um, U, 40001)
        Ca = sol.sol(ua)[0]
        Cpa = sol.sol(ua)[1]
        Qa = Q(ua)
        pa = (Qa - Ca) / ua**2
        rhoa = Cpa / (4 * np.pi * ua**2)
        ui = np.linspace(1e-6, um, 20001)
        Qi, pi, Bi, Ci, Cpi = QofC(ui, coef, um, eta)
        rhoi = Cpi / (4 * np.pi * ui**2)
        uu = np.concatenate([ui, ua[1:]])
        CC = np.concatenate([Ci, Ca[1:]])
        CCp = np.concatenate([Cpi, Cpa[1:]])
        QQ = np.concatenate([Qi, Qa[1:]])
        PP = np.concatenate([pi, pa[1:]])
        RR = np.concatenate([rhoi, rhoa[1:]])
        TT = 1.0 + QQ
        AC = PP / (1 - np.abs(PP)) - TT / uu**2
        rho_maxabs = float(np.max(np.abs(RR))) + 1e-300

        # ---- C4 two-radius test FIRST
        m08 = (uu >= 0.8 * x) & (uu <= x)
        C08 = float(np.interp(0.8 * x, uu, CC))
        Cx = float(np.interp(x, uu, CC))
        ratio = C08 / Cx
        c4_rho = bool(float(np.min(RR[m08])) >= TOL_POS * rho_maxabs)
        c4_mono = bool(Cx >= C08)
        C4 = bool(c4_rho and c4_mono)
        P('C4 two-radius test FIRST : C(0.8x)=%.9f C(x)=%.9f ratio=%.9f (held window [0.512,1] diagnostic: %s)'
          % (C08, Cx, ratio, 'INSIDE' if 0.512 <= ratio <= 1 else 'OUTSIDE'))
        P('    rho on [0.8x, x]: min %+.3e vs floor %.1e ; nondecreasing = %s  => %s'
          % (float(np.min(RR[m08])), TOL_POS * rho_maxabs, c4_mono, 'PASS' if C4 else 'FAIL'))

        # ---- C5 positivity on (0, x]
        mC5 = uu <= x
        rho_min = float(np.min(RR[mC5]))
        C5 = bool(rho_min >= TOL_POS * rho_maxabs)
        P('C5 positivity on (0, x_ta] : rho_min=%+.6e vs floor %.1e (nodes %d) => %s'
          % (rho_min, TOL_POS * rho_maxabs, int(mC5.sum()), 'PASS' if C5 else 'FAIL'))

        # ---- C6 endpoints
        c6_C0 = abs(float(Ci[0])) <= 1e-12
        c6_cdon = abs(cdon) <= TOL_DON * max(1.0, Cmax)
        c6_p = bool(np.max(np.abs(PP)) < 1.0)
        C6 = bool(c6_C0 and c6_cdon and c6_p)
        imax = int(np.argmax(CC))
        P('C6 endpoints : C(0)=%+.2e (tol 1e-12) C(3.5x)=%+.2e (tol %.0e) max|p|=%.4f  => %s'
          % (float(Ci[0]), cdon, TOL_DON * max(1.0, Cmax), float(np.max(np.abs(PP))), 'PASS' if C6 else 'FAIL'))
        P('    C(0.8x)=%.9f C(x)=%.9f C_max=%.9f at %.5f x_ta = %.6f'
          % (C08, Cx, float(CC[imax]), uu[imax] / x, uu[imax]))

        # ---- C7 matched donors
        idx = int(np.argmax(Ca))
        w = Cpa
        neg = np.where((np.arange(ua.size) > idx) & (w < 0))[0]
        x_z = float(ua[neg[0]]) if neg.size else float('nan')
        C7 = bool(abs(cdon) <= TOL_DON * max(1.0, Cmax) and np.isfinite(x_z) and x_z >= x)
        P('C7 matched donors : |C(3.5x)|=%+.2e ; first zero x_z of C_u after the max = %.6f (%.6f x_ta, need >= x_ta)'
          '  => %s' % (abs(cdon), x_z, x_z / x if np.isfinite(x_z) else float('nan'), 'PASS' if C7 else 'FAIL'))
        P('    full support: rho_min on (0,x_ta] = %+.6e ; rho_min on (x_z,3.5x_ta] (the record debit) = %+.6e'
          % (rho_min, float(np.min(RR[uu > x])) if np.any(uu > x) else float('nan')))

        # ---- C9 held audit
        mC9 = uu <= x
        frac = float(np.mean(np.abs(AC[mC9]) / A0[footing] > 1e-6))
        mAnn = (uu >= 0.12 * x) & (uu <= x)
        ac_med = float(np.median(np.abs(AC[mAnn])))
        ac_max = float(np.max(np.abs(AC[mAnn])))
        C9 = bool(frac == 1.0 and ac_max > 1e-6 * A0[footing])
        P('C9 held audit : fraction |a_c|/a0 > 1e-6 on (0,x_ta] = %.4f ; on [0.12x,x_ta] median %.4e max %.4e'
          ' ; non-held = %s' % (frac, ac_med, ac_max, 'YES' if C9 else 'NO'))
        i08 = int(np.argmin(abs(uu - 0.8 * x)))
        ix = int(np.argmin(abs(uu - x)))
        f08 = float(-AC[i08] / (TT[i08] / uu[i08]**2))
        fx = float(-AC[ix] / (TT[ix] / uu[ix]**2))
        fdon = float(-AC[-1] / (TT[-1] / uu[-1]**2))
        P('    f = -a_c/g : f(0.8x)=%.6f f(x)=%.6f f(3.5x)=%.6f ; |a_c|/a0 at 1e-6 u = %.3e (the origin'
          ' divergence of T/u^2 is reported as such)' % (f08, fx, fdon, float(abs(AC[0]) / A0[footing])))

        # ---- C10 certificate premises at the outer node (diagnostic)
        q096 = float(Q(np.array([0.96 * x]))[0])
        Tx = 1.0 + float(Q(np.array([x]))[0])
        px = float((Q(np.array([x]))[0] - Cx) / x**2)
        CertC = Cx
        prem = dict(q_le_120=bool(q096 <= 120), T_ge_119=bool(Tx >= 119),
                    gap_le_1p04=bool(Tx - 1.0 - q096 <= 1.04), x_ge_112=bool(x >= 112),
                    b_ge_200=bool(eta * x >= 200), p_abs_lt_1=bool(abs(px) < 1.0),
                    rho_final4=bool(float(np.min(RR[(uu >= 0.96 * x) & (uu <= x)])) >= TOL_POS * rho_maxabs),
                    C_inner_face_ge0=bool(Cx >= 0.0))
        f_cert = float(1.0 - (Tx - 1.0 - CertC) / (Tx * (1.0 - abs(px))))
        # z = (q - C)/u with u = 1-s (s inward from R): at s=0, z(0)=q-C(x); z'(0) = -d/dt(q-C)|_{R}
        D0 = q096 - CertC
        Cpa_x = float(sol.sol(x)[1])
        Qpa_x = float((Q(np.array([x + 1e-3]))[0] - Q(np.array([x - 1e-3]))[0]) / 2e-3)
        Dz0 = -(Qpa_x - Cpa_x)   # s-derivative at s=0
        z0 = D0
        P('C10 certificate (diagnostic) : q=Q(0.96x)=%.6f T(x)=%.9f T-1-q=%.6f x_ta=%.6f b=%.6f |p(x)|=%.3e'
          % (q096, Tx, Tx - 1.0 - q096, x, eta * x, abs(px)))
        P('    rho on [0.96x,x] min %+.3e ; premises %s'
          % (float(np.min(RR[(uu >= 0.96 * x) & (uu <= x)])),
             ' '.join('%s=%s' % kv for kv in prem.items())))
        P('    z(0)=q-C(x)=%+.6f ; z\'(0)=%+.6f ; THEORY.md z\'(0)>=z(0)>0 premise: %s'
          % (z0, Dz0, 'HOLDS' if (Dz0 >= z0 and z0 > 0) else 'NOT MET'
             + (' (C(x) >= q, the record\'s immediate branch applies)' if CertC >= q096 else '')))
        P('    certificate algebra f = 1-(T-1-C)/(T(1-|p|)) = %.9f vs measured f(x)=%.9f (dev %.2e)'
          % (f_cert, fx, abs(f_cert - fx)))

        # ---- join diagnostics
        jlC, jlCp, jlCpp = derivs(np.array([um]), coef, um)
        Qum_in = float(QofC(np.array([um]), coef, um, eta)[0][0])
        Qp_in = float((Qum_in - QofC(np.array([um - 1e-6]), coef, um, eta)[0][0]) / 1e-6)
        Qp_rec = float((Q(np.array([um + 1e-3]))[0] - Q(np.array([um - 1e-3]))[0]) / 2e-3)
        # analytic ODE residual of the inner piece at 200 nodes
        ur = np.linspace(0.05 * um, 0.999 * um, 200)
        Cr, Cpr, Cppr = derivs(ur, coef, um)
        Qr, pr, Br, Cr2, Cpr2 = QofC(ur, coef, um, eta)
        res = Cppr - 2.0 * Cpr / ur + eta**2 * (Qr - Cr2) / (1 - np.abs(pr))
        P('    join: C(u_m) %.9f vs %.9f ; C\'(u_m) %.9f vs %.9f ; C\'\'(u_m) %.9f (annulus %.9f, numeric %.9f)'
          % (float(jlC[0]), Cm, float(jlCp[0]), Cpm, float(jlCpp[0]), Cppm, Cppm_num))
        P('    join Q(u_m) %.9f vs %.9f ; Q\'_in(u_m)=%.6f Q\'_rec(u_m)=%.6f (jump %.3f%%, a charge-density'
          ' jump at the record shell edge) ; inner ODE residual max %.2e'
          % (Qum_in, Qm, Qp_in, Qp_rec, 100.0 * abs(Qp_in - Qp_rec) / max(1e-30, abs(Qp_rec)),
             float(np.max(np.abs(res)))))

        # ---- routing
        full_pass = bool(C4 and C5 and C6 and C7 and C9)
        canon_pass &= full_pass
        cells[key] = dict(
            ok=True, C1=True, variant=variant, footing=footing, a0=A0[footing], eta=float(eta), x_ta=float(x),
            b=float(eta * x), u_m=float(um), u1=float(u1), X=float(p['X']), rM=float(p['rM']),
            root=row0['root'], c=[float(v) for v in (np.array(coef) / um**np.arange(8))],
            q2_fit=row0['q2_fit'], c2=row0['c2'], c3=row0['c3'], c4=row0['c4'],
            C_08=float(C08), C_x=float(Cx), ratio=float(ratio), C_max=float(Cmax),
            C_max_at_x=float(uu[imax] / x), C_don=float(cdon), x_z=float(x_z), x_z_over_x=float(x_z / x),
            rho_min_x=float(rho_min), rho_min_08_x=float(np.min(RR[m08])), rho_0=row0['rho_0'],
            p_min=float(np.min(PP)), p_max=float(np.max(PP)), p_absmax=float(np.max(np.abs(PP))),
            Q_min=float(np.min(QQ)), Q_um=float(Qm), Q_012=float(Qr012),
            frac_nonheld=float(frac), ac_med=float(ac_med), ac_max=float(ac_max),
            f_08=float(f08), f_x=float(fx), f_don=float(fdon),
            cert=dict(q096=q096, T_x=Tx, T_1_q=Tx - 1.0 - q096, p_x=px, f_cert=float(f_cert),
                      premises=prem, z0=float(z0), Dz0=float(Dz0)),
            join=dict(Qp_in=float(Qp_in), Qp_rec=float(Qp_rec), Cpp=float(jlCpp[0]), Cpp_ann=float(Cppm),
                      Cpp_num=float(Cppm_num), ode_res=float(np.max(np.abs(res)))),
            C4=bool(C4), C5=bool(C5), C6=bool(C6), C7=bool(C7), C9=bool(C9),
            full_pass=full_pass, canonical_ok=True,
            rho_min_field=float(np.min(RR)), rho_min_debit=float(np.min(RR[uu > x])) if np.any(uu > x) else None,
            Q_profile=[[float(v * x), float(QofC(np.array([v * x]), coef, um, eta)[0][0]),
                        float(QofC(np.array([v * x]), coef, um, eta)[3][0])]
                       for v in (1e-3, 0.02, 0.05, 0.08, 0.10, 0.12, 0.16, 0.20)],
            join_Q=float(Qum_in),
            scan={str(q): {k: v for k, v in rows[q].items() if k != 'roots'} for q in Q2_SCAN},
        )
        P('MEMBER %s : C4 %s C5 %s C6 %s C7 %s C9 %s => %s'
          % (key, 'P' if C4 else 'F', 'P' if C5 else 'F', 'P' if C6 else 'F', 'P' if C7 else 'F',
             'P' if C9 else 'F', 'PASS' if full_pass else 'REJECTED'))
        P('')

# ------------------------------------------------------------------ robustness
P('=' * 100)
P('robustness: the annulus solve on canonical c at four meshes / initial guesses')
rob = []
Qc = charge_factory(cell('c', 'canonical')[0], float(cell('c', 'canonical')[0]['xta']))
xc = float(cell('c', 'canonical')[0]['xta'])
etac = MU_BENCH * float(cell('c', 'canonical')[0]['rM'])
for n0, y0g in [(600, (1e-4, 1e-6)), (1500, (1e-3, 1e-4)), (3000, (1.0, 1e-3)), (5000, (1e-2, 1.0))]:
    s = solve_annulus(Qc, xc, etac, n0=n0, y0=y0g)
    rob.append(dict(n0=n0, y0=list(y0g), C08=float(s.sol(0.8 * xc)[0]), Cx=float(s.sol(xc)[0]),
                    resid=float(np.max(np.abs(s.rms_residuals))), nodes=int(s.x.size)))
    P('    n0=%-5d y0=%-16s C(0.8x)=%.9f C(x)=%.9f resid=%.2e nodes=%d'
      % (n0, str(y0g), rob[-1]['C08'], rob[-1]['Cx'], rob[-1]['resid'], rob[-1]['nodes']))
P('    spread of C(0.8x): %.2e ; spread of C(x): %.2e'
  % (max(abs(r['C08'] - rob[0]['C08']) for r in rob), max(abs(r['Cx'] - rob[0]['Cx']) for r in rob)))

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss / (1024.0 * 1024.0) if sys.platform == 'darwin' else rss / 1024.0
P('')
P('=' * 100)
P('CANONICAL FULL MEMBER :: %s' % ('PASS on all six cells' if canon_pass else 'FAILS on at least one cell'))
P('class scan (q2 <= 0, frozen degree-7 carrier-first family at u_m = 0.20 x_ta):')
for key, sc in scan_rows.items():
    ok = [q for q, r in sc.items() if r.get('constructible') and r.get('C2') and r.get('C3')]
    bad = [q for q, r in sc.items() if not (r.get('constructible') and r.get('C2') and r.get('C3'))]
    P('    %-12s admissible targets: %s ; excluded: %s' % (key, ok, bad))
P('run %.2f s ; peak RSS %.2f MB' % (time.time() - T0, rss_mb))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

out = dict(lane='QW5_INNER_MATCH', wave='2026-12-12',
           constants=dict(mu_per_Mpc=198.0, log10_Mb=LOG10_MB, z=Z, a0=A0, uin_frac=UIN_FRAC, um_frac=UM_FRAC,
                          donor_outer=X_DON, tol_pos=TOL_POS, tol_donor=TOL_DON, tol_q2=TOL_Q2,
                          tol_c2=TOL_C2, tol_c4=TOL_C4, q2_scan=Q2_SCAN, root_scan_half=ROOT_SCAN_HALF,
                          root_scan_n=ROOT_SCAN_N),
           cells=cells, canonical_pass=bool(canon_pass), scan=scan_rows, robustness=rob,
           seconds=round(time.time() - T0, 2), peak_rss_MB=round(rss_mb, 2))
(LANE / 'QW5_INNER_MATCH_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
(LANE / 'QW5IM_SOLVE.out').write_text('\n'.join(LOG) + '\n')
P('written QW5_INNER_MATCH_results.json and QW5IM_SOLVE.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
