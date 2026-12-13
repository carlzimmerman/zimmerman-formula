#!/usr/bin/env python3
"""QW5_CARRIER_NONHELD A1-A5, A7 - the two named sub-families, solved and tested.

(F-origin) origin-regular non-held solutions of
    C'' - 2C'/u = -eta^2 (Q-C)/(1-|p|),  p = (Q-C)/u^2,  |p| < 1,
with Q the record's fitted enclosed clock charge (RGK1 adopted layout M3 + the record's compensated shell
table for the 10.75 mass bin - the record's matched debit), C(0)=C'(0)=0, C of class C^2.
(F-annulus) the unique stationary point of F[C,Q] on [u1,u2] = [0.12 x_ta, 3.5 x_ta] with C(u1)=C(u2)=0.

Frozen tests, in the frozen order, per cell and per footing (canonical a0 = 9.3603e-11, alt = 1.1312e-10):
A1 the origin lemma; A2 the two-radius nondecreasing-carrier test FIRST; A3 positivity; A4 endpoints;
A5 matched donors; A7 the held-equation audit.  A6 (the six W1 CENTRAL rows) is scripts/qw5nh_score.py.

No parameter is fitted.  Reads (read-only): astra_63_push/compensated_results.json, compensated.json,
closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/{rgk1_layout_eval.py,rgk1_layout.npz}.
Writes: QW5_CARRIER_NONHELD_results.json, QW5NH_SOLVE.out.

Run: python3 -B scripts/qw5nh_solve.py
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
from scipy.integrate import solve_ivp, solve_bvp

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
MPC = 3.0856775814913673e22
MU_BENCH = 198.0 / MPC                 # MKV1 conditional constant-stiffness benchmark
VARIANTS = ['c', 'm', 'p']
FOOTINGS = ['canonical', 'alt']
LOG10_MB, Z = 10.75, 0.3
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X_DON = 3.5
EDGES = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 4.00])
TOL_POS = -1e-15
TOL_DON = 1e-9
TOL_RES = 1e-6
UIN_FRAC = 0.12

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


# ------------------------------------------------------------------ A1 the origin lemma
P('=' * 100)
P('QW5_CARRIER_NONHELD  A1 the origin lemma (F-origin)')
P('=' * 100)
P('The record charge has Q = Mph(u) = sqrt(1/4+u^2)-1/2 = u^2 - u^4 + 2u^6 - 5u^8 + ... so q2 = 1 exactly.')
P('With C = c2 u^2 + c3 u^3 + c4 u^4 + ... and p = (Q-C)/u^2, the equation')
P('    C\'\' - 2 C\'/u = -eta^2 (Q-C)/(1-|p|)')
u, eta = sp.symbols('u eta', positive=True)
q2, q3, q4 = sp.symbols('q2 q3 q4')
c2, c3, c4 = sp.symbols('c2 c3 c4')
Qser = q2*u**2 + q3*u**3 + q4*u**4
Cser = c2*u**2 + c3*u**3 + c4*u**4
eq = sp.simplify(sp.diff(Cser, u, 2) - 2*sp.diff(Cser, u)/u + eta**2*(Qser - Cser)/(1 - (Qser - Cser)/u**2))
pol = sp.Poly(sp.series(eq, u, 0, 3).removeO(), u)
e0 = sp.simplify(pol.coeff_monomial(1))
P('order u^0 coefficient                    :', e0, '  => c2 = 0 (|p| < 1 needs c2 = 0; c2 < 0 gives |p| > 1)')
c2v = 0
e1 = sp.simplify(pol.coeff_monomial(u).subs(c2, c2v))
P('order u^1 coefficient                    :', e1, '  => c3 = q3')
c3v = q3
e2 = sp.simplify(pol.coeff_monomial(u**2).subs({c2: c2v, c3: c3v}))
P('order u^2 coefficient                    :', e2)
c4sol = sp.simplify(sp.solve(sp.Eq(e2, 0), c4)[0])
P('    c4 =', c4sol, '   (for 0 < q2 < 1: c4 = -eta^2 q2/(4(1-q2)) < 0)')
P('    literal check with q2 = 4/5, q3 = 0 :', sp.simplify(c4sol.subs({q2: sp.Rational(4, 5), q3: 0})))
P('    so for every 0 < q2 < 1 the carrier density rho = C_u/(4 pi u^2) = c4 u/pi + O(u^2) is NEGATIVE')
P('    in a neighbourhood of the origin, for every eta > 0 and every q3.')
P('For q2 = 1 (the record cusp) 1-p = -(q4-c4)u^2 + O(u^3), so the right-hand side of the equation tends to')
sing = sp.simplify(sp.limit((q2*u**2 + q4*u**4 - c4*u**4)/(1 - (q2*u**2 + q4*u**4 - c4*u**4)/u**2).subs(q2, 1), u, 0, '+'))
P('    eta^2 * lim (Q-C)/(1-p) =', sing, '   (finite, nonzero) while C\'\'-2C\'/u -> 0: no C^2 solution.')
P('    the order u^0 balance is 0 = eta^2/(q4-c4), impossible for every finite c4 => no regular member at all.')
P('A1 VERDICT: (F-origin) is EMPTY for the record charge. q2 = 1 admits no C^2 solution; every softened')
P('    cusp 0 < q2 < 1 has rho < 0 near the origin.  Positivity on (0, x_ta] fails for every member.')
P('')
# numeric witness of the first step: start C=C'=0 at u0 and show the first density is negative
P('numeric witness of the q2 = 1 obstruction (canonical c node, benchmark eta; C(0)=C\'(0)=0 start at u0):')
P('    at a start u0 with C = C\' = 0 the right-hand side -eta^2 (Q-C)/(1-|p|) is finite (-eta^2), while')
P('    C\'\'-2C\'/u = 0 at that point: the order u^0 balance 0 = eta^2/(q4-c4) has no solution.  Printed:')
p_c, st_c = cell('c', 'canonical')
eta_c = MU_BENCH * float(p_c['rM'])
Q_c = charge_factory(p_c, float(p_c['xta']))
for u0 in (1e-4, 1e-3, 1e-2):
    Qv = float(Q_c(u0)); pp = Qv/u0**2
    den = 1.0 - abs(pp)
    rhs = -eta_c**2*(Qv - 0.0)/den if den > 0 else float('nan')
    P('    u0=%.0e  p = %.9f  1-|p| = %.3e  RHS = %.6f   C\'\'-2C\'/u at C=0 : 0.000000' % (u0, pp, den, rhs))
P('    for a softened cusp 0 < q2 < 1 the same balance gives c4 = -eta^2 q2/(4(1-q2)) < 0 (canonical eta):')
for q2v in (0.2, 0.5, 0.8):
    P('      q2=%.1f -> c4 = %.6f  => rho = c4 u/pi + O(u^2) < 0 near the origin' %
      (q2v, -eta_c**2*q2v/(4*(1 - q2v))))
P('')

# ------------------------------------------------------------------ A2-A5, A7 the annulus member
P('=' * 100)
P('QW5_CARRIER_NONHELD  A2-A5, A7 the record-annulus member (F-annulus), six cells, footings separate')
P('=' * 100)


def solve_annulus(variant, footing, n0=1500, y0=(1e-3, 1e-4), tol=1e-10):
    p, st = cell(variant, footing)
    x = float(p['xta'])
    U = X_DON * x
    eta = MU_BENCH * float(p['rM'])
    Q = charge_factory(p, x)
    u1 = UIN_FRAC * x
    feats = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 3.5, 4.0]) * x
    feats = feats[(feats > u1) & (feats < U)]
    mesh = np.unique(np.concatenate([np.linspace(u1, U, n0), feats]))

    def ode(t, y):
        C, Cp = y
        pp = (Q(t) - C)/t**2
        a = np.abs(pp)
        den = np.where(a >= 1.0, np.nan, 1.0 - a)
        return np.vstack([Cp, 2.0*Cp/t - eta*eta*(Q(t) - C)/den])

    def bc(ya, yb):
        return np.array([ya[0], yb[0]])

    yy = np.zeros((2, mesh.size))
    yy[0] = y0[0]
    yy[1] = y0[1]
    sol = solve_bvp(ode, bc, mesh, yy, tol=tol, max_nodes=200000)
    return sol, x, U, eta, Q, u1, p, st


cells = {}
ann_pass = True
for footing in FOOTINGS:
    for variant in VARIANTS:
        key = f'{variant}|{footing}'
        sol, x, U, eta, Q, u1, p, st = solve_annulus(variant, footing)
        if (not sol.success) or np.max(np.abs(sol.rms_residuals)) > TOL_RES * np.max(np.abs(sol.y[0])):
            cells[key] = dict(ok=False, message=sol.message, eta=float(eta), x=float(x))
            P(f'{key:12s} NO MEMBER (solver): {sol.message}')
            ann_pass = False
            continue
        uu = np.linspace(u1, U, 20001)
        C = sol.sol(uu)[0]
        Cp = sol.sol(uu)[1]
        pp = (Q(uu) - C)/uu**2
        w = Cp/uu**2
        rho = w/(4*np.pi)
        T = 1.0 + Q(uu)
        ac = pp/(1 - np.abs(pp)) - T/uu**2
        m = (uu > u1) & (uu <= x)
        idx = int(np.argmax(C))
        neg = np.where((np.arange(uu.size) > idx) & (w < 0))[0]
        x_z = float(uu[neg[0]]) if neg.size else float('nan')
        Cf = lambda t: float(sol.sol(t)[0])
        shells = np.diff([Cf(min(e, X_DON)*x) for e in EDGES])   # the annulus ends at 3.5 x_ta (C=0 there)
        rho_max = float(np.max(np.abs(rho[m]))) + 1e-300
        m08 = (uu >= 0.8*x) & (uu <= x)
        i08 = int(np.argmin(np.abs(uu - 0.8*x)))
        ix = int(np.argmin(np.abs(uu - x)))
        q096 = float(Q(np.array([0.96*x]))[0])
        p08 = float(pp[i08]); px = float(pp[ix])
        T08v = float(T[i08]); Txv = float(T[ix])
        # THEORY.md's certificate at the outer node (diagnostic only)
        cert = dict(q096=q096, T_x=Txv, T_1_q=Txv - 1.0 - q096, p_x=px,
                    T_1_C=Txv - 1.0 - Cf(x),
                    f_cert=float(1.0 - (Txv - 1.0 - Cf(x))/(Txv*(1.0 - abs(px)))),
                    premises=dict(q_le_120=bool(q096 <= 120), T_ge_119=bool(Txv >= 119),
                                  gap_le_1p04=bool(Txv - 1.0 - q096 <= 1.04), x_ge_112=bool(x >= 112),
                                  b_ge_200=bool(eta*x >= 200), p_abs_lt_1=bool(abs(px) < 1.0)))

        def f_at(i):
            return float(-ac[i]/(T[i]/uu[i]**2))

        row = dict(
            ok=True, variant=variant, footing=footing, a0=A0[footing], eta=float(eta), x_ta=float(x),
            x_don=float(U), u1=float(u1), rM=float(p['rM']), X=float(p['X']),
            b_eta_x=float(eta*x), max_rms_resid=float(np.max(np.abs(sol.rms_residuals))),
            C_u1=Cf(u1), C_08=Cf(0.8*x), C_x=Cf(x), C_don=Cf(U), C_max=float(C.max()),
            argmax_over_x=float(uu[idx]/x), C_min=float(C.min()),
            ratio_08_x=float(Cf(0.8*x)/Cf(x)),
            rho_min_x=float(rho[m].min()), rho_max_x=float(np.max(rho[m])),
            rho_min_08_x=float(rho[m08].min()),
            rho_min_field=float(rho.min()),
            p_min=float(pp.min()), p_max=float(pp.max()), p_absmax=float(np.max(np.abs(pp))),
            ac_min_abs=float(np.min(np.abs(ac[m]))), ac_med_abs=float(np.median(np.abs(ac[m]))),
            ac_max_abs=float(np.max(np.abs(ac[m]))),
            frac_nonheld=float(np.mean(np.abs(ac[m])/A0[footing] > 1e-6)),
            f_08=float(f_at(i08)),
            f_x=float(f_at(int(np.argmin(np.abs(uu - x))))),
            f_don=float(f_at(uu.size - 1)),
            stored_A=float(st['T'][0]), stored_B=float(st['T'][1]),
            T_08=float(1 + Q(np.array([0.8*x]))[0]), T_x=float(1 + Q(np.array([x]))[0]),
            x_z=float(x_z), x_z_over_x=float(x_z/x) if np.isfinite(x_z) else None,
            shells=[float(s) for s in shells], inside_012=Cf(u1), p_08=p08, p_x=px, cert=cert,
        )
        # ---- flags, thresholds printed separately
        row['A2_rho_nonneg'] = bool(row['rho_min_x'] >= TOL_POS)
        row['A2_nondecreasing'] = bool(row['C_x'] >= row['C_08'])
        row['A2'] = bool(row['A2_rho_nonneg'] and row['A2_nondecreasing'])
        row['A3_positivity'] = bool(row['rho_min_x'] >= TOL_POS*rho_max)   # frozen: -1e-15 * max|rho|
        row['A4_endpoints'] = bool(abs(row['C_u1']) <= TOL_DON*max(1.0, row['C_max']) and
                                   abs(row['C_don']) <= TOL_DON*max(1.0, row['C_max']) and
                                   row['p_absmax'] < 1.0)
        row['A5_matched'] = bool(abs(row['C_don']) <= TOL_DON*max(1.0, row['C_max']) and
                                 np.isfinite(row['x_z']) and row['x_z'] >= row['x_ta'])
        row['A7_nonheld'] = bool(row['frac_nonheld'] == 1.0 and row['ac_max_abs'] > 1e-6*A0[footing])
        row['pass'] = bool(row['A2'] and row['A3_positivity'] and row['A4_endpoints'] and row['A5_matched'] and row['A7_nonheld'])
        ann_pass &= row['pass']
        cells[key] = row
        P(f"{key:12s} eta={eta:.6f} b={row['b_eta_x']:.2f}  C(0.8x)={row['C_08']:+.6f} C(x)={row['C_x']:+.6f} "
          f"ratio={row['ratio_08_x']:.4f}  Cmax={row['C_max']:.4f} at {row['argmax_over_x']:.3f}x  "
          f"C(3.5x)={row['C_don']:+.2e}")
        P(f"             rho_min(u1,x]={row['rho_min_x']:+.3e} (floor {TOL_POS:.0e})  rho_min_field={row['rho_min_field']:+.3e}  "
          f"x_z={row['x_z']:.3f} ({row['x_z_over_x'] if row['x_z_over_x'] is not None else float('nan'):.3f}x)  p in [{row['p_min']:+.5f},{row['p_max']:+.5f}]")
        P("             certificate(node x): q096=%.6f T-1-q=%.6f |p(x)|=%.2e f_cert=%.6f (measured f_x=%.5f) premises %s"
          % (cert['q096'], cert['T_1_q'], abs(cert['p_x']), cert['f_cert'], row['f_x'],
             ' '.join('%s=%s' % kv for kv in cert['premises'].items())))
        P(f"             |a_c|/a0 med={row['ac_med_abs']:.3e} max={row['ac_max_abs']:.3e}  f(0.8x)={row['f_08']:.5f} "
          f"f(x)={row['f_x']:.5f} f(3.5x)={row['f_don']:.5f}  A2={'PASS' if row['A2'] else 'FAIL'} A3={'PASS' if row['A3_positivity'] else 'FAIL'} "
          f"A4={'PASS' if row['A4_endpoints'] else 'FAIL'} A5={'PASS' if row['A5_matched'] else 'FAIL'} "
          f"A7={'NON-HELD' if row['A7_nonheld'] else 'HELD/FAIL'} => {'PASS' if row['pass'] else 'REJECTED'}")
P('')
P('A2 (two-radius nondecreasing-carrier test, applied FIRST): the ratio C(0.8x)/C(x) is printed above;')
P('    the held window [64/125, 1] is a consequence of the held (E6) monotonicity and is NOT a non-held criterion.')
for k, r in cells.items():
    if r.get('ok'):
        P("    %-12s ratio %.6f ; held window [0.512, 1] diagnostic -> %s ; nondecreasing -> %s"
          % (k, r['ratio_08_x'], 'INSIDE' if 0.512 <= r['ratio_08_x'] <= 1 else 'OUTSIDE',
             'PASS' if r['A2_nondecreasing'] else 'FAIL'))
P('')

# robustness: mesh / initial-guess independence on one cell
P('robustness (canonical c): four meshes and initial guesses')
rob = []
for n0, y0g in [(600, (1e-4, 1e-6)), (1500, (1e-3, 1e-4)), (3000, (1.0, 1e-3)), (5000, (1e-2, 1.0))]:
    sol, x, U, eta, Q, u1, p, st = solve_annulus('c', 'canonical', n0=n0, y0=y0g)
    rob.append(dict(n0=n0, y0=list(y0g), C08=float(sol.sol(0.8*x)[0]), Cx=float(sol.sol(x)[0]),
                    Cmax=float(np.max(sol.y[0])), resid=float(np.max(np.abs(sol.rms_residuals))),
                    nodes=int(sol.x.size)))
    P('    n0=%-5d y0=%-16s C(0.8x)=%.6f C(x)=%.6f Cmax=%.6f resid=%.2e nodes=%d'
      % (n0, str(y0g), rob[-1]['C08'], rob[-1]['Cx'], rob[-1]['Cmax'], rob[-1]['resid'], rob[-1]['nodes']))
spread = max(abs(r['C08'] - rob[0]['C08']) for r in rob)
P('    max spread of C(0.8x) over the four runs: %.3e' % spread)

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
rss_mb = rss/(1024.0*1024.0) if sys.platform == 'darwin' else rss/1024.0
P('')
P('=' * 100)
P('A1 :: (F-origin) EMPTY (proof above)  ;  A2-A5+A7 on (F-annulus) :: %s' %
  ('PASS on all six cells' if ann_pass else 'FAILS on at least one cell'))
P('run %.2f s ; peak RSS %.2f MB' % (time.time() - T0, rss_mb))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

out = dict(lane='QW5_CARRIER_NONHELD', wave='2026-12-12',
           constants=dict(mu_per_Mpc=198.0, donor_outer=X_DON, log10_Mb=LOG10_MB, z=Z,
                          a0=A0, tol_pos=TOL_POS, tol_donor=TOL_DON, uin_frac=UIN_FRAC,
                          q2_record=1, c2_origin=0),
           A1=dict(verdict='F-origin EMPTY', q2=1, c2=0,
                   c4_softened='-eta^2 q2/(4(1-q2)) < 0 for 0<q2<1',
                   reason='q2=1: order u^0 balance 0 = eta^2/(q4-c4) has no finite solution'),
           annulus=cells, annulus_pass=bool(ann_pass), robustness=rob,
           seconds=round(time.time() - T0, 2), peak_rss_MB=round(rss_mb, 2))
(LANE / 'QW5_CARRIER_NONHELD_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
(LANE / 'QW5NH_SOLVE.out').write_text('\n'.join(LOG) + '\n')
P('written QW5_CARRIER_NONHELD_results.json and QW5NH_SOLVE.out')
