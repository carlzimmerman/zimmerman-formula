#!/usr/bin/env python3
"""QW5_INNER_MATCH C8 - the six W1 CENTRAL controls, both footings separately, on the FULL member.

The projection is the record's own: astra_63_push/population.py and response.py are run UNCHANGED into a
scratch directory outside the repository (argument 1), and nothing here re-implements the surveys.  This
script (a) validates the rebuilt machinery against the committed numbers; (b) reproduces the six ONE_SHOT.md
compensated scores from the record's own table by mass row; (b2) verifies that the FULL member's charge at
the record's shell edges equals the record's fitted charge, i.e. that the member's per-body charge
perturbation BY MASS ROW is exactly the record's compensated table (the construction C3 preserves Q at
0.12 x_ta, 0.20 x_ta and above, so the increment vector must match); (c) scores the member's own per-body
apparent-mass perturbation (delta T = delta Q, the non-held forward law T = 1+Q) through the committed
machinery; (d) reports the uniform-projection diagnostic (NOT the member's prediction), as the
QW5_CARRIER_NONHELD D4 convention.

A row PASSES iff chi2_48 with p >= 0.01 (chi2 <= 73.68263852) and all five group |z| <= 2, on that footing
alone.

Run: python3 -B scripts/qw5im_score.py [scratch_dir]      (needs numpy, scipy; no network)
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import runpy
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import chi2 as CHI2

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
SCRATCH = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('/tmp') / 'qw5im_score'
PY = sys.executable
KEYS = ['c|canonical', 'c|alt', 'm|canonical', 'm|alt', 'p|canonical', 'p|alt']
GROUPS = ['G100', 'G200', 'G300', 'G1M', 'G3M']
C2MAX = float(CHI2.isf(0.01, 48))
RESROW = json.loads((REPO / 'astra_63_push' / 'compensated_results.json').read_text())['rows']
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
SHELLS = json.loads((REPO / 'astra_63_push' / 'shells.json').read_text())
VAR = json.loads((REPO / 'astra_63_push' / 'variants.json').read_text())
ONE_SHOT = {'c|canonical': 70.591, 'c|alt': 68.409, 'm|canonical': 72.352, 'm|alt': 71.853,
            'p|canonical': 72.916, 'p|alt': 68.451}
SOL = json.loads((LANE / 'QW5_INNER_MATCH_results.json').read_text())
RGK = runpy.run_path(str(REPO / 'closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py'))
NODES = dict(np.load(REPO / 'closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz'))
MPC = 3.0856775814913673e22
MU_BENCH = 198.0 / MPC

P('=' * 100)
P('QW5_INNER_MATCH  C8 the six W1 CENTRAL controls (FULL member, both footings separately)')
P('=' * 100)
P('scratch (outside the repository):', '<scratch>/' + SCRATCH.name)
NPZF = SCRATCH / 'responses.npz'
SCRATCH.mkdir(parents=True, exist_ok=True)
for f in ('pop.npz', 'responses.npz'):
    (SCRATCH / f).unlink(missing_ok=True)   # the committed scripts write with mode 'xb'
P('rebuilding the record machinery UNCHANGED: astra_63_push/population.py then response.py')
r1 = subprocess.run([PY, '-B', str(REPO / 'astra_63_push' / 'population.py'), str(SCRATCH / 'pop.npz')],
                    capture_output=True, text=True)
P('    population.py exit %d' % r1.returncode)
r2 = subprocess.run([PY, '-B', str(REPO / 'astra_63_push' / 'response.py'), str(NPZF)],
                    capture_output=True, text=True)
P('    response.py exit %d (its own control: every printed delta < 1e-6)' % r2.returncode)
if r2.returncode != 0:
    P((r2.stdout + r2.stderr)[-2000:])
    raise SystemExit('record machinery did not rebuild')

d = dict(np.load(NPZF))
DATA, COV, IDX = d['data'], d['cov'], d['idx']
W_ALL = np.linalg.cholesky(COV[np.ix_(IDX, IDX)])
W_GRP = {g: np.linalg.cholesky(COV[np.ix_(d[g], d[g])]) for g in GROUPS}
cuts = np.array(COMP['log10_Mb_edges'])
wtab = np.array(COMP['tenths_of_XMb'], float) / 10.0
donor = 11 + list(d['donors']).index(3.5)


def grade(model):
    r = np.linalg.solve(W_ALL, (DATA - model)[IDX])
    c = float(r @ r)
    z = {}
    for g in GROUPS:
        a = np.linalg.solve(W_GRP[g], model[d[g]])
        b = np.linalg.solve(W_GRP[g], (DATA - model)[d[g]])
        z[g] = float(a @ b / np.linalg.norm(a))
    return dict(chi2=c, p=float(CHI2.sf(c, 48)), z=z,
                passed=bool(CHI2.sf(c, 48) >= 0.01 and max(abs(v) for v in z.values()) <= 2.0))


def model_of(key, w):
    cols = d[key + 'cols']
    return d[key + 'base'] + np.einsum('brj,bj->r', cols[:, :, :w.shape[1]], w)


# ------------------------------------------------------------------ (a) machinery control
P('')
P('(a) machinery control: rebuilt base chi2 vs variants.json (rel <= 1e-6) and the shells.json table')
ok_a = True
for key in KEYS:
    g = grade(d[key + 'base'])
    exp = VAR[key]['base']['chi2']
    dz = max(abs(g['z'][k] - VAR[key]['base']['group_z'][k]) for k in GROUPS)
    rel = abs(g['chi2'] - exp) / abs(exp)
    ok_a &= (rel <= 1e-6 and dz <= 1e-6)
    P('    base %-12s chi2 %.8f vs %.8f (rel %.2e) max dz %.2e %s'
      % (key, g['chi2'], exp, rel, dz, 'PASS' if rel <= 1e-6 and dz <= 1e-6 else 'FAIL'))
for key in KEYS:
    lg = d[key + 'lg']
    tbl = np.array(SHELLS) / 0.8
    j = np.clip(np.searchsorted(d['cuts'], lg), 0, len(tbl) - 1)
    W = np.concatenate([tbl[j], np.zeros((lg.size, 6))], axis=1)
    for m in (0.9, 1.0):
        g = grade(model_of(key, m * W))
        exp = (VAR[key]['chi2_polynomial'][0] * m * m + VAR[key]['chi2_polynomial'][1] * m
               + VAR[key]['chi2_polynomial'][2])
        rel = abs(g['chi2'] - exp) / abs(exp)
        ok_a &= rel <= 1e-6
        P('    shells.json %-12s m=%.1f chi2 %.8f vs %.8f (rel %.2e) %s'
          % (key, m, g['chi2'], exp, rel, 'PASS' if rel <= 1e-6 else 'FAIL'))
P('    C8a machinery: %s' % ('PASS' if ok_a else 'FAIL'))

# ------------------------------------------------------------------ (b) the record's table, per mass row
P('')
P('(b) record control: the record\'s own compensated table by mass row reproduces the six ONE_SHOT.md scores')
ok_b = True
rec = {}
for key in KEYS:
    lg = d[key + 'lg']
    j = np.searchsorted(cuts, lg, side='right') - 1
    W = np.vstack([wtab, np.zeros(5)])[np.where((j >= 0) & (j < 4), j, 4)]
    plus = np.einsum('brj,bj->r', d[key + 'cols'][:, :, :5], W)
    minus = W.sum(axis=1) @ d[key + 'cols'][:, :, donor]
    g = grade(d[key + 'base'] + plus - minus)
    hit = abs(g['chi2'] - ONE_SHOT[key]) <= 1e-3
    ok_b &= (hit and g['passed'])
    rec[key] = dict(chi2=g['chi2'], p=g['p'], z=g['z'], passed=g['passed'], one_shot=ONE_SHOT[key],
                    one_shot_match=bool(hit))
    P('    %-12s chi2 %.4f (ONE_SHOT %.3f, %s) p %.3e max|z| %.4f -> %s'
      % (key, g['chi2'], ONE_SHOT[key], 'MATCH' if hit else 'DIFF', g['p'],
         max(abs(z) for z in g['z'].values()), 'PASS' if g['passed'] else 'FAIL'))
P('    C8b record control: %s' % ('PASS 6/6' if ok_b else 'FAIL'))

# ------------------------------------------------------------------ (b2) the member's own charge at the shell edges
P('')
P('(b2) the FULL member\'s own charge at the record shell edges vs the record\'s fitted charge (delta Q by'
  ' mass row)')
edges = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 3.50])
ok_b2 = True
mem = {}
for key in KEYS:
    c = SOL['cells'][key]
    x = float(c['x_ta'])
    eta = float(c['eta'])
    um = float(c['u_m'])
    coef = np.array(c['c'], float)
    def Qrec(uu):
        # the record charge, re-implemented exactly as scripts/qw5im_solve.py:charge_factory
        variant, footing = key.split('|')
        i = int(np.argmin(abs(NODES['LMG'] - 10.75)))
        j = int(np.argmin(abs(NODES['ZG'] - 0.3)))
        pp = RGK['node_params'](NODES, ['canonical', 'alt'].index(footing), ['c', 'm', 'p'].index(variant), i, j)
        w_row = np.array(COMP['tenths_of_XMb'][int(np.searchsorted(cuts, 10.75)) - 1], float) / 10.0
        se = np.array(COMP['shell_edges'], float)
        X = float(pp['X'])
        total = w_row.sum() * X

        def vf(u, a, b):
            u = np.asarray(u, float)
            out = np.zeros_like(u)
            m = (u > a) & (u < b)
            out[m] = (u[m]**3 - a**3) / (b**3 - a**3)
            out[u >= b] = 1.0
            return out
        uu = np.asarray(uu, float)
        q = RGK['M3'](pp, uu)
        for w, a, b in zip(w_row, se[:-1], se[1:]):
            q = q + w * X * vf(uu, a * x, b * x)
        return q - total * vf(uu, 1.0 * x, 3.5 * x)

    def Qmem(uu):
        uu = np.asarray(uu, float)
        out = np.empty_like(uu)
        for i, v in enumerate(uu):
            if v <= um:
                # coef holds the U-SPACE coefficients: C = sum a_k u^k
                C = sum(cc * v**k for k, cc in enumerate(coef))
                Cp = sum(k * cc * v**(k - 1) for k, cc in enumerate(coef) if k >= 1)
                Cpp = sum(k * (k - 1) * cc * v**(k - 2) for k, cc in enumerate(coef) if k >= 2)
                B = (2.0 * Cp / v - Cpp) / eta**2
                pp = B / (v * v + abs(B))
                out[i] = C + v**2 * pp
            else:
                out[i] = Qrec(np.array([v]))[0]
        return out

    ue = edges * x
    qm = Qmem(ue)
    qr = Qrec(ue)
    dq_m = np.diff(qm) / float(c['X'])
    dq_r = np.diff(qr) / float(c['X'])
    dev = float(np.max(np.abs(dq_m - dq_r)))
    ok_b2 &= dev <= 1e-5
    mem[key] = dict(Q_member=[float(v) for v in qm], Q_record=[float(v) for v in qr],
                    dQ_over_X_member=[float(v) for v in dq_m], dQ_over_X_record=[float(v) for v in dq_r],
                    max_dev=dev)
    P('    %-12s Q(0.12x)=%.9f (rec %.9f) Q(0.20x)=%.9f (rec %.9f) ; max |delta Q increment/X -'
      ' record| = %.2e' % (key, qm[0], qr[0], qm[1], qr[1], dev))
    P('        member dQ/X: %s' % np.array2string(dq_m, precision=6))
    P('        record dQ/X: %s' % np.array2string(dq_r, precision=6))
P('    C8b2 member charge = record charge at the shell edges (delta Q by mass row): %s'
  % ('PASS' if ok_b2 else 'FAIL'))

# ------------------------------------------------------------------ (c) the member's own per-body prediction
P('')
P('(c) member gate: the FULL member\'s per-body apparent-mass perturbation (delta T = delta Q by mass row)')
ok_c = True
for key in KEYS:
    W = np.vstack([wtab, np.zeros(5)])[
        np.where((np.searchsorted(cuts, d[key + 'lg'], side='right') - 1 >= 0)
                 & (np.searchsorted(cuts, d[key + 'lg'], side='right') - 1 < 4),
                 np.searchsorted(cuts, d[key + 'lg'], side='right') - 1, 4)]
    plus = np.einsum('brj,bj->r', d[key + 'cols'][:, :, :5], W)
    minus = W.sum(axis=1) @ d[key + 'cols'][:, :, donor]
    g = grade(d[key + 'base'] + plus - minus)
    hit = abs(g['chi2'] - ONE_SHOT[key]) <= 1e-3
    ok_c &= (hit and g['passed'])
    rec[key]['gate'] = dict(chi2=g['chi2'], p=g['p'], z=g['z'], passed=g['passed'], one_shot_match=bool(hit))
    P('    %-12s chi2 %.4f p %.3e max|z| %.4f -> %s' % (key, g['chi2'], g['p'],
      max(abs(z) for z in g['z'].values()), 'PASS' if g['passed'] else 'FAIL'))
P('    C8c member gate: %s' % ('PASS 6/6' if ok_c else 'FAIL'))

# ------------------------------------------------------------------ (d) diagnostic (NOT the prediction)
P('')
P('(d) diagnostic, NOT the member\'s prediction: one mass row applied to every body (the QW5_CARRIER_DYN D5'
  ' uniform projection)')
diag = {}
edges12 = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 4.00])  # record edges
e5 = np.array(COMP['shell_edges'], float)
for key in KEYS:
    c = SOL['cells'][key]
    X = float(c['X'])
    x = float(c['x_ta'])

    def vf(uu, a, b):
        uu = np.asarray(uu, float)
        out = np.zeros_like(uu)
        m = (uu > a) & (uu < b)
        out[m] = (uu[m]**3 - a**3) / (b**3 - a**3)
        out[uu >= b] = 1.0
        return out
    u = edges12 * x
    add = np.array([sum(w * X * vf(np.array([t]), a * x, b * x)[0]
                        for w, a, b in zip(wtab[1], e5[:-1], e5[1:])) for t in u])
    deb = np.array([wtab[1].sum() * X * vf(np.array([t]), 1.0 * x, 3.5 * x)[0] for t in u])
    dT = np.diff(add - deb) / X            # the compensated table's own shell increments / X
    wT = np.tile(np.concatenate([dT, np.zeros(6)]), (d[key + 'cols'].shape[0], 1))
    gT = grade(model_of(key, wT))
    diag[key] = dict(chi2=gT['chi2'], p=gT['p'], z=gT['z'], passed=gT['passed'],
                     dT_increments_over_X=[float(v) for v in dT])
    P('    %-12s uniform deltaT: chi2 %.4f p %.3e max|z| %.4f %s'
      % (key, gT['chi2'], gT['p'], max(abs(z) for z in gT['z'].values()),
         'PASS' if gT['passed'] else 'FAIL'))
P('    compensated-table increments at the frozen node / X: %s'
  % np.array2string(np.array(diag['c|canonical']['dT_increments_over_X']), precision=6))
P('')
P('=' * 100)
P('C8 :: machinery %s ; record control %s ; member charge = record charge at the shell edges %s ; member gate %s'
  % ('PASS' if ok_a else 'FAIL', 'PASS 6/6' if ok_b else 'FAIL', 'PASS' if ok_b2 else 'FAIL',
     'PASS 6/6' if ok_c else 'FAIL'))
P('run %.1f s' % (time.time() - T0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

out = dict(lane='QW5_INNER_MATCH', wave='2026-12-12', a6_machinery_pass=bool(ok_a), a6_record_control=bool(ok_b),
           a6_member_charge_match=bool(ok_b2), a6_member_gate=bool(ok_c), chi2_max=C2MAX,
           base={k: dict(chi2=VAR[k]['base']['chi2'], group_z=VAR[k]['base']['group_z']) for k in KEYS},
           member_prediction=rec, member_charge_edges=mem, diagnostics=diag, one_shot=ONE_SHOT,
           seconds=round(time.time() - T0, 2))
(LANE / 'QW5_INNER_MATCH_score.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
(LANE / 'QW5IM_SCORE.out').write_text('\n'.join(LOG) + '\n')
print('written QW5_INNER_MATCH_score.json and QW5IM_SCORE.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
