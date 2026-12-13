#!/usr/bin/env python3
"""QW5_Q2NEG · Z7 the six W1 CENTRAL controls on the witness, both footings separately.

The projection is the record's own: astra_63_push/population.py and response.py are run UNCHANGED into a
scratch directory OUTSIDE the repository (argument 1); nothing here re-implements the surveys.
(a) machinery control: the rebuilt base chi2 equals variants.json to relative <= 1e-6, and the committed
shells.json table reproduces the committed polynomial chi2 to relative <= 1e-6;
(b) record control: the record's own compensated table by mass row reproduces the six ONE_SHOT.md scores
to <= 1e-3 and PASS;
(b2) the witness's own charge at the record's shell edges equals the record's fitted charge, so its
per-body charge perturbation BY MASS ROW is exactly the record's compensated table;
(c) the member gate: the six rows from the witness's per-body delta T = delta Q (the non-held forward law
T = 1 + Q) reproduce ONE_SHOT.md and PASS.  These rows are CONTROLS, never evidence;
(d) diagnostic, NOT the prediction: the uniform projection (one mass row applied to every body).

Run: python3 -B scripts/qw5q2_score.py [scratch_dir]
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.stats import chi2 as CHI2

warnings.filterwarnings('ignore', category=RuntimeWarning)
T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


HERE = Path(__file__).resolve().parent
LANE = HERE.parent
REPO = HERE.parents[3]
sys.path.insert(0, str(HERE))
import qw5q2_common as qc          # noqa: E402

SCRATCH = Path(sys.argv[1]) if len(sys.argv) > 1 else LANE / '_scratch' / 'score'
SCRATCH = SCRATCH.resolve()
REPO_R = Path(REPO).resolve()
if str(SCRATCH).startswith(str(REPO_R) + os.sep) or SCRATCH == REPO_R:
    raise SystemExit('Z7: the scratch directory must be OUTSIDE the repository (frozen criterion)')
PY = sys.executable
KEYS = ['c|canonical', 'c|alt', 'm|canonical', 'm|alt', 'p|canonical', 'p|alt']
GROUPS = ['G100', 'G200', 'G300', 'G1M', 'G3M']
C2MAX = float(CHI2.isf(0.01, 48))
COMP = json.loads((REPO / 'astra_63_push' / 'compensated.json').read_text())
SHELLS = json.loads((REPO / 'astra_63_push' / 'shells.json').read_text())
VAR = json.loads((REPO / 'astra_63_push' / 'variants.json').read_text())
ONE_SHOT = {'c|canonical': 70.591, 'c|alt': 68.409, 'm|canonical': 72.352, 'm|alt': 71.853,
            'p|canonical': 72.916, 'p|alt': 68.451}
SOL = json.loads((LANE / 'QW5_Q2NEG_results.json').read_text())
FAM, Q2W = SOL['witness_family'], SOL['witness_q2']

P('=' * 104)
P('QW5_Q2NEG  Z7  the six W1 CENTRAL controls on the witness %s / q2 = %+.4e' % (FAM, Q2W))
P('=' * 104)
P('scratch (outside the repository): <scratch>/score  [argv path, repo-relative token only]')
SCRATCH.mkdir(parents=True, exist_ok=True)
NPZF = SCRATCH / 'responses.npz'
for f in ('pop.npz', 'responses.npz'):
    (SCRATCH / f).unlink(missing_ok=True)      # the committed scripts write with mode 'xb'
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
P('    Z7a machinery: %s' % ('PASS' if ok_a else 'FAIL'))

# ------------------------------------------------------------------ (b) the record's own table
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
P('    Z7b record control: %s' % ('PASS 6/6' if ok_b else 'FAIL'))

# ------------------------------------------------------------------ (b2) the witness's charge at the shell edges
P('')
P('(b2) the witness\'s own charge at the record shell edges vs the record\'s fitted charge')
edges = np.concatenate([np.array(COMP['shell_edges'], float), [float(qc.donor_edges[1])]])
ok_b2 = True
mem = {}
for key in KEYS:
    variant, footing = key.split('|')
    cell = qc.Cell(variant, footing)
    m = qc.linear_member(cell, qc.Basis('spline', cell, qc.KNOTS[FAM[2:]], grid=cell.grid_inner),
                         Q2W, FAM)
    ue = edges * cell.x

    def Qmem(w):
        return m.Q_at(w) if w <= m.support else float(cell.Q(np.array([w]))[0])
    qm = np.array([Qmem(w) for w in ue])
    qr = np.array([float(cell.Q(np.array([w]))[0]) for w in ue])
    dq_m = np.diff(qm) / float(cell.params['X'])
    dq_r = np.diff(qr) / float(cell.params['X'])
    dev = float(np.max(np.abs(dq_m - dq_r)))
    ok_b2 &= dev <= 1e-9
    mem[key] = dict(Q_member=[float(v) for v in qm], Q_record=[float(v) for v in qr],
                    dQ_over_X_member=[float(v) for v in dq_m], dQ_over_X_record=[float(v) for v in dq_r],
                    max_dev=dev)
    P('    %-12s Q(0.12x)=%.9f (rec %.9f) Q(0.20x)=%.9f (rec %.9f) ; max |dQ/X - record| = %.2e %s'
      % (key, qm[0], qr[0], qm[1], qr[1], dev, 'PASS' if dev <= 1e-9 else 'FAIL'))
    P('        member dQ/X: %s' % np.array2string(dq_m, precision=6))
    P('        record dQ/X: %s' % np.array2string(dq_r, precision=6))
P('    Z7b2 witness charge = record charge at the shell edges: %s' % ('PASS' if ok_b2 else 'FAIL'))

# ------------------------------------------------------------------ (c) the member gate
P('')
P('(c) member gate: the witness\'s per-body apparent-mass perturbation (delta T = delta Q by mass row)')
ok_c = True
for key in KEYS:
    lg = d[key + 'lg']
    j = np.searchsorted(cuts, lg, side='right') - 1
    W = np.vstack([wtab, np.zeros(5)])[np.where((j >= 0) & (j < 4), j, 4)]
    plus = np.einsum('brj,bj->r', d[key + 'cols'][:, :, :5], W)
    minus = W.sum(axis=1) @ d[key + 'cols'][:, :, donor]
    g = grade(d[key + 'base'] + plus - minus)
    hit = abs(g['chi2'] - ONE_SHOT[key]) <= 1e-3
    ok_c &= (hit and g['passed'])
    rec[key]['gate'] = dict(chi2=g['chi2'], p=g['p'], z=g['z'], passed=g['passed'],
                            one_shot_match=bool(hit))
    P('    %-12s chi2 %.4f p %.3e max|z| %.4f -> %s' % (key, g['chi2'], g['p'],
                                                        max(abs(z) for z in g['z'].values()),
                                                        'PASS' if g['passed'] else 'FAIL'))
P('    Z7c member gate: %s' % ('PASS 6/6' if ok_c else 'FAIL'))

# ------------------------------------------------------------------ (d) diagnostic
P('')
P('(d) diagnostic, NOT the prediction: one mass row applied to every body (QW5_CARRIER_DYN D5 convention)')
diag = {}
for key in KEYS:
    cell_key = key
    lg = d[key + 'lg']
    j = np.searchsorted(cuts, lg, side='right') - 1
    jj = np.searchsorted(cuts, lg, side='right') - 1
    W = np.zeros((lg.size, 11))
    ok = (jj >= 0) & (jj < wtab.shape[0])
    W[ok, :5] = wtab[jj[ok]]
    g = grade(model_of(key, W))
    diag[cell_key] = dict(chi2=g['chi2'], p=g['p'], z=g['z'], passed=g['passed'])
    P('    %-12s uniform table: chi2 %.4f p %.3e max|z| %.4f %s'
      % (key, g['chi2'], g['p'], max(abs(z) for z in g['z'].values()),
         'PASS' if g['passed'] else 'FAIL'))

P('')
P('=' * 104)
P('Z7 :: machinery %s ; record control %s ; witness charge = record charge %s ; member gate %s'
  % ('PASS' if ok_a else 'FAIL', 'PASS 6/6' if ok_b else 'FAIL', 'PASS' if ok_b2 else 'FAIL',
     'PASS 6/6' if ok_c else 'FAIL'))
P('run %.1f s' % (time.time() - T0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

out = dict(lane='QW5_Q2NEG', wave='2026-12-12', witness_family=FAM, witness_q2=Q2W,
           z7_machinery_pass=bool(ok_a), z7_record_control=bool(ok_b),
           z7_witness_charge_match=bool(ok_b2), z7_member_gate=bool(ok_c), chi2_max=C2MAX,
           base={k: dict(chi2=VAR[k]['base']['chi2'], group_z=VAR[k]['base']['group_z']) for k in KEYS},
           member_gate=rec, member_charge_edges=mem, diagnostics=diag, one_shot=ONE_SHOT,
           seconds=round(time.time() - T0, 2))
(LANE / 'QW5_Q2NEG_score.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
(LANE / 'QW5Q2_SCORE.out').write_text('\n'.join(LOG) + '\n')
print('written QW5_Q2NEG_score.json and QW5Q2_SCORE.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
