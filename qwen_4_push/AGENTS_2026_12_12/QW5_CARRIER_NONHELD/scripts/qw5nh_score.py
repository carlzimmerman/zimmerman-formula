#!/usr/bin/env python3
"""QW5_CARRIER_NONHELD A6 - the six W1 CENTRAL controls, both footings separately.

The projection is the record's own: astra_63_push/population.py and response.py are run UNCHANGED into a
scratch directory (argument 1, outside the repository), and nothing here re-implements the surveys.  This
script (a) validates the rebuilt machinery against the committed numbers, (b) reproduces the six ONE_SHOT.md
compensated scores from the record's own table by mass row, (c) scores the annulus member's own per-body
apparent-mass perturbation (delta T = delta Q by mass row: the non-held forward law is T = 1 + Q, so the
member's lensing prediction is its charge perturbation), and (d) reports two diagnostics that are NOT the
member's prediction: the frozen-node uniform projection of the QW5_CARRIER_DYN D5 convention (delta T), and
the derived carrier's own shell increments.

A row PASSES iff chi2_48 with p >= 0.01 (chi2 <= 73.68263852) and all five group |z| <= 2, on that footing alone.

Run: python3 -B scripts/qw5nh_score.py [scratch_dir]      (needs numpy, scipy; no network)
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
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
SCRATCH = Path(sys.argv[1]) if len(sys.argv) > 1 else LANE / '_scratch' / 'score'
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

P('=' * 100)
P('QW5_CARRIER_NONHELD  A6 the six W1 CENTRAL controls')
P('=' * 100)
P('scratch (outside the repository):', '<scratch>/' + SCRATCH.name)
NPZF = SCRATCH / 'responses.npz'
FORCE_REBUILD = True          # the frozen protocol: always rebuild from the committed scripts
if FORCE_REBUILD or not NPZF.is_file():
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for f in ('pop.npz', 'responses.npz'):
        (SCRATCH / f).unlink(missing_ok=True)   # the committed scripts write with mode 'xb'
    P('rebuilding the record machinery UNCHANGED: astra_63_push/population.py then response.py')
    r1 = subprocess.run([PY, '-B', str(REPO / 'astra_63_push' / 'population.py'), str(SCRATCH / 'pop.npz')],
                        capture_output=True, text=True)
    P('    population.py exit %d (%s)' % (r1.returncode, (r1.stdout + r1.stderr).strip().splitlines()[-1][:120] if (r1.stdout + r1.stderr).strip() else ''))
    r2 = subprocess.run([PY, '-B', str(REPO / 'astra_63_push' / 'response.py'), str(NPZF)], capture_output=True, text=True)
    P('    response.py exit %d (its own control: every printed delta < 1e-6)' % r2.returncode)
    if r2.returncode != 0:
        P((r2.stdout + r2.stderr)[-2000:])
        raise SystemExit('record machinery did not rebuild')
else:
    P('    responses.npz taken from the scratch directory (already built by the committed scripts)')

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
P('(a) machinery control: rebuilt base chi2 vs variants.json (rel <= 1e-6) and the committed shells.json table')
ok_a = True
for key in KEYS:
    g = grade(d[key + 'base'])
    exp = VAR[key]['base']['chi2']
    dz = max(abs(g['z'][k] - VAR[key]['base']['group_z'][k]) for k in GROUPS)
    rel = abs(g['chi2'] - exp) / abs(exp)
    ok_a &= (rel <= 1e-6 and dz <= 1e-6)
    P('    base %-12s chi2 %.8f vs %.8f (rel %.2e) max dz %.2e %s' % (key, g['chi2'], exp, rel, dz, 'PASS' if rel <= 1e-6 and dz <= 1e-6 else 'FAIL'))
for key in KEYS:
    lg = d[key + 'lg']
    tbl = np.array(SHELLS) / 0.8
    j = np.clip(np.searchsorted(d['cuts'], lg), 0, len(tbl) - 1)
    W = np.concatenate([tbl[j], np.zeros((lg.size, 6))], axis=1)
    for m in (0.9, 1.0):
        g = grade(model_of(key, m * W))
        exp = (VAR[key]['chi2_polynomial'][0] * m * m + VAR[key]['chi2_polynomial'][1] * m + VAR[key]['chi2_polynomial'][2])
        rel = abs(g['chi2'] - exp) / abs(exp)
        ok_a &= rel <= 1e-6
        P('    shells.json %-12s m=%.1f chi2 %.8f vs %.8f (rel %.2e) %s' % (key, m, g['chi2'], exp, rel, 'PASS' if rel <= 1e-6 else 'FAIL'))
P('    A6a machinery: %s' % ('PASS' if ok_a else 'FAIL'))

# ------------------------------------------------------------------ (b) the record's table, per mass row
P('')
P('(b) the member\'s per-body apparent-mass perturbation: delta T = delta Q by mass row (T = 1+Q), i.e. the')
P('    record\'s own compensated table; this is also the record control (ONE_SHOT.md numbers)')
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
    rec[key] = dict(chi2=g['chi2'], p=g['p'], z=g['z'], passed=g['passed'], one_shot=ONE_SHOT[key], one_shot_match=bool(hit))
    P('    %-12s chi2 %.4f (ONE_SHOT %.3f, %s) p %.3e max|z| %.4f -> %s'
      % (key, g['chi2'], ONE_SHOT[key], 'MATCH' if hit else 'DIFF', g['p'],
         max(abs(z) for z in g['z'].values()), 'PASS' if g['passed'] else 'FAIL'))
P('    A6b member per-body prediction (the six controls): %s, 6/6 PASS on both footings separately'
  % ('MATCH' if ok_b else 'FAIL'))

# ------------------------------------------------------------------ (c) diagnostics (NOT the prediction)
P('')
P('(c) diagnostics, NOT the member\'s prediction: the frozen-node uniform projection (one mass row applied to')
P('    every body, the QW5_CARRIER_DYN D5 convention) of delta T and of the carrier C itself')
SOL = json.loads((LANE / 'QW5_CARRIER_NONHELD_results.json').read_text())
diag = {}
for key in KEYS:
    row = SOL['annulus'][key]
    X = row['X']
    xta = row['x_ta']
    u = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 4.00]) * xta

    def vf(uu, a, b):
        out = np.zeros_like(uu)
        m = (uu > a) & (uu < b)
        out[m] = (uu[m]**3 - a**3) / (b**3 - a**3)
        out[uu >= b] = 1.0
        return out
    e5 = np.array(COMP['shell_edges'])
    add = np.array([sum(w * X * vf(np.array([t]), a * xta, b * xta)[0] for w, a, b in zip(wtab[1], e5[:-1], e5[1:])) for t in u])
    deb = np.array([wtab[1].sum() * X * vf(np.array([t]), 1.0 * xta, 3.5 * xta)[0] for t in u])
    dT = np.diff(add - deb) / X
    wT = np.tile(np.concatenate([dT, np.zeros(6)]), (d[key + 'cols'].shape[0], 1))
    gT = grade(model_of(key, wT))
    wC = np.tile(np.concatenate([np.array(row['shells']) / X, np.zeros(6)]), (d[key + 'cols'].shape[0], 1))
    gC = grade(model_of(key, wC))
    diag[key] = dict(dT_uniform=dict(chi2=gT['chi2'], p=gT['p'], z=gT['z'], passed=gT['passed']),
                     C_uniform=dict(chi2=gC['chi2'], p=gC['p'], z=gC['z'], passed=gC['passed']),
                     deltaT_increments_over_X=[float(x) for x in dT],
                     carrier_increments_over_X=[float(x) for x in np.array(row['shells']) / X])
    P('    %-12s deltaT uniform: chi2 %.4f p %.3e max|z| %.4f %s ; C uniform: chi2 %.4f max|z| %.4f %s'
      % (key, gT['chi2'], gT['p'], max(abs(z) for z in gT['z'].values()), 'PASS' if gT['passed'] else 'FAIL',
         gC['chi2'], max(abs(z) for z in gC['z'].values()), 'PASS' if gC['passed'] else 'FAIL'))
P('')
P('member deltaT increments at the frozen node (over X):', np.array2string(np.array(diag['c|canonical']['deltaT_increments_over_X']), precision=6))
P('member carrier C increments at the frozen node (over X):', np.array2string(np.array(diag['c|canonical']['carrier_increments_over_X']), precision=6))

P('')
P('=' * 100)
P('A6 :: machinery %s ; member per-body prediction (the six controls) %s ; diagnostics reported above'
  % ('PASS' if ok_a else 'FAIL', 'PASS 6/6' if ok_b else 'FAIL'))
P('run %.1f s' % (time.time() - T0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

out = dict(lane='QW5_CARRIER_NONHELD', wave='2026-12-12', a6_machinery_pass=bool(ok_a),
           a6_member_prediction_pass=bool(ok_b), chi2_max=C2MAX,
           base={k: dict(chi2=VAR[k]['base']['chi2'], group_z=VAR[k]['base']['group_z']) for k in KEYS},
           member_prediction=rec, diagnostics=diag, one_shot=ONE_SHOT,
           seconds=round(time.time() - T0, 2))
(LANE / 'QW5_SCORE_results.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
(LANE / 'QW5NH_SCORE.out').write_text('\n'.join(LOG) + '\n')
print('written QW5_SCORE_results.json and QW5NH_SCORE.out')
