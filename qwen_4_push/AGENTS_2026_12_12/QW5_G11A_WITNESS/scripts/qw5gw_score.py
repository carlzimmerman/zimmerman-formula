#!/usr/bin/env python3
"""QW5_G11A_WITNESS / scripts/qw5gw_score.py — C1 (the six W1 CENTRAL rows, CONTROLS) and
C2 (the supply inequality at m = 0.90, both m and c variants).

The record's projection is rebuilt UNCHANGED (astra_63_push/population.py then response.py)
into a scratch directory outside the repository. Nothing here re-implements the surveys.

Run: python3 -B scripts/qw5gw_score.py <scratch_dir>
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import chi2 as CHI2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw5gw_common as K

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


SCRATCH = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('/tmp') / 'qw5gw_score'
SCRATCH.mkdir(parents=True, exist_ok=True)
PY = sys.executable
NPZF = SCRATCH / 'responses.npz'

P('=' * 100)
P('QW5_G11A_WITNESS  C1 (six W1 CENTRAL rows, CONTROLS) + C2 (supply at m = 0.90)')
P('=' * 100)
P('scratch (outside the repository): <scratch>/%s' % SCRATCH.name)

for f in ('pop.npz', 'responses.npz'):
    (SCRATCH / f).unlink(missing_ok=True)
P('rebuilding the record machinery UNCHANGED: astra_63_push/population.py, response.py')
r1 = subprocess.run([PY, '-B', str(K.REPO / 'astra_63_push' / 'population.py'),
                     str(SCRATCH / 'pop.npz')], capture_output=True, text=True)
P('    population.py exit %d' % r1.returncode)
r2 = subprocess.run([PY, '-B', str(K.REPO / 'astra_63_push' / 'response.py'), str(NPZF)],
                    capture_output=True, text=True)
P('    response.py exit %d' % r2.returncode)
if r1.returncode or r2.returncode:
    P((r1.stdout + r1.stderr + r2.stdout + r2.stderr)[-3000:])
    raise SystemExit('record machinery did not rebuild')

d = dict(np.load(NPZF))
DATA, COV, IDX = d['data'], d['cov'], d['idx']
W_ALL = np.linalg.cholesky(COV[np.ix_(IDX, IDX)])
W_GRP = {g: np.linalg.cholesky(COV[np.ix_(d[g], d[g])]) for g in K.GROUPS}
cuts = np.array(K.COMP['log10_Mb_edges'])
wtab = np.array(K.COMP['tenths_of_XMb'], float) / 10.0
donor = 11 + list(d['donors']).index(3.5)
SHP = np.array(K.VARIANTS['shells'], float) / 0.8


def grade(model):
    r = np.linalg.solve(W_ALL, (DATA - model)[IDX])
    c = float(r @ r)
    z = {}
    for g in K.GROUPS:
        a = np.linalg.solve(W_GRP[g], model[d[g]])
        b = np.linalg.solve(W_GRP[g], (DATA - model)[d[g]])
        z[g] = float(a @ b / np.linalg.norm(a))
    return dict(chi2=c, p=float(CHI2.sf(c, 48)), z=z,
                passed=bool(CHI2.sf(c, 48) >= 0.01 and max(abs(v) for v in z.values()) <= 2.0))


def row_weights(key):
    """The record's compensated table by mass row, as (5 inner, total-debit) weights."""
    lg = d[key + 'lg']
    j = np.searchsorted(cuts, lg, side='right') - 1
    W = np.vstack([wtab, np.zeros(5)])[np.where((j >= 0) & (j < 4), j, 4)]
    return W


def model_table(key):
    W = row_weights(key)
    plus = np.einsum('brj,bj->r', d[key + 'cols'][:, :, :5], W[:, :5])
    minus = W[:, :5].sum(axis=1) @ d[key + 'cols'][:, :, donor]
    return d[key + 'base'] + plus - minus


def model_shape(key, m):
    lg = d[key + 'lg']
    # the response machinery's own mass-row cuts (variants.json 'log_cuts': 3 edges), exactly
    # as astra_63_push/response.py applies them; the 5-edge compensated.json grid is for the
    # table itself (row_weights), not for the response row selection.
    j = np.clip(np.searchsorted(d['cuts'], lg), 0, len(SHP) - 1)
    W = np.concatenate([m * SHP[j], np.zeros((lg.size, 6))], axis=1)
    return d[key + 'base'] + np.einsum('brj,bj->r', d[key + 'cols'][:, :, :W.shape[1]], W)


def model_pert(key, dpert):
    """dpert: 11 enclosed-charge increments / X at the record's 11 edges."""
    W = np.concatenate([np.tile(dpert, (d[key + 'base'].shape[0], 1)),
                        np.zeros((d[key + 'base'].shape[0], 6))], axis=1)
    return d[key + 'base'] + np.einsum('brj,bj->r', d[key + 'cols'][:, :, :11], W[:, :11])


# ---------------------------------------------------------------- control C1
P('')
P('(C1-control) the rebuilt machinery against variants.json (rel <= 1e-6)')
ok_ctrl1 = True
for key in K.KEYS:
    g = grade(d[key + 'base'])
    exp = K.VARIANTS[key]['base']['chi2']
    dz = max(abs(g['z'][k] - K.VARIANTS[key]['base']['group_z'][k]) for k in K.GROUPS)
    rel = abs(g['chi2'] - exp) / abs(exp)
    ok_ctrl1 &= (rel <= 1e-6 and dz <= 1e-6)
    P('    base %-12s chi2 %.8f vs %.8f (rel %.2e) max dz %.2e %s'
      % (key, g['chi2'], exp, rel, dz, 'PASS' if rel <= 1e-6 and dz <= 1e-6 else 'FAIL'))
for key in K.KEYS:
    for m in (0.9, 1.0):
        g = grade(model_shape(key, m))
        poly = K.VARIANTS[key]['chi2_polynomial']
        exp = poly[0] * m * m + poly[1] * m + poly[2]
        rel = abs(g['chi2'] - exp) / abs(exp)
        ok_ctrl1 &= rel <= 1e-6
        P('    shape %-12s m=%.1f chi2 %.8f vs %.8f (rel %.2e) %s'
          % (key, m, g['chi2'], exp, rel, 'PASS' if rel <= 1e-6 else 'FAIL'))
P('    CONTROL C1: %s' % ('PASS' if ok_ctrl1 else 'FAIL'))

# ---------------------------------------------------------------- control C2 + C1
P('')
P('(C2-control) the record\'s own compensated table reproduces the six ONE_SHOT.md scores')
ok_ctrl2 = True
C1 = {}
for key in K.KEYS:
    g = grade(model_table(key))
    hit = abs(g['chi2'] - K.ONE_SHOT[key]) <= 1e-3
    ok_ctrl2 &= (hit and g['passed'])
    C1[key] = dict(chi2=g['chi2'], p=g['p'], z=g['z'], maxz=max(abs(v) for v in g['z'].values()),
                   passed=g['passed'], one_shot=K.ONE_SHOT[key], one_shot_match=bool(hit))
    P('    %-12s chi2 %.4f (ONE_SHOT %.3f %s) p %.4e max|z| %.4f -> %s'
      % (key, g['chi2'], K.ONE_SHOT[key], 'MATCH' if hit else 'DIFF', g['p'],
         C1[key]['maxz'], 'PASS' if g['passed'] else 'FAIL'))
P('    CONTROL C2: %s' % ('PASS 6/6' if ok_ctrl2 else 'FAIL'))

# ---------------------------------------------------------------- C1: the member's charge
P('')
P('(C1) the member\'s own charge perturbation at the frozen node vs the record table (row 2)')
EDGES = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 4.00])
ok_c1_member = True
C1m = {}
for key in K.KEYS:
    mf = K.member_field(key)
    cf = mf['cf']
    x = cf['x_ta']
    ue = EDGES * x
    q = mf['Q'](ue)
    m3 = cf['M3'](ue)
    dpert = np.diff(q - m3) / cf['X']
    # the record's table perturbation at the same edges (the frozen node's mass row)
    wrow = K.table_row_for(K.LOGMB)[:]
    se = np.array(K.COMP['shell_edges'], float)

    def vf(u, a, b):
        u = np.asarray(u, float)
        out = np.zeros_like(u)
        m = (u > a) & (u < b)
        out[m] = (u[m] ** 3 - a ** 3) / (b ** 3 - a ** 3)
        out[u >= b] = 1.0
        return out
    rec = np.array([sum(w * vf(np.array([t]), a * x, b * x)[0] for w, a, b in zip(wrow, se[:-1], se[1:]))
                    - wrow.sum() * vf(np.array([t]), 1.0 * x, 3.5 * x)[0] for t in ue])
    drec = np.diff(rec)
    dev = float(np.max(np.abs(dpert - drec)))
    ok_c1_member &= dev <= 1e-5
    C1m[key] = dict(dpert=[float(v) for v in dpert], drec=[float(v) for v in drec],
                    max_dev=dev, total_pert=float(np.sum(dpert)))
    P('    %-12s max|dPert/X - record row 2| %.2e  sum %.6f  -> %s'
      % (key, dev, float(np.sum(dpert)), 'PASS' if dev <= 1e-5 else 'FAIL'))
P('      (the member is solved at the frozen node only; the record\'s per-mass-row table is')
P('       the record\'s own construction, not re-solved here)')
P('    C1 (member as donor field): %s' % ('PASS 6/6' if (ok_ctrl2 and ok_c1_member) else 'FAIL'))

# ---------------------------------------------------------------- C2: supply at m = 0.90
P('')
P('(C2) the shells.json fixed shape at m = 0.90, all six cells (both m and c variants)')
C2rows = {}
ok_c2_rows = True
for key in K.KEYS:
    g = grade(model_shape(key, 0.90))
    C2rows[key] = dict(chi2=g['chi2'], p=g['p'], maxz=max(abs(v) for v in g['z'].values()),
                       passed=g['passed'])
    P('    %-12s chi2 %.4f p %.4e max|z| %.4f -> %s'
      % (key, g['chi2'], g['p'], C2rows[key]['maxz'], 'PASS' if g['passed'] else 'FAIL'))
    ok_c2_rows &= g['passed']

P('')
P('(C2) m_min on the fixed shape: the root of chi2(m) = %.8f, per cell' % K.CHI2_MAX)


def chi2_of_m(key, m):
    return grade(model_shape(key, m))['chi2']


C2min = {}
for key in K.KEYS:
    grid = np.linspace(0.2, 2.0, 361)
    f = np.array([chi2_of_m(key, m) - K.CHI2_MAX for m in grid])
    root = None
    for i in range(len(grid) - 1):
        if f[i] > 0.0 and f[i + 1] <= 0.0:      # the FIRST crossing (chi2 falls through the line)
            lo, hi, flo, fhi = grid[i], grid[i + 1], f[i], f[i + 1]
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                fm = chi2_of_m(key, mid) - K.CHI2_MAX
                if flo * fm <= 0:
                    hi, fhi = mid, fm
                else:
                    lo, flo = mid, fm
            root = 0.5 * (lo + hi)
            break
    if root is None:
        C2min[key] = dict(m_min=float('nan'), note='no downward crossing on [0.2,2.0]')
        P('    %-12s no downward crossing on [0.2,2.0] (chi2 at 0.2 = %.4f, at 2.0 = %.4f)'
          % (key, f[0] + K.CHI2_MAX, f[-1] + K.CHI2_MAX))
    else:
        C2min[key] = dict(m_min=float(root), chi2_lo=float(chi2_of_m(key, root)))
        P('    %-12s m_min(first root) %.6f  (chi2 at root %.6f)'
          % (key, root, C2min[key]['chi2_lo']))

P('')
S = K.SUPPLY
dem90 = 0.90 * S['F']
P('(C2) the supply inequality at z = %s: F = %.5f, A = %.5f, m-ceiling A/F = %.5f'
  % (S['z'], S['F'], S['A'], S['m_ceiling']))
P('     at m = 0.90: demand mF = %.6f vs supply A = %.6f -> deficit %.6f (%.2f%% over)'
  % (dem90, S['A'], dem90 - S['A'], 100.0 * (dem90 / S['A'] - 1.0)))
P('     maximum fraction of F that can receive m = 0.90: A/(0.90 F) = %.5f' % S['m90_fraction'])
P('     fixed-shape m_min (record): %.6f canonical / %.6f alt vs ceiling %.5f -> %.4fx / %.4fx over'
  % (S['m_min_fixed']['canonical'], S['m_min_fixed']['alt'], S['m_ceiling'],
     S['m_min_fixed']['canonical'] / S['m_ceiling'], S['m_min_fixed']['alt'] / S['m_ceiling']))
P('     the record\'s compensated table: m = 1.0 at the frozen node (row sum 10/10) vs ceiling -> %.4fx over'
  % (1.0 / S['m_ceiling']))
ok_c2 = bool(dem90 <= S['A'])
P('    C2 (supply at m = 0.90): %s' % ('PASS' if ok_c2 else 'FAIL'))

out = dict(lane='QW5_G11A_WITNESS', section='C1_C2', wave='2026-12-12',
           control_machinery=bool(ok_ctrl1), control_record_table=bool(ok_ctrl2),
           C1=dict(passed=bool(ok_ctrl2 and ok_c1_member), rows=C1, member=C1m),
           C2=dict(passed=ok_c2, rows_m090=C2rows, m_min=C2min, supply=S, demand_m090=dem90,
                   deficit_m090=dem90 - S['A'], frac_over_090=dem90 / S['A'] - 1.0,
                   diff=1.0 / S['m_ceiling'] - 1.0, m_pass_record=S['m_min_fixed']),
           chi2_max=K.CHI2_MAX, seconds=round(time.time() - T0, 1))
(L := Path(__file__).resolve().parent.parent / 'QW5GW_SCORE.json').write_text(
    json.dumps(out, indent=1, default=float) + '\n')
(Path(__file__).resolve().parent.parent / 'QW5GW_SCORE.out').write_text('\n'.join(LOG) + '\n')
P('')
P('written QW5GW_SCORE.json and QW5GW_SCORE.out')
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
OUT = Path(__file__).resolve().parent.parent / 'QW5GW_SCORE.out'
OUT.write_text('\n'.join(LOG) + '\n')
('\n'.join(LOG) + '\n')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
