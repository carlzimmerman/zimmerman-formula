#!/usr/bin/env python3
"""QW5_DONOR / scripts/qw5dn_inventory.py — the donor inventory, the ledger, the two
ceilings, the invariant, and the word.

Reads only committed record files (pinned in SOURCES.md) and runs the record's own
population.py UNCHANGED into _scratch/. Writes QW5DN_INVENTORY.out and
QW5_DONOR_results.json. No dynamics, no fitting, no network.

Run: python3 -B scripts/qw5dn_inventory.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import qw5dn_common as K

T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


MB = K.MB
RES: dict = dict(lane='QW5_DONOR', criteria='f7c244ed63',
           note=('Information only; adopts nothing; changes no gate word. kappa = 1/2, '
                 '5.41 and L* FITTED. Footings never pooled.'),
           constants={}, population={}, ceilings={}, candidates={}, invariant={},
           fp1_context={}, words={})

P('=' * 104)
P('QW5_DONOR — the donor inventory outside the W1 primary population, the ledger, and the ceilings')
P('=' * 104)
P('criteria FROZEN_CRITERIA.md (f7c244ed63); M_b = 10^10.75 M_sun = %.9e M_sun; z = 0.3' % MB)
P('footings separate: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2; never pooled')
P('')

# ---------------------------------------------------------------- 2a the ledger
P('=' * 104)
P('S1 — THE LEDGER (record X per footing; the compensated table rows 1.0, 1.0, 1.0, 0.8)')
P('=' * 104)
led = {}
for f in K.FOOTS:
    d = float(K.X[f]) * MB
    led[f] = dict(X=float(K.X[f]), debit_Mb=float(K.X[f]), debit_Msun=d,
                  P_patch_Msun=d)
    P('  [%-9s] X = %.15f  debit X M_b = %.9f M_b = %.6e M_sun' % (f, K.X[f], K.X[f], d))
P('  record cross-check P_patch = 3.3459e12 M_sun (QW5_G11A_WITNESS C3); computed %.6e / %.6e M_sun'
  % (led['canonical']['debit_Msun'], led['alt']['debit_Msun']))
P('  the ledger is population-normalised: a lens holds X M_b = %.6f of the fair cosmic charge'
  % (1.0 / K.CFAC))
P('  (1+1/5.41) X M_b = %.7f X M_b; the table row sum is 1.0,1.0,1.0,0.8 tenths of X M_b'
  % K.CFAC)
RES['constants']['ledger'] = led

# ---------------------------------------------------------------- 2b the record's supply numbers
P('')
P('=' * 104)
P('S2 — THE RECORD SUPPLY NUMBERS AT z = 0.3 (FDP1 fdp1.json; LENSING.md section 3)')
P('=' * 104)
zs = K.zscan_rows()
for f in K.FOOTS:
    r = zs[f]['z03']
    P('  [%-9s] F = %.16f  A = %.16f  E = %.16f  D = E/A = %.16f  rho_f = %.9f'
      % (f, r['F_ta'], r['A'], r['E'], r['D'], r['rho_f']))
    P('             at z = 0: F = %.16f  A = %.16f  E = %.16f  D = %.16f'
      % (zs[f]['z0']['F_ta'], zs[f]['z0']['A'], zs[f]['z0']['E'], zs[f]['z0']['D']))
    P('             z_x = %.6f (%s); budget word: %s' % (zs[f]['z_x'], zs[f]['word_time'], zs[f]['word_feasible']))
Fc = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['F_ta'])
Ac = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['A'])
P('  committed at z = 0.3: F = %.16f, A = %.16f (both footings identical; same mass function)' % (Fc, Ac))
RES['constants']['fdp1_z03'] = dict(F=Fc, A=Ac,
                                    E={f: zs[f]['z03']['E'] for f in K.FOOTS},
                                    D={f: zs[f]['z03']['D'] for f in K.FOOTS},
                                    zx={f: zs[f]['z_x'] for f in K.FOOTS})

# ---------------------------------------------------------------- 2f the population accounting
P('')
P('=' * 104)
P('S3 — THE RECORD POPULATION ACCOUNTING AT z = 0.3 (population.py UNCHANGED; charge-weighted)')
P('=' * 104)
mf = K.mass_fractions()
P('  population.py stdout (its own (F,S) table, reproduced as K4):')
for line in K.POP_STDOUT.splitlines():
    if line.startswith('canonical') or line.startswith('alt'):
        P('    ' + line)
P('  sum(w) over the mass grid = %.15f (the mass function covers %.2f%% of RHO at z = 0.3)' % (mf['total_w'], 100 * mf['total_w']))
P('  F (min-region cut log M_b = %.9f) = %.16f   <-- the record F = 0.56178' % (mf['lg_min_region'], mf['F_min_region']))
P('  F (cut log M_b = 10.0)            = %.16f   <-- the record F in Supply.lean = 0.59972' % mf['F_cut10'])
P('  S (four W1 intervals 10.0-11.3)   = %.16f   <-- the record S = 0.24838' % mf['S'])
for i, (lo, hi) in enumerate(zip(K.BIN_EDGES[:-1], K.BIN_EDGES[1:])):
    P('    bin %d [%.12f, %.12f) charge fraction %.16f' % (i + 1, lo, hi, mf['bins'][i]))
P('  outside the four intervals 1 - S = %.16f; w(>=11.3) = %.16f; w(>=11.6) = %.16f; w(>=12) = %.16f'
  % (1.0 - mf['S'], mf['w_ge_11p3'], mf['w_ge_11p6'], mf['w_ge_12']))
P('  FDP1 f = 1 crossings: %.6e / %.6e M_sun (log10 %.6f / %.6f); charge-poor fraction above them: %.16f / %.16f'
  % (mf['f1_crossing']['canonical'], mf['f1_crossing']['alt'],
     math.log10(mf['f1_crossing']['canonical']), math.log10(mf['f1_crossing']['alt']),
     mf['charge_poor_above']['canonical'], mf['charge_poor_above']['alt']))
P('  FDP1 f range %.6f-%.6f / %.6f-%.6f; its E split: f>1 contributes %+.6f / %+.6f, f<1 %+.6f / %+.6f'
  % (mf['f_range']['canonical'][0], mf['f_range']['canonical'][1],
     mf['f_range']['alt'][0], mf['f_range']['alt'][1],
     mf['f_gt1']['canonical'], mf['f_gt1']['alt'], mf['f_lt1']['canonical'], mf['f_lt1']['alt']))
RES['population'] = mf
RES['population']['stdout_tail'] = [ln for ln in K.POP_STDOUT.splitlines() if ln.startswith(('canonical', 'alt'))]

# ---------------------------------------------------------------- the demand and the ceilings
P('')
P('=' * 104)
P('S4 — THE DEMAND OF THE FROZEN TABLE, AND THE TWO CEILINGS AT z = 0.3')
P('=' * 104)
d_tab = float(np.dot(K.ROWS, np.array(mf['bins'])))
d_uniform = 1.0 * mf['S']
ceil = K.ceilings(mf)
P('  the table (rows 1.0, 1.0, 1.0, 0.8) applied to its own four intervals:')
P('    d_tab = sum_i row_i S_i = %.16f  (of the total cosmic cold charge)' % d_tab)
P('    d_uniform = 1.0 x S = %.16f  (if every body received 1.0 X M_b, the K3 debit)' % d_uniform)
P('  ceilings:')
P('    universal (m applied to every region above the min mass; LENSING section 3 / G11A C2):')
P('      A/F = %.16f / %.16f = %.16f   <-- the frozen 0.78004' % (ceil['A'], ceil['F'], ceil['universal']))
P('      m = 0.90 demand 0.90 F = %.9f vs A = %.9f -> %.6fx over; max fraction A/(0.90F) = %.6f'
  % (0.9 * ceil['F'], ceil['A'], 0.9 * ceil['F'] / ceil['A'], ceil['A'] / (0.9 * ceil['F'])))
P('    selected (the table applied to its own four intervals; Supply.lean S m <= 1 - F):')
P('      (1 - F_cut10)/S = %.16f / %.16f = %.16f' % (1.0 - mf['F_cut10'], mf['S'], ceil['selected']))
P('    all-outside (every non-recipient region may donate):')
P('      (1 - S)/S = %.16f' % ceil['all_outside'])
P('    the LENSING A over the four-bin charge: A/S = %.16f (A is not disjoint: it contains [10, %.9f))'
  % (ceil['a_over_S'], mf['lg_min_region']))
mm = {f: K.m_min(f) for f in K.FOOTS}
P('  required addition on the fixed shape (variants.json chi2 polynomials, line 73.68263852):')
for f in K.FOOTS:
    P('    [%-9s] m_min = %.12f  (record 0.836789 / 0.787286)' % (f, mm[f]))
P('  demand at m_min: %.9f (can) / %.9f (alt) of the cosmic charge' % (mm['canonical'] * mf['S'], mm['alt'] * mf['S']))
RES['ceilings'] = dict(F=ceil['F'], A=ceil['A'], universal=ceil['universal'],
                       selected=ceil['selected'], all_outside=ceil['all_outside'],
                       a_over_S=ceil['a_over_S'], d_tab=d_tab, d_uniform=d_uniform,
                       m90_over=0.9 * ceil['F'] / ceil['A'],
                       m90_fraction=ceil['A'] / (0.9 * ceil['F']),
                       m_min=mm)

# ---------------------------------------------------------------- the frozen supply clauses
P('')
P('=' * 104)
P('S5 — THE RECORD SUPPLY THEOREM (Supply.lean) EVALUATED AT z = 0.3')
P('=' * 104)
sc = K.supply_clauses(mf['F_cut10'], mf['S'], 1.0)
P('  global supply   S m = %.10f <= 1 - F = %.10f : %s' % (sc['global_supply']['lhs'], sc['global_supply']['rhs'], 'OK' if sc['global_supply']['ok'] else 'VIOLATED'))
P('  summed volume   F + 41.875 S = %.10f < 11.81 : %s  (coverage %.6f = %.3f%%)'
  % (sc['summed_volume']['lhs'], 'OK' if sc['summed_volume']['ok'] else 'VIOLATED',
     (mf['F_cut10'] + K.SHELL_VOL * mf['S']) / K.DTA, 100 * (mf['F_cut10'] + K.SHELL_VOL * mf['S']) / K.DTA))
P('  local shell     m (11.81 - F) = %.10f < (1 - F) 41.875 = %.10f : %s  (peak local depletion %.6f)'
  % (sc['local_shell']['lhs'], sc['local_shell']['rhs'], 'OK' if sc['local_shell']['ok'] else 'VIOLATED',
     sc['local_shell']['fraction']))
RES['constants']['supply_clauses_z03'] = sc

# ---------------------------------------------------------------- the candidates
P('')
P('=' * 104)
P('S6 — THE FROZEN CANDIDATE TABLE (outside the W1 four intervals; stock, depletion, ledger, density)')
P('=' * 104)
dm = min(1.0, sc['local_shell']['fraction'])   # the frozen d_max: the universal 1 and the record local bound
P('  frozen d_max = min(1, record local %.9f) = %.9f' % (sc['local_shell']['fraction'], dm))
stock = shell_stock = K.shell_stock('canonical')
P('  D0 the record debit shell 1-3.5 x_ta: M3(3.5x) = %.16f, M3(1.0x) = %.16f, stock = %.16f M_b'
  % (shell_stock['M3_3p5'], shell_stock['M3_1p0'], shell_stock['stock']))
P('     (x_ta = %.9f r_M, x_set = %.9f r_M; both edges sit in the constant branch beyond x_ta)' % (shell_stock['x_ta'], shell_stock['x_set']))

cand = []
def row(tag, name, Q, note, measured=None):
    if Q and Q > 0:
        d_req = d_tab / Q
        d_req_uniform = d_uniform / Q
        final = 1.0 - d_req
        lens_stock = {f: Q * float(K.X[f]) / mf['S'] for f in K.FOOTS}   # M_b per recipient lens
    else:
        d_req = d_req_uniform = float('inf')
        final = float('-inf')
        lens_stock = {f: 0.0 for f in K.FOOTS}
    ok_stock = bool(Q and Q > 0)
    ok_dep = bool(d_req <= dm)
    residual = 0.0                                  # one-to-one ledger by construction
    ok_led = bool(ok_stock and d_req <= dm and final >= 0.0 and abs(residual) <= 1e-12 * max(d_req, 1e-300))
    ok_dens = bool(final >= 0.0)
    ok_copy = bool(ok_stock and abs(residual) <= 1e-12 * max(d_req, 1e-300))
    rec = dict(tag=tag, name=name, stock=Q, note=note, measured=measured,
               d_req=d_req, d_req_uniform=d_req_uniform, final_density=final,
               lens_stock_Mb=lens_stock,
               C1_stock=ok_stock, C2_depletion=ok_dep, C3_ledger=ok_led,
               C4_once=ok_copy, C5_spatial=None, C6_ceiling=None)
    cand.append(rec)

row('D0', 'record debit shell 1.0-3.5 x_ta', shell_stock['stock'], 'RGK1 M3; constant beyond x_ta')
row('D1', 'low-mass field log10 M_b < 10.0', 1.0 - mf['F_cut10'], 'mass function, outside the four bins')
row('D2', 'massive regions log10 M_b >= 11.3', mf['w_ge_11p3'], 'mass function; charge-poor above the f=1 crossing')
row('D3', 'union outside the four W1 bins', 1.0 - mf['S'], 'mass function 1 - S')
row('D4', 'FDP1 outside field A = 1 - F', ceil['A'],
    'FDP1 accounting; NOT disjoint: it contains [10, %.9f)' % mf['lg_min_region'])
row('D5', 'any other committed population', 0.0, 'none found in the record (SOURCES.md)')

sp = K.spatial(mf, ceil)
P('  spatial (uniform-field model): shell multiplicity = %.9f; per-shell withdrawal / outside charge = %.9f;'
  % (sp['shell_multiplicity'], sp['per_shell_over_outside']))
P('    total withdrawal / fair local charge = %.9f; / outside local charge = %.9f; record local clause = %.9f'
  % (sp['withdrawal_over_fair'], sp['withdrawal_over_outside'], sp['record_local_clause']))
P('    summed-volume coverage = %.9f = %.3f%% (record 93.1%%)' % (sp['coverage'], 100 * sp['coverage']))
ok_spatial = bool(sp['per_shell_over_outside'] <= 1.0 and sp['withdrawal_over_outside'] <= 1.0)
P('')
P('  %-4s %-40s %14s %10s %10s %10s %5s %7s %7s' % ('id', 'population', 'stock', 'd_req', 'final', 'lens M_b', 'meas', 'C1-C5', 'C6'))
APPLIC = ceil['selected']
for r in cand:
    r['C5_spatial'] = ok_spatial
    r['C6_ceiling'] = bool(APPLIC >= mm['canonical'] and APPLIC >= mm['alt'])
    passed = all([r['C1_stock'], r['C2_depletion'], r['C3_ledger'], r['C4_once'], r['C5_spatial'], r['C6_ceiling']])
    r['passes_all'] = passed
    P('  %-4s %-40s %14.9f %10s %10s %10.4f %5s %7s %7s'
      % (r['tag'], r['name'], r['stock'],
         ('%.6f' % r['d_req']) if math.isfinite(r['d_req']) else 'inf',
         ('%.6f' % r['final_density']) if math.isfinite(r['final_density']) else '-inf',
         r['lens_stock_Mb']['canonical'],
         'yes' if r['measured'] is not None else 'none',
         ''.join('Y' if r[k] else 'n' for k in ('C1_stock', 'C2_depletion', 'C3_ledger', 'C4_once', 'C5_spatial')),
         'Y' if r['C6_ceiling'] else 'n'))
    P('        %s' % r['note'])
P('  lens M_b = the candidate stock per lens carrying the K3 debit X M_b: Q_don x X / S (M_b units, canonical footing).')
P('  d_req = d_tab / Q_don (the table demand); for the uniform K3 debit 1.0 x S the value is d_uniform/Q_don = %.9f (D1).'
  % (mf['S'] / (1.0 - mf['F_cut10'])))
RES['candidates'] = dict(rows=cand, d_max=dm, spatial=sp, passes_all=[r['tag'] for r in cand if r['passes_all']])

# ---------------------------------------------------------------- the invariant
P('')
P('=' * 104)
P('S7 — THE INVARIANT (the shear-independent recipient population demand at z = 0.3)')
P('=' * 104)
P('  For any donor outside a recipient population R with cold-charge fraction F_R, stock Q <= 1 - F_R')
P('  and depletion d in (0, 1] (nonnegative final density), a per-recipient addition m requires')
P('')
P('        m F_R  <=  d Q  <=  1 - F_R      ==>      m <= (1 - F_R)/F_R .')
P('')
P('  The demand m F_R at z = 0.3 is fixed by the population accounting alone; no donor inventory')
P('  changes it, and d <= 1 is the nonnegativity bound. The ceiling is therefore an identity:')
P('    universal recipients  F_R = F = %.16f -> m <= %.16f  (proved; cannot be lifted by any donor)'
  % (ceil['F'], ceil['universal']))
P('    W1 four-bin recipients F_R = S = %.16f -> m <= (1 - F_cut10)/S = %.16f (record Supply.lean)'
  % (mf['S'], ceil['selected']))
P('    all non-recipient charge  F_R = S -> m <= (1 - S)/S = %.16f' % ceil['all_outside'])
P('  The W1 table exists only on 10 <= log10 M_b < 11.3 (compensated.json): the NEW reading applies')
P('  (selected). The 0.78004 ceiling is proved and is NOT the W1 table\'s ceiling: it is the ceiling')
P('  of the universal reading, which the table does not perform. The record\'s own Supply.lean uses S,')
P('  not F, for the global supply clause and passes at m = 1 (%.6f <= %.6f).'
  % (mf['S'], 1.0 - mf['F_cut10']))
P('  At the frozen K3 debit (X M_b per lens, row 1-3 amount) the demand is 1.0 x S = %.9f.' % mf['S'])
RES['invariant'] = dict(universal_recipients=dict(F_R=ceil['F'], ceiling=ceil['universal']),
                        w1_recipients=dict(F_R=mf['S'], ceiling=ceil['selected'],
                                           inequality='m S <= 1 - F_cut10'),
                        all_outside=dict(ceiling=ceil['all_outside']),
                        statement='m F_R <= d Q <= 1 - F_R  ==>  m <= (1 - F_R)/F_R')

# ---------------------------------------------------------------- FDP1 context
P('')
P('=' * 104)
P('S8 — THE FDP1 CONTEXT: is the same-size demand already payable at z = 0.3 in the record model?')
P('=' * 104)
for f in K.FOOTS:
    E = zs[f]['z03']['E']
    D3 = zs[f]['z03']['D']
    P('  [%-9s] E = %.16f vs d_tab = %.16f -> d_tab/E = %.9f; D(z=0.3) = E/A = %.9f < 1 -> payable; d_tab/A = %.9f'
      % (f, E, d_tab, d_tab / E, D3, d_tab / ceil['A']))
    P('             FDP1 at z = 0: D = %.9f > 1 -> %s' % (zs[f]['z0']['D'], zs[f]['word_feasible']))
P('  D = E/A is a DEMAND ratio (how much of A Model U\'s own excess would use), not a measured')
P('  depletion of any population; it is recorded here as context only and is not eligible for C2.')
RES['fp1_context'] = dict(rows={f: dict(E=zs[f]['z03']['E'], D=zs[f]['z03']['D'], d_tab_over_E=d_tab / zs[f]['z03']['E'],
                                       d_req_over_A=d_tab / ceil['A']) for f in K.FOOTS},
                          z0_D={f: zs[f]['z0']['D'] for f in K.FOOTS})

# ---------------------------------------------------------------- the word
P('')
P('=' * 104)
P('S9 — THE WORD (mechanical: section 5 of FROZEN_CRITERIA.md)')
P('=' * 104)
measured = [r['tag'] for r in cand if r['measured'] is not None and r['passes_all']]
applicable = APPLIC
binds = bool(applicable < mm['canonical'] or applicable < mm['alt'])
if measured:
    word = 'DONOR FOUND'
elif binds:
    word = 'NO-GO'
else:
    word = 'OPEN'
P('  candidates with a committed MEASURED depletion passing C1-C6: %s' % (', '.join(measured) if measured else 'NONE'))
P('  applicable ceiling (selected) = %.16f vs m_min = %.12f / %.12f -> %s'
  % (applicable, mm['canonical'], mm['alt'], 'BELOW m_min (NO-GO)' if binds else 'ABOVE m_min (no supply ceiling)'))
P('  conditional donors (pass C1-C5 with a bound, no measurement): %s'
  % (', '.join(r['tag'] for r in cand if r['passes_all']) if any(r['passes_all'] for r in cand) else 'NONE'))
P('')
P('  WORD: %s' % word)
if word == 'OPEN':
    d1 = next(r for r in cand if r['tag'] == 'D1')
    d2 = next(r for r in cand if r['tag'] == 'D2')
    d3 = next(r for r in cand if r['tag'] == 'D3')
    P('  exact missing datum: a committed MEASURED depletion for a disjoint donor population outside')
    P('  the W1 four intervals, at or above the thresholds d >= %.6f (D1), %.6f (D2), %.6f (D3)' % (d1['d_req'], d2['d_req'], d3['d_req']))
    P('  at the frozen demand d_tab = %.9f (or %.6f for the uniform K3 debit 1.0 x S), plus the' % (d_tab, d_uniform))
    P('  transport (signed flux) that moves the charge into each lens. The record holds no such measurement.')
RES['words'] = dict(word=word, measured=measured, applicable_ceiling=applicable,
                    binds=binds, m_min=mm,
                    conditional_donors=[r['tag'] for r in cand if r['passes_all']],
                    missing_datum=('a committed measured depletion for a disjoint donor population '
                                   'outside the W1 four intervals, with d >= d_req per candidate, '
                                   'plus the transport flux; the record holds no such measurement'))

P('')
P('QW5_DONOR inventory done (%.1f s).' % (time.time() - T0))
P(K.TERMINATION)
K.json_dump(K.LANE / 'QW5_DONOR_results.json', RES)
(K.LANE / 'QW5DN_INVENTORY.out').write_text('\n'.join(LOG) + '\n')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
