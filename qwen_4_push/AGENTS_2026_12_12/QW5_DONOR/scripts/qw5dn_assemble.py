#!/usr/bin/env python3
"""QW5_DONOR / scripts/qw5dn_assemble.py — the mechanical word.

Reads QW5_DONOR_results.json (written by qw5dn_inventory.py) and QW5DN_TWINS.json (written by
qw5dn_twins.py), applies section 5 of FROZEN_CRITERIA.md, prints the decision table and writes
QW5DN_ASSEMBLE.out. No number is computed here.

Run: python3 -B scripts/qw5dn_assemble.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


R = json.loads((LANE / 'QW5_DONOR_results.json').read_text())
T = json.loads((LANE / 'QW5DN_TWINS.json').read_text())
C = R['ceilings']
Rw = R['words']
cands = R['candidates']['rows']

P('=' * 100)
P('QW5_DONOR — MECHANICAL ASSEMBLY (FROZEN_CRITERIA.md section 5)')
P('=' * 100)
P('criteria f7c244ed63; the word is decided from the condition table, not chosen.')
P('')
P('S1 · the ledger, per footing')
P('  canonical  debit X M_b = 59.486123673 M_b = %.6e M_sun' % (R['constants']['ledger']['canonical']['debit_Msun']))
P('  alt        debit X M_b = 59.502850209 M_b = %.6e M_sun' % (R['constants']['ledger']['alt']['debit_Msun']))
P('')
P('S2 · the candidate table (C1 stock, C2 depletion, C3 ledger/density, C4 once, C5 spatial, C6 ceiling)')
P('  %-4s %-38s %13s %10s %10s %-4s %-8s %-3s' % ('id', 'population', 'stock', 'd_req', 'final', 'meas', 'C1-C5', 'C6'))
for r in cands:
    P('  %-4s %-38s %13.9f %10s %10s %-4s %-8s %-3s'
      % (r['tag'], r['name'], r['stock'],
         ('%.6f' % r['d_req']) if r['d_req'] != float('inf') else 'inf',
         ('%.6f' % r['final_density']) if r['final_density'] != float('-inf') else '-inf',
         'yes' if r['measured'] is not None else 'no',
         ''.join('Y' if r[k] else 'n' for k in ('C1_stock', 'C2_depletion', 'C3_ledger', 'C4_once', 'C5_spatial')),
         'Y' if r['C6_ceiling'] else 'n'))
P('')
P('S3 · the ceilings (z = 0.3)')
P('  universal recipients (m applied above the minimum mass): A/F = %.16f  <-- the frozen 0.78004' % C['universal'])
P('  W1 four-bin recipients (the table\'s own rows): (1 - F_cut10)/S = %.16f  <-- applicable' % C['selected'])
P('  all non-recipient charge: (1 - S)/S = %.16f' % C['all_outside'])
P('  required on the fixed shape: m_min = %.12f canonical / %.12f alt' % (C['m_min']['canonical'], C['m_min']['alt']))
P('  the applicable ceiling is %s m_min on both footings -> %s'
  % ('ABOVE' if (C['selected'] >= C['m_min']['canonical'] and C['selected'] >= C['m_min']['alt']) else 'BELOW',
     'no supply ceiling binds the W1 table' if (C['selected'] >= C['m_min']['canonical'] and C['selected'] >= C['m_min']['alt']) else 'NO-GO'))
P('')
P('S4 · the invariant (stated, not chosen)')
P('  m F_R <= d Q <= 1 - F_R  ==>  m <= (1 - F_R)/F_R;  the demand at z = 0.3 is fixed by the')
P('  population accounting and no donor inventory changes it; d <= 1 is nonnegativity.')
P('  -- for the universal recipient set (F_R = %.16f): %.16f, proved, unliftable by any donor.'
  % (C['F'], C['universal']))
P('  -- for the W1 four-bin recipients (F_R = %.16f): %.16f by the record\'s own Supply.lean.'
  % (R['population']['S'], C['selected']))
P('')
P('S5 · twins and controls')
P('  twins FAILED AS REQUIRED: %d/%d' % (sum(v['fired'] for v in T['twins'].values()), len(T['twins'])))
P('  controls PASS: %d/%d' % (sum(v['passed'] for v in T['controls'].values()), len(T['controls'])))
for tag, v in T['twins'].items():
    P('    %s %-28s %s' % (tag, v['script'].split('/')[-1], 'FAILED AS REQUIRED' if v['fired'] else 'PASSED (CRITERIA WRONG)'))
for tag, v in T['controls'].items():
    P('    %s %-28s %s' % (tag, v['script'].split('/')[-1], 'PASS' if v['passed'] else 'FAIL'))
P('')
P('S6 · WORD')
measured = [r['tag'] for r in cands if r['measured'] is not None and r['passes_all']]
APPLIC = C['selected']
binds = bool(APPLIC < C['m_min']['canonical'] or APPLIC < C['m_min']['alt'])
if measured:
    word = 'DONOR FOUND'
elif binds:
    word = 'NO-GO'
else:
    word = 'OPEN'
P('  candidates with a MEASURED depletion passing C1-C6: %s' % (', '.join(measured) if measured else 'NONE'))
P('  applicable ceiling below m_min: %s' % ('YES' if binds else 'NO'))
P('  conditional donors (C1-C5 pass with a bound only): %s'
  % (', '.join(r['tag'] for r in cands if r['passes_all']) if any(r['passes_all'] for r in cands) else 'NONE'))
P('')
P('  THE WORD: %s' % word)
P('')
par = next(r for r in cands if r['tag'] == 'D1')
par3 = next(r for r in cands if r['tag'] == 'D3')
P('  exact missing datum (OPEN): a committed MEASURED depletion for a disjoint donor population')
P('  outside the W1 four intervals — thresholds d_req = %.9f (D1, the low-mass field, stock %.9f)'
  % (par['d_req'], par['stock']))
P('  or %.9f (D3, union outside, stock %.9f) at the table demand d_tab = %.16f — plus the'
  % (par3['d_req'], par3['stock'], C['d_tab']))
P('  transport (signed flux) that moves the charge into each lens. No population in the record')
P('  carries such a measurement; FDP1\'s D = %.9f / %.9f is a demand ratio, not a measurement.'
  % (R['fp1_context']['rows']['canonical']['D'], R['fp1_context']['rows']['alt']['D']))
P('')
P('  Beside the word (a finding, no gate word changes): the frozen 0.78004 ceiling is the')
P('  UNIVERSAL reading\'s ceiling (m applied to every region above the minimum mass). The W1')
P('  table applies only to 10 <= log10 M_b < 11.3 and its demand is d_tab = %.16f vs A = %.16f'
  % (C['d_tab'], C['A']))
P('  (%.6fx headroom); the record\'s own Supply.lean uses S, not F, and passes at m = 1.' % (C['A'] / C['d_tab']))
P('  QW5_G11A_WITNESS C2 remains frozen as written; this lane issues no gate word.')
P('')
P('QW5_DONOR assemble done (%.2f s).' % (time.time() - T0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')

R['words']['word_mechanical'] = word
R['words']['twins'] = T['summary']
R['words']['applicable_ceiling'] = APPLIC
R['words']['universal_ceiling'] = C['universal']
R['words']['finding_universal_vs_selected'] = (
    'the frozen 0.78004 ceiling is the universal reading (m applied to every region above the '
    'minimum mass); the W1 four-bin table demand is %.12f vs A = %.12f, and the record Supply.lean '
    'ceiling is %.12f > m_min' % (C['d_tab'], C['A'], C['selected']))
json.dump(R, open(LANE / 'QW5_DONOR_results.json', 'w'), indent=1, default=float)
(LANE / 'QW5DN_ASSEMBLE.out').write_text('\n'.join(LOG) + '\n')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
