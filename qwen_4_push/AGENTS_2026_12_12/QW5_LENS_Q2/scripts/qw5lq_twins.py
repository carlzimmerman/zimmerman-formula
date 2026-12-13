#!/usr/bin/env python3
"""QW5_LENS_Q2 · twins (must FAIL on content) and controls (must PASS): driver.

Each twin attacks one frozen gate and must exit 1 (caught); a twin that does not fire means the frozen
criteria cannot separate the mutation and the affected word becomes NOT EVALUATED (DEPARTURES.md).  Each
control is the same physics with the mutation undone and must exit 0.

Writes QW5LQ_TWINS.out and QW5LQ_twins.json.

Run: python3 -B scripts/qw5lq_twins.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import subprocess
import sys
import time
from pathlib import Path

T0 = time.time()
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
PY = sys.executable
TWINS = ['T1_drop_lambda.py', 'T2_flip_lambda.py', 'T3_salpeter_for_chabrier.py', 'T4_carrier_for_charge.py']
CONTROLS = ['C1_construction.py', 'C2_projection.py', 'C3_lambda_background.py', 'C4_data_read.py',
            'C5_baseline.py']
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


P('=' * 118)
P('QW5_LENS_Q2  twins (must FAIL on content) and controls (must PASS)')
P('=' * 118)
tally = dict(twins={}, controls={})
ok = True
for name in TWINS:
    f = LANE / 'twins' / name
    r = subprocess.run([PY, '-B', str(f)], capture_output=True, text=True)
    P('-' * 118)
    P('TWIN %s  (exit %d; expected 1 = caught)' % (name, r.returncode))
    for line in (r.stdout + r.stderr).strip().splitlines():
        P('    ' + line)
    tally['twins'][name] = int(r.returncode)
    if r.returncode != 1:
        P('    *** TWIN DID NOT FIRE: the frozen criteria could not separate this mutation -> DEPARTURES.md ***')
        ok = False
for name in CONTROLS:
    f = LANE / 'twins' / 'controls' / name
    r = subprocess.run([PY, '-B', str(f)], capture_output=True, text=True)
    P('-' * 118)
    P('CONTROL %s  (exit %d; expected 0 = pass)' % (name, r.returncode))
    for line in (r.stdout + r.stderr).strip().splitlines():
        P('    ' + line)
    tally['controls'][name] = int(r.returncode)
    if r.returncode != 0:
        P('    *** CONTROL FAILED: implementation error -> the lane stops, DEPARTURES.md ***')
        ok = False
nT = sum(1 for v in tally['twins'].values() if v == 1)
nC = sum(1 for v in tally['controls'].values() if v == 0)
P('=' * 118)
P('TALLY  twins caught %d/%d ; controls pass %d/%d ; run %.1f s -> %s'
  % (nT, len(TWINS), nC, len(CONTROLS), time.time() - T0, 'OK' if ok else 'CRITERIA WRONG / LANE STOPS'))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
(LANE / 'QW5LQ_TWINS.out').write_text('\n'.join(LOG) + '\n')
(LANE / 'QW5LQ_twins.json').write_text(json.dumps(dict(lane='QW5_LENS_Q2', part='twins', tally=tally,
                                                       twins_caught=nT, controls_pass=nC, ok=bool(ok),
                                                       seconds=round(time.time() - T0, 2),
                                                       termination='qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.'),
                                                  indent=1) + '\n')
print('written QW5LQ_TWINS.out and QW5LQ_twins.json')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
