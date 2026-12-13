#!/usr/bin/env python3
"""QW5_INNER_MATCH C11 - run the twins (must FAIL on content) and the controls (must PASS).

Each twin attacks one frozen gate and must exit 1 (caught).  Each control is the same procedure with the
mutation undone and must exit 0.  A twin that does not fire, or a control that fails, means the frozen
criteria are wrong -> DEPARTURES.md.  Writes QW5IM_TWINS.out.

Run: python3 -B scripts/qw5im_twins.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import subprocess
import sys
import time
from pathlib import Path

T0 = time.time()
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
PY = sys.executable
TWINS = ['T1_q2_softened.py', 'T2_join_at_012.py', 'T3_record_cusp.py', 'T4_c2_positive.py']
CONTROLS = ['C1_canonical_gates.py', 'C2_annulus_reproduction.py', 'C3_inversion_identity.py']
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


P('=' * 100)
P('QW5_INNER_MATCH  C11 twins (must FAIL on content) and controls (must PASS)')
P('=' * 100)
ok = True
for name in TWINS:
    f = LANE / 'twins' / name
    r = subprocess.run([PY, '-B', str(f)], capture_output=True, text=True)
    P('-' * 100)
    P('TWIN %s  (exit %d; expected 1 = caught)' % (name, r.returncode))
    for line in (r.stdout + r.stderr).strip().splitlines():
        P('    ' + line)
    if r.returncode != 1:
        P('    *** TWIN DID NOT FIRE: the frozen criteria could not separate this mutation -> DEPARTURES.md ***')
        ok = False
for name in CONTROLS:
    f = LANE / 'twins' / 'controls' / name
    r = subprocess.run([PY, '-B', str(f)], capture_output=True, text=True)
    P('-' * 100)
    P('CONTROL %s  (exit %d; expected 0 = pass)' % (name, r.returncode))
    for line in (r.stdout + r.stderr).strip().splitlines():
        P('    ' + line)
    if r.returncode != 0:
        P('    *** CONTROL FAILED: the frozen procedure is broken -> DEPARTURES.md ***')
        ok = False
P('=' * 100)
P('C11 :: twins %d/%d FAILED AS REQUIRED ; controls %d/%d PASS'
  % (sum(1 for _ in TWINS), len(TWINS), sum(1 for _ in CONTROLS), len(CONTROLS))
  if ok else 'C11 :: A TWIN OR CONTROL MISFIRED - see above')
P('run %.1f s' % (time.time() - T0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
(LANE / 'QW5IM_TWINS.out').write_text('\n'.join(LOG) + '\n')
print('written QW5IM_TWINS.out')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
