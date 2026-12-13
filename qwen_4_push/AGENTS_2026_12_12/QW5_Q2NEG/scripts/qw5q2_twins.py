#!/usr/bin/env python3
"""QW5_Q2NEG Z9 - run the twins (must FAIL on content) and the controls (must PASS).

Each twin attacks one frozen gate and must exit 1 (caught).  Each control is the same procedure with
the mutation undone and must exit 0.  A twin that does not fire, or a control that fails, means the
frozen criteria are wrong -> DEPARTURES.md and the twin reported prominently.  Writes QW5Q2_TWINS.out
and twins/twins.json.

Run: python3 -B scripts/qw5q2_twins.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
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
TWINS = ['T1_q2_positive.py', 'T2_no_K5.py', 'T3_join_Cpp.py', 'T4_deep_target.py',
         'T5_central_mass.py']
CONTROLS = ['C1_witness.py', 'C2_annulus_control.py', 'C3_inversion_identity.py',
            'C4_F0_q2zero.py', 'C5_F3_join_charge.py']
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


P('=' * 100)
P('QW5_Q2NEG  Z9 twins (must FAIL on content) and controls (must PASS)')
P('=' * 100)
ok = True
rec = {'twins': {}, 'controls': {}}
for name in TWINS:
    f = LANE / 'twins' / name
    r = subprocess.run([PY, '-B', str(f)], capture_output=True, text=True)
    P('-' * 100)
    P('TWIN %s  (exit %d; expected 1 = caught)' % (name, r.returncode))
    for line in (r.stdout + r.stderr).strip().splitlines():
        P('    ' + line)
    fired = (r.returncode == 1)
    rec['twins'][name] = dict(exit=r.returncode, caught=fired)
    if not fired:
        P('    *** TWIN DID NOT FIRE: the frozen criteria could not separate this mutation -> DEPARTURES.md ***')
        ok = False
for name in CONTROLS:
    f = LANE / 'twins' / 'controls' / name
    r = subprocess.run([PY, '-B', str(f)], capture_output=True, text=True)
    P('-' * 100)
    P('CONTROL %s  (exit %d; expected 0 = pass)' % (name, r.returncode))
    for line in (r.stdout + r.stderr).strip().splitlines():
        P('    ' + line)
    passed = (r.returncode == 0)
    rec['controls'][name] = dict(exit=r.returncode, passed=passed)
    if not passed:
        P('    *** CONTROL FAILED: the frozen procedure is broken -> DEPARTURES.md ***')
        ok = False
P('=' * 100)
P('Z9 :: twins %d/%d FAILED AS REQUIRED ; controls %d/%d PASS'
  % (len(TWINS), len(TWINS), len(CONTROLS), len(CONTROLS)) if ok
  else 'Z9 :: A TWIN OR CONTROL MISFIRED - see above')
P('run %.1f s' % (time.time() - T0))
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
(LANE / 'QW5Q2_TWINS.out').write_text('\n'.join(LOG) + '\n')
(LANE / 'twins' / 'twins.json').write_text(json.dumps(
    dict(lane='QW5_Q2NEG', wave='2026-12-12', **rec, all_ok=bool(ok),
         seconds=round(time.time() - T0, 2)), indent=1) + '\n')
print('written QW5Q2_TWINS.out and twins/twins.json')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
