#!/usr/bin/env python3
"""QW5_G11A_WITNESS / scripts/qw5gw_twins.py — run the five twins (each must FAIL on content)
and the four controls (each must PASS).

Run: python3 -B scripts/qw5gw_twins.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
PY = sys.executable
T0 = time.time()
LOG = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


TWINS = [('T1', 'twins/T1_phantom_twice.py'), ('T2', 'twins/T2_unmatch_donor.py'),
         ('T3', 'twins/T3_negative_density.py'), ('T4', 'twins/T4_R3_masquerade.py'),
         ('T5', 'twins/T5_doubled_sweep.py')]
CONTROLS = [('C1', 'twins/controls/C1_machinery.py'), ('C2', 'twins/controls/C2_six_scores.py'),
            ('C3', 'twins/controls/C3_rule6_arithmetic.py'), ('C4', 'twins/controls/C4_member_charge.py')]

P('=' * 100)
P('QW5_G11A_WITNESS  twins (must FAIL on content) and controls (must PASS)')
P('=' * 100)
res = {'twins': {}, 'controls': {}}
ok_twins = True
for tag, rel in TWINS:
    r = subprocess.run([PY, '-B', str(LANE / rel)], capture_output=True, text=True)
    out = (r.stdout + r.stderr).strip()
    fired = 'FAILED AS REQUIRED' in out
    ok_twins &= fired and r.returncode == 0
    res['twins'][tag] = dict(script=rel, exit=r.returncode, fired=bool(fired), output=out)
    P('')
    P('[%s] %s' % (tag, rel))
    P(out)
    P('    -> %s' % ('FAILED AS REQUIRED' if fired else 'PASSED (CRITERIA WRONG)'))
ok_controls = True
for tag, rel in CONTROLS:
    r = subprocess.run([PY, '-B', str(LANE / rel)], capture_output=True, text=True)
    out = (r.stdout + r.stderr).strip()
    passed = ('CONTROL %s: PASS' % tag) in out and r.returncode == 0
    ok_controls &= passed
    res['controls'][tag] = dict(script=rel, exit=r.returncode, passed=bool(passed), output=out)
    P('')
    P('[%s] %s' % (tag, rel))
    P(out)
    P('    -> %s' % ('PASS' if passed else 'FAIL'))
P('')
P('=' * 100)
P('twins failing as required: %d/%d ; controls passing: %d/%d'
  % (sum(v['fired'] for v in res['twins'].values()), len(TWINS),
     sum(v['passed'] for v in res['controls'].values()), len(CONTROLS)))
res.update(lane='QW5_G11A_WITNESS', section='twins', wave='2026-12-12',
           twins_all_fired=bool(ok_twins), controls_all_passed=bool(ok_controls),
           seconds=round(time.time() - T0, 1))
(LANE / 'QW5GW_TWINS.json').write_text(json.dumps(res, indent=1) + '\n')
(LANE / 'QW5GW_TWINS.out').write_text('\n'.join(LOG) + '\n')
P('written QW5GW_TWINS.json and QW5GW_TWINS.out')
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
OUT = LANE / 'QW5GW_TWINS.out'
OUT.write_text('\n'.join(LOG) + '\n')
('\n'.join(LOG) + '\n')

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
