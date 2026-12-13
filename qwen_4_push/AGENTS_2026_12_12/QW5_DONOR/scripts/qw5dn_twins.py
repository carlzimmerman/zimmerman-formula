#!/usr/bin/env python3
"""QW5_DONOR / scripts/qw5dn_twins.py — run the five twins (each must FAIL on content) and
the six controls (each must PASS).

Run: python3 -B scripts/qw5dn_twins.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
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


TWINS = [('T1', 'twins/T1_double_donor.py'), ('T2', 'twins/T2_unmatch_debit.py'),
         ('T3', 'twins/T3_negative_density.py'), ('T4', 'twins/T4_self_supply.py'),
         ('T5', 'twins/T5_universal_count.py')]
CONTROLS = [('K1', 'twins/controls/K1_record_supply.py'), ('K2', 'twins/controls/K2_k3_stock.py'),
            ('K3', 'twins/controls/K3_debit.py'), ('K4', 'twins/controls/K4_population.py'),
            ('K5', 'twins/controls/K5_fdp1_numbers.py'), ('K6', 'twins/controls/K6_fdp1_audit.py')]

P('=' * 100)
P('QW5_DONOR  twins (must FAIL on content) and controls (must PASS)')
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
P('TWINS: %d/%d FAILED AS REQUIRED; CONTROLS: %d/%d PASS (%.1f s)'
  % (sum(v['fired'] for v in res['twins'].values()), len(TWINS),
     sum(v['passed'] for v in res['controls'].values()), len(CONTROLS), time.time() - T0))
P('QW5_DONOR twins done.')
P('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
res['summary'] = dict(twins_failed_as_required=bool(ok_twins), controls_pass=bool(ok_controls))
(LANE / 'QW5DN_TWINS.out').write_text('\n'.join(LOG) + '\n')
json.dump(res, open(LANE / 'QW5DN_TWINS.json', 'w'), indent=1, default=float)
sys.exit(0 if (ok_twins and ok_controls) else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
