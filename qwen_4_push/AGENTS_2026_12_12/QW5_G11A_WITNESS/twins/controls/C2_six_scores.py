#!/usr/bin/env python3
"""CONTROL C2 (must PASS): the six compensated scores of ONE_SHOT.md reproduced from the
record's own table, within 1e-3, all six passing.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5gw_common as K

S = json.loads((Path(__file__).resolve().parents[2] / 'QW5GW_SCORE.json').read_text())
ok = True
for key in K.KEYS:
    r = S['C1']['rows'][key]
    hit = abs(r['chi2'] - K.ONE_SHOT[key]) <= 1e-3
    ok &= hit and r['passed']
    print('CONTROL C2 %-12s chi2 %.4f vs ONE_SHOT %.3f (%s) max|z| %.4f -> %s'
          % (key, r['chi2'], K.ONE_SHOT[key], 'MATCH' if hit else 'DIFF', r['maxz'],
             'PASS' if (hit and r['passed']) else 'FAIL'))
print('CONTROL C2: %s' % ('PASS 6/6' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
