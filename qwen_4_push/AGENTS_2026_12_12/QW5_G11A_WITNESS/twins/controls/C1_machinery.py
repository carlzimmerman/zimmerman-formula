#!/usr/bin/env python3
"""CONTROL C1 (must PASS): the record machinery reproduced and the six scores from the
record's own table. Reads the lane's committed score capture/JSON (no re-run needed here).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5gw_common as K

S = json.loads((Path(__file__).resolve().parents[2] / 'QW5GW_SCORE.json').read_text())
ok = bool(S['control_machinery']) and bool(S['control_record_table'])
print('CONTROL C1 machinery rebuild: %s; record table 6/6: %s; base chi2 (variants.json): %s'
      % (S['control_machinery'], S['control_record_table'],
         {k: K.VARIANTS[k]['base']['chi2'] for k in K.KEYS}))
print('CONTROL C1: %s' % ('PASS' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
