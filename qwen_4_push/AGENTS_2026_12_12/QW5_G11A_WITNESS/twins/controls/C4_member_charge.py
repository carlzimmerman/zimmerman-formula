#!/usr/bin/env python3
"""CONTROL C4 (must PASS): the member's charge at the record's shell edges equals Q_rec
(max |dev| <= 1e-5), so the member's perturbation IS the record's table.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5gw_common as K

ok = True
for key in K.KEYS:
    mf = K.member_field(key)
    cf = mf['cf']
    u = np.array([0.12, 0.20, 0.30, 0.42, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20, 3.00, 4.00]) * cf['x_ta']
    dev = float(np.max(np.abs(mf['Q'](u) - cf['Q'](u))))
    ok &= dev <= 1e-5
    print('CONTROL C4 %-12s max|Q_member - Q_rec| at the 12 edges = %.2e -> %s'
          % (key, dev, 'PASS' if dev <= 1e-5 else 'FAIL'))
print('CONTROL C4: %s' % ('PASS 6/6' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
