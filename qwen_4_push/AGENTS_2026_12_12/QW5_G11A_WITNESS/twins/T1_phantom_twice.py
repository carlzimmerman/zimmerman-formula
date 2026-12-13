#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): count the phantom twice — delivered = 2 x brought.

The C3(a) ledger rule fires: |residual| <= 1e-12 * sum(delivered) is violated by +1.0 of the
total. A twin that passes means the criteria are wrong.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qw5gw_common as K

key = 'c|canonical'
mf = K.member_field(key)
cf = mf['cf']
x = cf['x_ta']
pos = float(mf['Q'](np.array([0.80 * x]))[0] - cf['M3'](0.80 * x))
delivered = 2.0 * pos          # the mutation
debit = pos
residual = delivered - debit
ok = abs(residual) <= 1e-12 * abs(delivered)
print('T1 double phantom: delivered %.9f M_b, debit %.9f M_b, residual %.9f M_b' % (delivered, debit, residual))
print('T1 C3(a) rule fires (residual/pos = %.6f): %s' % (residual / pos, 'FAILED AS REQUIRED' if not ok else 'PASSED (criteria wrong?)'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
