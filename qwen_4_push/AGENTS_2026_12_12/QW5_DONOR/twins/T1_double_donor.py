#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): count the donor twice — delivered = 2 x debit.

The C3/C4 ledger rule fires: |residual| <= 1e-12 * sum(delivered) is violated by +1.0 of the
total. A twin that passes means the criteria are wrong.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qw5dn_common as K

mf = K.mass_fractions()
d_tab = float(np.dot(K.ROWS, np.array(mf['bins'])))
delivered = 2.0 * d_tab          # the mutation: the phantom counted twice
debit = d_tab
residual = delivered - debit
ok = abs(residual) <= 1e-12 * abs(delivered)
print('T1 double donor: delivered %.12f, debit %.12f, residual %.12f (of the total cosmic charge)' % (delivered, debit, residual))
print('T1 C3/C4 rule fires (residual/delivered = %.9f): %s'
      % (residual / delivered, 'FAILED AS REQUIRED' if not ok else 'PASSED (CRITERIA WRONG)'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
