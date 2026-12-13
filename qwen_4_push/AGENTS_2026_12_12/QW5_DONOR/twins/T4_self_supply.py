#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): self-supply — use the record's own debit shell
1.0-3.5 x_ta as the donor.

The C1/C3 clauses fire: the K3 stock is M3(3.5 x_ta) - M3(1.0 x_ta) = 0.000000 M_b, so the
required depletion is infinite and the final density is unbounded below. A twin that passes
means the criteria are wrong.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qw5dn_common as K

mf = K.mass_fractions()
d_tab = float(np.dot(K.ROWS, np.array(mf['bins'])))
st = K.shell_stock('canonical')
Q = st['stock']                   # the mutation: the record's own shell as the donor
ok_stock = Q > 0.0
d_req = (d_tab / Q) if ok_stock else float('inf')
final = 1.0 - d_req
ok = ok_stock and (d_req <= 1.0) and (final >= 0.0)
print('T4 self-supply: shell stock %.12f M_b, d_req %s, final %s'
      % (Q, ('%.9f' % d_req) if ok_stock else 'inf', ('%.9f' % final) if ok_stock else '-inf'))
print('T4 C1/C3 rule fires (stock = 0, no nonnegative debit possible): %s'
      % ('FAILED AS REQUIRED' if not ok else 'PASSED (CRITERIA WRONG)'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
