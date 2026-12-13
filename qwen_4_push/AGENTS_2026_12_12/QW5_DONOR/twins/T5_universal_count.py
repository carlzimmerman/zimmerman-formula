#!/usr/bin/env python3
"""TWIN T5 (must FAIL on content): count the whole population above the minimum mass as
recipients — the universal reading, m applied to F rather than to the four-bin S.

The C3 clause fires: the required depletion of A is F/A = 1.2820 > 1, so the final density is
negative; equivalently the demand 0.90 F exceeds A by 1.1538x. A twin that passes means the
criteria are wrong.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qw5dn_common as K

F = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['F_ta'])
A = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['A'])
d_req = F / A                     # the mutation: the universal demand against the same A
final = 1.0 - d_req
over90 = 0.90 * F / A
ok = (d_req <= 1.0) and (final >= 0.0) and (over90 <= 1.0)
print('T5 universal recipient count: demand/stock = %.12f, final = %.12f, 0.90 F / A = %.9f' % (d_req, final, over90))
print('T5 C3 rule fires (d_req > 1 and 0.90 F > A): %s'
      % ('FAILED AS REQUIRED' if not ok else 'PASSED (CRITERIA WRONG)'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
