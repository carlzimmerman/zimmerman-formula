#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): allow negative density — run the universal demand at
d = F/A = 1.2820 > 1, the depletion that would be needed to pay m F from the whole A.

The C3 nonnegativity clause fires: final density fraction 1 - d = -0.2820 < 0. A twin that
passes means the criteria are wrong.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qw5dn_common as K

F = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['F_ta'])
A = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['A'])
d = F / A                         # the mutation: the universal reading's required depletion
final = 1.0 - d
ok = final >= 0.0
print('T3 negative density: d = F/A = %.12f, final density fraction = %.12f' % (d, final))
print('T3 C3 nonnegativity rule fires (final < 0): %s'
      % ('FAILED AS REQUIRED' if not ok else 'PASSED (CRITERIA WRONG)'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
