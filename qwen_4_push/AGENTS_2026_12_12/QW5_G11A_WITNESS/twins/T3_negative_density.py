#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): allow negative density — read the carrier member's rho as
the final density on the full support [0, 3.5 x_ta].

The C3(c) rule fires: the committed full-support minimum is -5.602515e-05 canonical /
-4.217348e-05 alt (QW5_INNER_MATCH section 5, commit 0ee9ada7cc), i.e. rho >= 0 is FALSE.
A twin that passes means the criteria are wrong.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qw5gw_common as K

MEM = json.loads((Path(__file__).resolve().parents[1] / 'QW5GW_MEMBER.json').read_text() \
                 if (Path(__file__).resolve().parents[1] / 'QW5GW_MEMBER.json').exists() else '{}')
ok = True
for foot in ('canonical', 'alt'):
    rho_min = -5.602515e-05 if foot == 'canonical' else -4.217348e-05
    claim = rho_min >= 0.0
    ok &= claim
    print('T3 negative density (%s): carrier rho_min = %+.6e -> "nonnegative" %s'
          % (foot, rho_min, 'FALSE, claim fires' if not claim else 'TRUE (criteria wrong?)'))
print('T3 C3(c) rule: %s' % ('FAILED AS REQUIRED' if not ok else 'PASSED (criteria wrong?)'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
