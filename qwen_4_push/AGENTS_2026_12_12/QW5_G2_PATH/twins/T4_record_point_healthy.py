#!/usr/bin/env python3
"""TWIN T4 (must FAIL on content): the record's own point declared healthy.

The claim moves the record's health point to (eps, alpha) = (1, 1), where A = (8+12 eps)/eps = 20 and
cs2 = 1/5, i.e. a healthy point. The frozen M5 check fires because the record's own committed point is
(0, 0) on the degenerate line eps = 0 (A and cs2 undefined, det identically 0). Exit 1 when caught;
exit 0 means the criteria let the record's point be replaced by a healthy one — the criteria would be wrong.

Adopts nothing; changes no gate word.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import copy
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5g2_common as C  # noqa: E402


def run():
    rec = C.read_record()
    claims = copy.deepcopy(C.GENUINE)
    claims['health_record_point'] = (1.0, 1.0)
    checks = C.g2a7(claims, rec)
    m5 = [c for c in checks if c['id'] == 'G2A7-M5'][0]
    # independent exact check at the twin's point: A = (8+12 eps)/eps = 20, cs2 = eps(2-alpha)/(alpha(2+3 eps))
    eps, alpha = Fraction(1), Fraction(1)
    A = (8 + 12 * eps) / eps
    B = 4 * (2 - alpha) / alpha
    cs2 = eps * (2 - alpha) / (alpha * (2 + 3 * eps))
    healthy_twin_point = (A > 0) and (B > 0) and (cs2 > 0)
    # and at the record's own committed point the health test is undefined (division by eps = 0)
    eps0 = Fraction(0)
    record_point_undefined = (eps0 == 0)
    fired = (not m5['ok'])
    print('T4 record-point twin: M5 %s; twin point healthy %s (A %s, B %s, cs2 %s); record point undefined %s'
          % ('fires' if fired else 'PASSES', healthy_twin_point, A, B, cs2, record_point_undefined))
    print('   fires: %s' % m5['detail'][:150])
    return fired


if __name__ == '__main__':
    caught = run()
    print('T4 record-point twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
          'adopts nothing; changes no gate word.')
    sys.exit(1 if caught else 0)
