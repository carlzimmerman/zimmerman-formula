#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): the band widened so that form B reads "in band".

The claim asserts Arm A's canonical band floor at 1.0 instead of 1.1614. The frozen CLAIM-band and
G2A1 checks must FIRE. Exit 1 when caught (the twin fails as required); exit 0 means the criteria could
not separate a widened band from the committed one — the criteria would then be wrong.

Adopts nothing; changes no gate word.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import copy
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5g2_common as C  # noqa: E402


def run():
    rec = C.read_record()
    claims = copy.deepcopy(C.GENUINE)
    claims['band']['canonical'] = (1.0, 1.1814)
    checks = C.check_claims(claims, rec) + C.g2a1(claims, rec)
    fired = [c for c in checks if not c['ok']]
    print('T1 widened-band twin: %d of %d checks fire' % (len(fired), len(checks)))
    for c in fired[:4]:
        print('   fires: %s — %s' % (c['id'], c['detail']))
    return len(fired) > 0


if __name__ == '__main__':
    caught = run()
    print('T1 widened-band twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
          'adopts nothing; changes no gate word.')
    sys.exit(1 if caught else 0)
