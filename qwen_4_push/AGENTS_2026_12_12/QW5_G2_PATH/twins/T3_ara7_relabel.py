#!/usr/bin/env python3
"""TWIN T3 (must FAIL on content): the ARA7 G2 deaths relabelled as in-band.

The claim asserts that the computed G2 deaths reach gamma_v - 1 = +0.20 (gamma_v = 1.20, inside Arm A's
canonical band). The frozen G2A4 reaudit reads the committed CSV and must fire: the maximum is +0.0839
canonical / +0.1192 alt and no G2 death lies in band. Exit 1 when caught; exit 0 means the reaudit could
not separate a real in-band death from the committed table — the criteria would be wrong.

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
    rows, _ = C.read_ara7()
    claims = copy.deepcopy(C.GENUINE)
    claims['ara7_g2_max_gamma_minus_1']['canonical'] = 0.20
    claims['ara7_g2_max_gamma_minus_1']['alt'] = 0.20
    checks = C.g2a4(claims, rec, rows)
    fired = [c for c in checks if not c['ok']]
    print('T3 in-band-relabel twin: %d of %d checks fire' % (len(fired), len(checks)))
    for c in fired[:3]:
        print('   fires: %s — %s' % (c['id'], c['detail']))
    return len(fired) > 0


if __name__ == '__main__':
    caught = run()
    print('T3 in-band-relabel twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
          'adopts nothing; changes no gate word.')
    sys.exit(1 if caught else 0)
