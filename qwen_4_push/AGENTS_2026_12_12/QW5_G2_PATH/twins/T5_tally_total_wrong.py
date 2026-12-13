#!/usr/bin/env python3
"""TWIN T5 (must FAIL on content): a tally total that does not add up.

The claim records the G2-R tally as 12 PASSES / 3 FAILS / 1 NOT DECIDED / 1 no-go / 1 retired = 18 rows
for a 17-row table. The frozen G2A6 arithmetic fires: the rows are G0-G16, exactly 17, and the G2-R tally
is 11 / 3 / 1 / 1 / 1 = 17. Exit 1 when caught; exit 0 means the arithmetic check let a miscount through.

Adopts nothing; changes no gate word.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5g2_common as C  # noqa: E402


def run():
    base = dict(C.BASE_WORDS)
    w, err = C.apply_path(base, 'G2-R')
    assert err is None
    real = C.tally(w)
    twin = {'PASSES': 12, 'FAILS': 3, 'NOT DECIDED': 1, 'NOGO': 1, 'RETIRED': 1}
    fired = []
    if sum(twin.values()) != len(C.ROWS):
        fired.append('twin total %d != %d rows' % (sum(twin.values()), len(C.ROWS)))
    if twin != real:
        fired.append('twin %s != recomputed %s' % (twin, real))
    print('T5 tally-total twin: %s' % fired)
    return len(fired) > 0


if __name__ == '__main__':
    caught = run()
    print('T5 tally-total twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
          'adopts nothing; changes no gate word.')
    sys.exit(1 if caught else 0)
