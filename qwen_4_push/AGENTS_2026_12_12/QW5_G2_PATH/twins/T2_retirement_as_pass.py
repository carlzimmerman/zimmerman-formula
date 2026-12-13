#!/usr/bin/env python3
"""TWIN T2 (must FAIL on content): retirement counted as a pass.

The claim applies G2-R and then reads G2 as PASSES. The frozen G2A6 invariant fires: G2-R must leave G2
RETIRED (the row leaves the tally) and move exactly the two rows G2 and G15; a retirement is never a pass.
Exit 1 when caught; exit 0 means the criteria accepted a retirement as a pass — the criteria would be wrong.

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
    # the twin's wrong claim: a retired row is counted as a pass
    twin_words = dict(w)
    twin_words['G2'] = 'PASSES'
    twin = C.tally(twin_words)
    # the frozen rules: G2-R leaves G2 RETIRED, moves exactly {G2, G15}, and the total stays 17
    rule_a = (w['G2'] == 'RETIRED')
    rule_b = ([r for r in C.ROWS if w[r] != base[r]] == ['G2', 'G15'])
    rule_c = (sum(twin.values()) == len(C.ROWS) == 17)
    rule_d = (twin != {'PASSES': 12, 'FAILS': 3, 'NOT DECIDED': 1, 'NOGO': 1, 'RETIRED': 0})
    fired = [name for name, ok in (('G2 not RETIRED', rule_a), ('moved rows != {G2, G15}', rule_b),
                                   ('total != 17', rule_c), ('retirement read as a 12th pass', rule_d)) if not ok]
    print('T2 retirement-as-pass twin: twin tally %s vs frozen %s' % (twin, C.tally(w)))
    for f in fired:
        print('   fires: %s' % f)
    return len(fired) > 0


if __name__ == '__main__':
    caught = run()
    print('T2 retirement-as-pass twin: %s' % ('FAILED AS REQUIRED' if caught else 'PASSED (criteria wrong?)'))
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
          'adopts nothing; changes no gate word.')
    sys.exit(1 if caught else 0)
