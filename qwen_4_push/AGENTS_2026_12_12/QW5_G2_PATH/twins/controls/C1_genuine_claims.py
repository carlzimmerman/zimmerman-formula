#!/usr/bin/env python3
"""CONTROL C1 (must run and pass): the genuine claims set clears every frozen check.

Exit 0 iff all checks PASS. Exit 1 otherwise — that is a stop, not a repair: the lane reports the failing
check and does not touch the record.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5g2_common as C  # noqa: E402


def main():
    rec = C.read_record()
    rows, _ = C.read_ara7()
    checks = (C.check_claims(C.GENUINE, rec) + C.g2a1(C.GENUINE, rec) + C.g2a2(C.GENUINE, rec)
              + C.g2a3(C.GENUINE, rec) + C.g2a4(C.GENUINE, rec, rows) + C.g2a5(C.GENUINE, rec)
              + C.g2a6(C.GENUINE, rec) + C.g2a7(C.GENUINE, rec))
    n = sum(1 for c in checks if c['ok'])
    print('C1 genuine claims: %d/%d PASS' % (n, len(checks)))
    for c in checks:
        if not c['ok']:
            print('   FAIL %s — %s' % (c['id'], c['detail']))
    return 0 if n == len(checks) else 1


if __name__ == '__main__':
    rc = main()
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
          'adopts nothing; changes no gate word.')
    sys.exit(rc)
