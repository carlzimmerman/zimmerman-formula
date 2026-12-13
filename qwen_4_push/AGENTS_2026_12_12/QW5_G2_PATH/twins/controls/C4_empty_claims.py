#!/usr/bin/env python3
"""CONTROL C4 (must run and pass): the empty claims set is rejected.

The checker cannot pass vacuously: an empty claim set must raise or produce no PASS. Exit 0 iff it is
rejected (this control passes when the vacuous case fails).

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
    rejected = False
    detail = ''
    try:
        checks = C.check_claims({}, rec)
        n_pass = sum(1 for c in checks if c['ok'])
        rejected = (n_pass == 0) or (len(checks) == 0)
        detail = 'returned %d checks, %d pass' % (len(checks), n_pass)
    except (KeyError, TypeError, ValueError, ZeroDivisionError) as exc:
        rejected = True
        detail = 'raised %s' % type(exc).__name__
    print('C4: empty claim set %s (%s)' % ('REJECTED' if rejected else 'ACCEPTED', detail))
    return 0 if rejected else 1


if __name__ == '__main__':
    rc = main()
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
          'adopts nothing; changes no gate word.')
    sys.exit(rc)
