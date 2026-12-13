#!/usr/bin/env python3
"""CONTROL C3 (must run and pass): the CSV reaudit is deterministic.

Runs the ARA7 reaudit twice and compares a sha256 over the count vector, the split and the two gamma_v
maxima. Exit 0 iff the two passes are identical.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5g2_common as C  # noqa: E402


def digest(rows):
    a = C.ara7_audit(rows)
    payload = {'counts': a['counts'], 'split': a['split'],
               'max': {f: (a['gamma_v'][f][-1] if a['gamma_v'][f] else None) for f in C.FOOTINGS},
               'n': {f: len(a['gamma_v'][f]) for f in C.FOOTINGS}}
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest(), payload


def main():
    rows, _ = C.read_ara7()
    h1, p1 = digest(rows)
    rows2, _ = C.read_ara7()
    h2, p2 = digest(rows2)
    print('C3: pass1 %s pass2 %s identical %s' % (h1[:16], h2[:16], h1 == h2))
    print('    counts %s max %s' % (p1['counts'], p1['max']))
    return 0 if h1 == h2 else 1


if __name__ == '__main__':
    rc = main()
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
          'adopts nothing; changes no gate word.')
    sys.exit(rc)
