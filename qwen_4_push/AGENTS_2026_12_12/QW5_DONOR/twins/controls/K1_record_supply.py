#!/usr/bin/env python3
"""CONTROL K1 (must PASS): the record's own supply numbers and the required addition.

Reproduces, from committed record files, F = 0.56178, A = 0.43822, the universal ceiling
A/F = 0.78004, the max fraction A/(0.90F) = 0.86670, and the m_min roots 0.836789 / 0.787286
from variants.json's chi-square polynomials at the KRR1 line 73.68263852.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5dn_common as K

ok = True
F = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['F_ta'])
A = float(K.FDP1['budget']['z|canonical']['rows']['0.3']['A'])
ceil = A / F
frac = A / (0.90 * F)
dF = abs(F / 0.5617840865190561 - 1.0)
dA = abs(A / 0.4382159134809439 - 1.0)
dC = abs(ceil / 0.78004 - 1.0)
dFr = abs(frac / 0.86670 - 1.0)
# the record prints the ceiling and the fraction to 5 dp, so a 1e-4 relative envelope is the
# printing precision, not a physics tolerance
ok &= dF <= 1e-12 and dA <= 1e-12 and dC <= 1e-4 and dFr <= 1e-4
print('CONTROL K1 z=0.3: F %.16f (dev %.1e), A %.16f (dev %.1e), ceiling %.16f (dev %.1e), A/(0.9F) %.9f (dev %.1e)'
      % (F, dF, A, dA, ceil, dC, frac, dFr))
for f in K.FOOTS:
    ref = 0.836789 if f == 'canonical' else 0.787286
    r = K.m_min(f)
    dev = abs(r / ref - 1.0)
    ok &= dev <= 5e-5
    print('CONTROL K1 %-9s m_min %.12f (record %.6f, rel dev %.1e; bisection tolerance)' % (f, r, ref, dev))
print('CONTROL K1: %s' % ('PASS' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
