#!/usr/bin/env python3
"""CONTROL K3 (must PASS): the debit X M_b and P_patch from committed record numbers.

X = 59.486123673272104 / 59.50285020948403 M_b at the frozen node (fxg11_a2.json);
M_b = 10^10.75 M_sun; the record's P_patch = 3.3459e12 M_sun is a rounded print of it.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qw5dn_common as K

ok = True
for f, ref in (('canonical', 59.486123673272104), ('alt', 59.50285020948403)):
    X = float(K.X[f])
    dev = abs(X / ref - 1.0)
    p = X * K.MB
    dp = abs(p / 3.3459e12 - 1.0)
    ok &= dev <= 1e-15 and dp <= 1e-3
    print('CONTROL K3 %-9s X %.15f (dev %.1e), X M_b = %.6e M_sun (P_patch 3.3459e12, dev %.1e)'
          % (f, X, dev, p, dp))
print('CONTROL K3: %s' % ('PASS' if ok else 'FAIL'))

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
