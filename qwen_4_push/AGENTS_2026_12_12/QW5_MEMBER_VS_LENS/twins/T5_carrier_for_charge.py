#!/usr/bin/env python3
"""TWIN T5 (must FAIL on content): the carrier C substituted for the charge Q as the lensing mass.

THEORY.md's forward law is T = 1 + Q (the gravitating mass is the total charge, carrier plus polarization);
the carrier is C.  The twin uses M_lens/M_b = 1 + C.  The frozen gate |T - (1+Q)| <= 1e-9 must FIRE; the
measured deviation is Q - C (0.34% at 0.12 x_ta, 0.06% at x_ta, in the six cells).  Exit 1 = caught.

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5mvl_common as K  # noqa: E402

worst = 0.0
rows = []
for key in K.KEYS:
    m = K.member_stored(*key.split('|'))
    for e in (0.10, 0.12, 0.16, 0.18):
        u = e * m['x_ta']
        Q = float(m['Q'](np.array([u]))[0])
        C = float(m['C'](np.array([u]))[0])
        dev = abs((1.0 + C) - (1.0 + Q))
        worst = max(worst, dev)
        rows.append((key, e, Q, C, dev))
for key, e, Q, C, dev in rows[:8]:
    print('T5 %-12s u = %.2f x_ta : Q = %12.6f  C = %12.6f  Q - C = %.6f  (C/Q = %.6f)'
          % (key, e, Q, C, Q - C, C / Q if Q else float('nan')))
gate = 1e-9
print('T5 measured worst |T - (1+Q)| with T = 1+C : %.6e over the six cells at 0.10/0.12/0.16/0.18 x_ta (the inner carrier is exact there)' % worst)
print('T5 frozen gate (the lensing mass is 1+Q, not 1+C) <= %.0e -> %s'
      % (gate, 'FAIL (CAUGHT)' if worst > gate else 'PASS (NOT CAUGHT)'))
if worst > gate:
    print('T5 carrier-instead-of-charge twin: FAILED AS REQUIRED')
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
    sys.exit(1)
print('T5 NOT CAUGHT: the frozen criteria are wrong -> DEPARTURES.md')
sys.exit(0)
