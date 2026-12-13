#!/usr/bin/env python3
"""TWIN T1 - the record's fitted charge used on the inner piece instead of the carrier-first inverse.

Attacks S2 (the inner Euler-Lagrange residual).  If the inner stationarity were a property of the record's
charge rather than of the carrier-first inversion, this variant would pass.  It must FAIL on content.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import numpy as np                                    # noqa: E402
from qw5cs_common import build_member                 # noqa: E402

m, info = build_member('c', 'canonical')
u = np.linspace(1e-6 * m.um, 0.999 * m.um, 2001)
mx = float(np.max(np.abs(m.R4(u, Qin=m.Q(u)))))       # Q = the record's charge, not the inversion
TH = 1e-9                                             # frozen S2 threshold
fired = bool(mx > TH)
print('TWIN T1  record charge on the inner piece: max|R4| = %.3e on (0, u_m), frozen S2 threshold %.0e'
      % (mx, TH))
print('   => %s' % ('FIRES: the inner stationarity is the carrier-first inversion, not the record charge'
                     if fired else 'DOES NOT FIRE - criteria wrong, DEPARTURES'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if fired else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
