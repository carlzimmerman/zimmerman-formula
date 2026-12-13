#!/usr/bin/env python3
"""TWIN T4 - a 0.1% stiffness slip: the annulus residual evaluated with eta -> eta*(1+1e-3).

Attacks S3.  If the residual instrument were insensitive, a wrong stiffness would still pass.
Must FAIL on content.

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
un = m.nodes_annulus(); un = un[un > m.um]
C = m.C(un); Cu = m.Cu(un); Cuu = m.Cuu_member(un); Q = m.Qin(un)
pp = (Q - C) / un ** 2
eta2 = (m.eta * (1.0 + 1e-3)) ** 2
r4s = Cuu - 2.0 * Cu / un + eta2 * (Q - C) / (1.0 - np.abs(pp))
mx = float(np.max(np.abs(r4s)))
TH = 1e-8
fired = bool(mx > TH)
print('TWIN T4  stiffness slip 0.1%%: max|R4(eta*(1+1e-3))| = %.3e at the collocation nodes, frozen S3 threshold %.0e'
      % (mx, TH))
print('   => %s' % ('FIRES: the residual measures the stiffness, not just the carrier shape' if fired
                     else 'DOES NOT FIRE - criteria wrong, DEPARTURES'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if fired else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
