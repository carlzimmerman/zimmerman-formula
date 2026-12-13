#!/usr/bin/env python3
"""CONTROL C3 - T4's mutation undone: the residual with the member's own eta.  Must PASS.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import numpy as np                                    # noqa: E402
from qw5cs_common import build_member                 # noqa: E402

m, info = build_member('c', 'canonical')
un = m.nodes_annulus(); un = un[un > m.um]
mx = float(np.max(np.abs(m.R4(un))))
passed = bool(mx <= 1e-8)
print('CONTROL C3  the same nodes with eta = the member own stiffness: max|R4| = %.3e vs gate 1e-08  => %s'
      % (mx, 'PASSES AS REQUIRED' if passed else 'FAILS'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if passed else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
