#!/usr/bin/env python3
"""TWIN T1 (must FAIL on content): the same-Lambda background subtraction dropped from kappa.

kappa_exc is DEFINED as kappa_member - kappa_bg (FROZEN_CRITERIA section 3).  The twin leaves the
background's offset in the member's kappa (kappa_exc = kappa_member + kappa_bg).  The frozen gate
|kappa_exc - kappa_member| <= 1e-9 must FIRE.  Exit 1 = caught (the required outcome); exit 0 means the
frozen criteria could not separate the mutation and the criteria are wrong (DEPARTURES.md).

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

m = K.member_stored('c', 'canonical')
u = 0.20 * m['x_ta']
o = K.lens_observables(m, u, m['Mb'], m['rM'], m['a0'])
kap_m, kap_bg = o['kappa_member'], o['kappa_bg']
kap_twin = kap_m + kap_bg            # the background's offset left in
shift = abs(kap_twin - kap_m)
gate = 1e-9
print('T1 drop_Lambda_subtraction : u = %.4f (%.3f kpc) ; kappa_member = %+.9e ; kappa_bg = %+.9e'
      % (u, o['R_kpc'], kap_m, kap_bg))
print('T1 measured: kappa_twin = kappa_member + kappa_bg = %+.9e ; |kappa_twin - kappa_member| = %.6e'
      % (kap_twin, shift))
print('T1 frozen gate |kappa_exc - kappa_member| <= %.0e -> %s (shift/threshold %.3e)'
      % (gate, 'FAIL (CAUGHT)' if shift > gate else 'PASS (NOT CAUGHT)', shift / gate))
print('T1 relative size: |kappa_bg|/|kappa_member| = %.4f' % (abs(kap_bg) / abs(kap_m)))
if shift > gate:
    print('T1 dropped-Lambda twin: FAILED AS REQUIRED')
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
    sys.exit(1)
print('T1 NOT CAUGHT: the frozen criteria are wrong -> DEPARTURES.md')
sys.exit(0)
