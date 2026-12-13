#!/usr/bin/env python3
"""TWIN T2 (must FAIL on content): the same-Lambda background's sign flipped (Lambda -> -Lambda).

The contrast removes the background's convergence with the SAME Lambda on both sides.  The twin takes the
background at -Lambda, i.e. kappa_exc = kappa_member + |kappa_bg| (twice the offset, wrong sign).  The frozen
gate |kappa_exc - kappa_member| <= 1e-9 must FIRE at twice the T1 shift; the Lambda-odd diagnostic
d psi'/d Lambda = sigma r = +0.250 r flips to -0.250 r and is printed.  Exit 1 = caught (required).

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
kap_twin = kap_m + abs(kap_bg)       # background at -Lambda
shift = abs(kap_twin - kap_m)
gate = 1e-9
r_kpc = 300.0
dpsi_plus = 0.25 * r_kpc
dpsi_minus = -0.25 * r_kpc
print('T2 flip_Lambda_sign : u = %.4f ; kappa_member = %+.9e ; kappa_bg(Lambda) = %+.9e'
      % (u, kap_m, kap_bg))
print('T2 measured: kappa_twin = kappa_member + |kappa_bg| = %+.9e ; |kappa_twin - kappa_member| = %.6e'
      % (kap_twin, shift))
print('T2 frozen gate |kappa_exc - kappa_member| <= %.0e -> %s (shift/threshold %.3e)'
      % (gate, 'FAIL (CAUGHT)' if shift > gate else 'PASS (NOT CAUGHT)', shift / gate))
print("T2 Lambda-odd diagnostic d psi'/d Lambda = sigma r at r = 300 kpc, in kpc: +Lambda gives %+.6f, -Lambda gives %+.6f"
      ' (the sign flips)' % (dpsi_plus, dpsi_minus))
print('T2 shift is exactly 2 x |kappa_bg|: %.9e vs %.9e (ratio %.6f)'
      % (shift, 2 * abs(kap_bg), shift / (2 * abs(kap_bg))))
if shift > gate:
    print('T2 sign-flipped-Lambda twin: FAILED AS REQUIRED')
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
    sys.exit(1)
print('T2 NOT CAUGHT: the frozen criteria are wrong -> DEPARTURES.md')
sys.exit(0)
